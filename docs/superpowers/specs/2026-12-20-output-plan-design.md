# Output plans: analyses, schedules and stores for climt — design

Date: 2026-12-20. Size: project. Branch: `feature/output-plan`.

## Intent

sympl's `NetCDFMonitor` writes whatever state it is handed, whenever the loop
calls it. It has one frequency for everything, no time means, no reductions,
no way to run analysis code on fields that are never stored, no restarts, and
it writes netCDF. As a result every long climt run has built its own output:

- `examples/simcloud_test/amip_runs.py` (1,595 lines): a `PeriodMeans` class
  for daily and monthly means that extends a partial month after a restart,
  plus a separate snapshot schedule counted from a fixed epoch.
- `examples/aquaplanet/run.py`: daily global and zonal-mean profiles summed in
  numpy, the whole netCDF rewritten atomically as a "checkpoint".
- `scripts/experiments/codron_aquaplanet.py`: zonal means per period, and pickle
  checkpoints that carry the running means.
- The Titan and TRAPPIST-1e scripts: `records.append(...)` then `xr.Dataset`.

The built models have the same gap. `ColumnModel.run`, `JaxColumnModel.run` and
`JaxGCM.run` take `outputs` and one `output_every`, record instantaneous values
only, and hold the whole record in memory until `run` returns.

The maintainer wants one output component that every run uses, including runs of
a built model (numba and JAX), so that no script writes its own IO again. It has
to be fast enough for GCM runs, write zarr, let each variable have its own
frequency, and run analysis code (a wave-packet tracker, a cyclone tracker) on
raw fields that may never be stored.

## The organising idea

**Everything is an analysis, and the store only receives what analyses emit.**
An analysis is three functions:

```
init(specs)                  -> carry
update(carry, fields, time)  -> carry               # on its sample schedule
emit(carry, time)            -> (outputs, carry)    # on its emit schedule
```

An instantaneous snapshot does nothing in `update`, and its `emit` copies the
fields. A time mean sums in `update`, then divides and resets in `emit`. A zonal
or global mean, a minimum, a maximum or a histogram has the same shape with a
reduction in `update`. A tracker keeps its open tracks in the carry and emits
the closed ones as a table. A batch tool buffers its inputs in the carry and
runs over the window in `emit`. Per-variable frequencies are then just separate
analyses, and a field that no analysis emits never leaves the model.

## Goals

- One declaration, `OutputPlan`, used unchanged by `ColumnModel` (numba),
  `JaxColumnModel`, `JaxGCM`, and plain sympl loops (through a `sympl.Monitor`
  adapter).
- Each analysis has its own sample and emit schedules.
- Built-in device analyses (`Snapshot`, `TimeMean`, and the space reductions
  `GlobalMean`, `ZonalMean`, plus `Min`/`Max`) are written once against the
  array namespace `xp` and run as numpy in the numba loop and as `jnp` inside
  the JAX scan. Their carries ride in the scan carry, so a monthly mean crosses
  to the host once a month.
- Host analyses (user code such as trackers) use the same interface on numpy
  arrays, run on a worker thread, and receive copies of only the fields they
  ask for, on their sample schedule.
- Gridded outputs go to zarr; tables go to parquet.
- Restarts: a checkpoint holds the model state, every analysis carry and the
  store's commit point, so a resumed run continues a month's mean that was half
  done. Checkpointing has a one-line shortcut.
- A JAX run with only device analyses stays a pure function: `jax.grad` through
  a run whose objective is, say, a monthly mean still works.

### First users the design must fit

- **waper** (`~/github/waper`, `Waper`, `_identify_rwps(DataArray, config)`):
  identifies Rossby wave packets in the meridional wind one time step at a time
  (lat–lon `DataArray`), and links them between consecutive steps.
  `track_features` is a forward, greedy linker and can run online;
  `build_tracking_graph` + `get_track_paths` choose paths over a whole period
  and need a window. Pure Python with vtk, geovista and networkx, so it can only
  run on the host, and it costs real time per step. Its catalogue is parquet
  tables plus `meta.json`, and the loader concatenates all `*.parquet` parts
  under each table directory. Needs Python ≥ 3.11.
  As an analysis: sample v at 300 hPa every 6 h; `update` identifies and
  extends open tracks; `emit` (monthly) returns closed tracks as tables.
- **pyTRACK** (`github.com/Ai33L/pyTRACK`, `track_uv(infile, outdirectory, …)`):
  a wrapper of Hodges' TRACK. Batch-only and file-based: it takes a netCDF of
  6-hourly 850 hPa `ua`/`va` on `(time, lat, lon)` and runs a bundled
  `track.linux` binary, writing ASCII and netCDF track files. As an analysis:
  `update` buffers 6-hourly 850 hPa u and v; `emit` (per window) writes a
  scratch netCDF, calls `track_uv`, reads the tracks into a table, and discards
  the buffer. The raw winds are never stored.

Neither adapter ships in climt; each lives with its tracker or in the user's
code. climt ships the interface and one worked example (below).

## Non-goals

- Analyses running in a separate process or environment. Analyses run where the
  model runs (`climt-dev`, or Linux on a cluster). The transport stays
  pluggable so that the ZeroMQ server of the 14 Nov design
  (`docs/superpowers/specs/2026-11-14-async-io-streaming-design.md` on
  `feature/async-io-streaming`) can become a later backend.
- Live dashboards and viewers (also the 14 Nov design's, later).
- MPI-parallel output.
- Calendars other than the standard library's `datetime` (proleptic Gregorian)
  and elapsed `timedelta`. cftime times raise `TypeError`.
- Removing `NetCDFMonitor`. It stays in sympl.

## Anti-goals

- Silent loss. If a host analysis falls behind, the model waits (bounded
  queue); it never drops a sample. An exception on the worker thread is raised
  in the model at the next cut.
- Moving full fields to the host every step on the JAX path to compute a mean.
- New quantity names for derived output. A mean of `air_temperature` is still
  `air_temperature` (AGENTS.md: one name per quantity).
- A store that a crash can leave inconsistent with the commit point.
- `import climt` pulling in zarr, pyarrow or any tracker.

## Approaches

The open question was how the JAX builder gets output out of a jitted run. In
the numba builder the loop is Python, and all three look the same.

1. **Cut the scan at emit times, analyses in the carry (chosen).** The builder
   computes the union of all emit times on the host (calendar months included)
   and runs one pure `lax.scan` per stretch between consecutive cuts. Device
   analysis carries are part of the scan carry. At each cut the emitted arrays
   go to the store and the host analyses' copies go to their worker. The run
   stays a pure JAX function, so it can be differentiated. Nothing crosses to
   the host inside a stretch, and cuts are the natural restart points. Cost: a
   chunk planner, and one compile per distinct stretch length (28/30/31 days …),
   cached.
2. **`jax.experimental.io_callback` from inside one long scan.** No chunk
   planner, one compile, emits at any step. But `io_callback` is not
   differentiable, ordered callbacks run in sequence with the computation and
   limit what XLA can optimise, and calendar months would have to be computed
   on the device.
3. **Leave the builders alone; analyse `RunResult` on the host.** No builder
   change, but a mean needs every step, so every field would cross from the GPU
   every step and the record would sit in memory. It defeats the performance
   goal.

## Design

### User-facing API

```python
from climt.io import (OutputPlan, Snapshot, TimeMean, ZonalMean, GlobalMean,
                      Checkpoint, Every, Monthly)

plan = OutputPlan("runs/aqua01", [
    TimeMean(["air_temperature", "eastward_wind"], emit=Monthly(), reduce=ZonalMean()),
    TimeMean(["surface_temperature", "precipitation_rate"], emit=Every(days=1)),
    Snapshot(["air_temperature"], emit=Every(hours=6)),
    WaperTracker(sample=Every(hours=6), emit=Monthly()),   # user's host analysis
    Checkpoint(every=Every(days=360), keep=2),
])

model.run(n_steps, outputs=plan)          # ColumnModel, JaxColumnModel, JaxGCM
monitor = plan.monitor()                  # sympl.Monitor for an unbuilt loop
monitor.store(state)                      # once per step
plan.close()                              # flush, wait for host analyses
```

The existing `run(n_steps, outputs=[names], output_every=k)` keeps working: a
list of names is shorthand for an in-memory `Snapshot` whose result is the
`RunResult` returned today.

One plan spans any number of `run` calls: carries live in the plan, so a monthly
mean continues across calls until `plan.close()`. `n_steps` is always the number
of further steps. For the resubmit-after-SIGTERM workflow the builders also get
`run_until(end_time, outputs=plan)`, which with `resume="latest"` finishes a run
when the same command is repeated (as `codron_aquaplanet.py` does today with
`while step < target_steps`). *(Builder-check call.)*

### Derived fields and user device analyses

`DeviceAnalysis` is a public base class: a user can write an analysis with `xp`
that runs inside the scan, and its class and parameters enter the compiled
stretch's cache signature. A field that is not in the state (TOA net flux, a
product such as v′T′ before averaging) is a `Derived(name, units, fn, inputs)`,
where `fn` is written with `xp`; any analysis can take a `Derived` among its
fields. Its name follows AGENTS.md: the CF standard name where one exists, never
a second name for a quantity that already has one. *(Builder-check call.)*

### Differentiating a run

`run` has side effects (it advances `self.state` and writes the store), so it is
not what `jax.grad` sees. As today, `JaxColumnModel` and `JaxGCM` expose
`run_function(n_steps, plan)`, a pure function `(state, params, carry) ->
(state, carry, emitted)`, allowed only for a plan with device analyses and no
store; it returns the emitted arrays in memory. *(Builder-check call.)*

### Schedules

- `Every(seconds=…, minutes=…, hours=…, days=…)` and `Monthly()` (calendar
  months of the run's `datetime`; refused for elapsed-time runs).
- Each analysis has `sample` (when `update` runs; default every step) and `emit`.
  Every schedule must be a whole multiple of the model time step; otherwise the
  plan raises at `run` with the offending schedule and `dt`, the check
  `examples/aquaplanet/run.py` already makes for its intervals.
- Schedules count from a fixed epoch (the run's start time, recorded in the
  store), so a restart keeps them.
- A time-mean's period is the interval `(previous emit, this emit]`. A sample
  belongs to the period that contains the end of its step. `time_bnds` records
  the period.
- Partial periods: a period cut short at the start of a run (a run that starts
  mid-month) is emitted with its true `time_bnds`, and every time-mean group
  stores `n_samples` per emit, so a short period is visible to anyone who reads
  only the data. The period still open at `plan.close()` is not emitted; it
  lives in the final checkpoint (if the plan checkpoints), unless
  `close(emit_partial=True)` is passed. *(Builder-check call.)*
- The planner also cuts at least once per model day (`max_stretch`, default one
  day), so SIGTERM takes effect within one model day, as in
  `codron_aquaplanet.py`. With daily cuts most stretches have the same length,
  which keeps the number of compiled variants small. *(Builder-check call.)*

### Device analyses

Written once with `xp`, as in climt-fv. `update` and `emit` are pure functions of
arrays. A space reduction is applied before accumulation (the zonal mean of a
time mean equals the time mean of the zonal mean), so a zonal-mean carry is
lat × lev, not the full grid. `GlobalMean` is area-weighted (cos latitude on the
GFS grid, cell areas where the state provides them); `ZonalMean` is unweighted
along longitude. `Min`/`Max` are over time within the period. `TimeMean`
accumulates in float64.

### Pressure levels

`PressureLevels([85000, 30000])` is a field transform written with `xp` that runs
on the device before any analysis sees the field: it interpolates a field on
`mid_levels` to the given pressures, linear in log pressure, using the state's
`air_pressure`. Any analysis can take it (`Snapshot(["northward_wind"],
levels=PressureLevels([30000]), …)`, a `TimeMean` at 850 hPa, a tracker's
`inputs`). Where a requested pressure lies outside a column's range (below the
surface, above the model top) the value is NaN; the docstring says so. Output on
pressure levels gets a `plev` coordinate in Pa; output on model levels keeps the
state's vertical dimension. A zonal or time mean of a field on pressure levels is
taken after the interpolation, ignoring NaN, and stores the count of valid
samples. Only the interpolated slices cross to the host, so waper's 300 hPa v and
pyTRACK's 850 hPa u and v are 2-D copies. *(Decided by the maintainer: on the
device.)*

### Host analyses

A subclass of `HostAnalysis` declares the fields it needs (`inputs`, with
optional level selection) and implements `init`, `update`, `emit` on numpy
arrays. At each cut the builder copies the samples a host analysis asked for (in
JAX, its fields are stacked in the scan's per-stretch record at its sample
schedule, so only those fields cross) and puts them on a bounded queue. One
worker thread per plan calls the host analyses in order. A full queue makes the
model wait. `emit` may return gridded arrays or a `pandas.DataFrame`.

### Builders

Each builder accepts an `OutputPlan` in `run`:

- **numba `ColumnModel`**: the Python loop calls the plan after each step; the
  device analyses run as numpy.
- **`JaxColumnModel` and `JaxGCM`**: the chunk planner splits `n_steps` at the
  union of emit times (and checkpoint times). Each stretch is a jitted
  `lax.scan` whose carry is `(state, model carry, analysis carries)` and whose
  per-step output is only what host analyses sample. Compiled stretch functions
  are cached by `(length, plan signature)`. The existing scheduled-component
  machinery (`lax.cond` on `step_index % every`) is how a sample schedule inside
  a stretch is applied.

### Store

```
runs/aqua01/
  output.zarr/            one group per analysis, each with its own time axis
    <analysis>/...        xarray-written; time as CF seconds since the epoch
  <analysis>/part-NNNN.parquet    tables, one part per emit
  checkpoints/ckpt-<time>/        model state, carries, commit point
  run.json                commit point, replaced atomically after every append
```

- Variable names are the state's names. Derived output carries CF
  `cell_methods` (`"time: mean longitude: mean"`) and `time_bnds`. Units are the
  state's units.
- `run.json` records, per analysis, the number of committed emits and the last
  emit time, plus the epoch, the time kind and the plan's signature. Readers
  ignore anything beyond it.
- zarr is accessed through xarray with `consolidated=False`, and must work with
  zarr-python 2 and 3.
- Write order at each cut: zarr and parquet appends, then `run.json`. After a
  crash a plain `xarray.open_zarr` may show at most one emit beyond the commit
  point; `climt.io.open_run(path)` cuts every group at the commit point, and a
  resume truncates the store to it. *(Builder-check call.)*

### Restarts and the checkpoint shortcut

`Checkpoint(every=…, keep=n)` is an entry in the plan. The planner adds its
times to the cuts. At a checkpoint cut, after the store has committed, it writes
the model state (with the builder's own carry: Adams-Bashforth history,
`step_index`, cached outputs of scheduled components), every analysis carry
(host carries pickled locally, never received from elsewhere), and the commit
point. It keeps the newest `n`. `OutputPlan(..., resume="latest")` (or a path)
restores the model and the carries before the first step and truncates the
store to the checkpoint's commit point. On SIGTERM or SIGINT the plan writes a
checkpoint at the next cut and stops, as `codron_aquaplanet.py` does today.

Scope: checkpoint and resume work for the built models (`ColumnModel`,
`JaxColumnModel`, `JaxGCM`). Through the `sympl.Monitor` adapter a plain sympl
loop gets the same output, and the plan's own checkpoint (analysis carries and
the commit point) lets its means continue across a restart; restoring the loop's
own components stays the script's job. *(Decided by the maintainer.)*

GFS: `JaxGCM` keeps the spectral state in its carry (`carry["spec_state"]`), so
its checkpoint captures it and a restart can repeat a continuous run. The Cython
`GFSDynamicalCore` used by plain sympl loops does not: its spectral arrays
(`pyVrtSpec`, `pyDivSpec`, `pyVirtTempSpec`, `pyLnPsSpec`, `pyTracerSpec`) are
module globals in `_gfs_dynamics.pyx`, rebuilt from the grid fields by
`_update_spectral_arrays` when the state changes, so a restart from the state
round-trips grid to spectral and is not bitwise (as `codron_aquaplanet.py`
already records). Putting the spectral arrays in the state is a change to
`gfs_dynamical_core`, outside this design.

Builder support needed: a `checkpoint()` / `restore(checkpoint)` pair on
`ColumnModel`, `JaxColumnModel` and `JaxGCM` that captures everything a
continued run needs to repeat an uninterrupted one bit for bit where the
model is deterministic.

### Where it lives

`climt/io/`, imported only on demand. `import climt` does not import it, zarr
or pyarrow. A new extra `io` (zarr, pyarrow, xarray). The branch is based on
`feature/jax-build`, not develop: the numba `ColumnModel` there has the
`step_index`, scheduled-component cache and surface carry that a checkpoint must
capture, and the JAX builders exist only there. *(Builder-check call.)*

### Worked example and migration

One example rewritten to use the plan: `examples/aquaplanet/run.py` (daily
global and zonal-mean profiles, a monthly checkpoint) is the smallest that
exercises means, reductions and restarts on a built model. A docs page shows a
host analysis using waper's forward linker. Migrating `amip_runs.py` and the
Codron script is follow-up work.

## Tests the builder must write

- A `TimeMean` over a period equals the mean of the per-step `Snapshot`s over
  the same period, for the numba and JAX builders, to round-off.
- The JAX and numba builders give the same emitted output for the same plan.
- A run checkpointed and resumed mid-month gives the same monthly mean as an
  uninterrupted run (bit for bit for the column builders).
- `jax.grad` of a scalar computed from a device `TimeMean` through
  `JaxColumnModel.run` matches a finite difference.
- A host analysis that raises makes `run` raise at the next cut; a slow one
  makes the model wait and loses nothing.
- `PressureLevels` reproduces a field that is linear in log pressure exactly,
  gives NaN outside a column's range, and gives the same values in numpy and JAX.
- Resuming with `run_until` after an interrupted run gives the same store as an
  uninterrupted run.
- A crash between a zarr append and the `run.json` write leaves a store that
  reads back as the last commit.

## Left to the builder

The exact class and keyword names beyond those above; zarr chunking along time;
the internal protocol between the plan and each builder; how the chunk planner
caches compiled stretches; the worked example's figures.
