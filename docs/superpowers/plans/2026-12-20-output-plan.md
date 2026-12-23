# Output Plans (climt.io) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One output component, `climt.io.OutputPlan`, that every climt run uses —
built models (numba `ColumnModel`, `JaxColumnModel`, `JaxGCM`) and plain sympl
loops — with per-analysis schedules, time means and space reductions computed on
the device, host-side analyses such as trackers, a zarr + parquet store, and
restarts.

**Architecture:** Everything is an analysis (`init` / `update` / `emit`). A
planner cuts each run at the union of emit, checkpoint and `max_stretch` times;
between cuts the JAX builders run one pure `lax.scan` whose carry holds the model
state, the model carry and every device analysis carry, while the numba builder
steps in Python. At each cut, emitted arrays go to the store and host analyses'
samples go to a worker thread.

**Tech Stack:** numpy, JAX (`lax.scan`, `lax.cond`), numba builder (Python loop),
xarray + zarr (2 and 3), pandas + pyarrow (parquet), sympl `Monitor`.

**Spec:** `docs/superpowers/specs/2026-12-20-output-plan-design.md`

## Global Constraints

- Lives in `climt/io/`. `import climt` must not import `climt.io`, zarr, pyarrow or jax (Pyodide).
- Optional extra in `pyproject.toml`: `io = ["zarr>=2.16", "pyarrow>=14", "xarray>=2023.1"]`.
- zarr is accessed through xarray with `consolidated=False`, except truncation, which uses `zarr.open_group(...)[...].resize`; both must work with zarr-python 2 and 3.
- Times: standard-library `datetime` (proleptic Gregorian) or elapsed `timedelta`; cftime raises `TypeError`.
- Every schedule is a whole multiple of the model time step, else `ValueError` naming the schedule and `dt`.
- Output variable names are the state's names (AGENTS.md: one name per quantity). Derived output carries CF `cell_methods` and `time_bnds`; a `Derived` field uses the CF standard name where one exists.
- Device analyses are written once against `xp` (numpy or `jax.numpy`) and must be traceable: no Python branching on array values.
- Host analyses never receive anything from the network; host carries are pickled only to local checkpoints.
- A full host queue makes the model wait; nothing is ever dropped.
- Base branch is `feature/jax-build`. Full suite: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`.
- Tests that need JAX use `jax = pytest.importorskip("jax")` and `jax.config.update("jax_enable_x64", True)`, as in `tests/test_column_model_jax.py`.

## Review Focus

- A run that starts mid-period (mid-month, 03:00 for a daily mean): the first emit is a partial period with its true `time_bnds` and its real `n_samples`, never stamped as a full period. (Task 1, Task 6)
- Two analyses that would get the same group name (two `TimeMean`s of `air_temperature`, one zonal): default names differ; an explicit name collision raises at `OutputPlan` construction. (Task 2)
- A field an analysis asks for that the model does not have, or that lives in the JAX builders' static fields (`latitude`): a missing name raises `KeyError` naming the analysis and the field at `run`; a static field works. (Task 6, Task 7)
- Resuming with a plan different from the one that wrote the store (an analysis added or removed): refused with a message naming both signatures, rather than appending mismatched groups. (Task 8)
- A unyt-backend (`UnytStateContainer`) state through `plan.monitor()`: values reach the store in the state's units, as with `DataArray`. (Task 6)

---

## File Structure

```
climt/io/__init__.py      public names; imports nothing heavy at module level
climt/io/schedule.py      Every, Monthly, schedule validation, the cut planner
climt/io/analysis.py      Analysis base, DeviceAnalysis, Snapshot, TimeMean, TimeMin, TimeMax, Derived
climt/io/fields.py        PressureLevels, GlobalMean, ZonalMean (xp transforms and reductions)
climt/io/store.py         RunStore: zarr groups, parquet parts, run.json commit, open_run, truncation
climt/io/host.py          HostAnalysis base, HostWorker thread
climt/io/plan.py          OutputPlan, Checkpoint, the builder protocol, RunInterrupted
climt/io/monitor.py       PlanMonitor (sympl.Monitor adapter)
climt/_core/column_model.py       ColumnModel.run(outputs=OutputPlan), checkpoint/restore, run_until
climt/_core/column_model_jax.py   JaxColumnModel: same, plus run_function(n_steps, plan)
climt/_core/gcm_jax.py            JaxGCM: same
examples/aquaplanet/run.py        rewritten on OutputPlan
docs/user-guide/output.qmd        user guide, including a waper host analysis
tests/test_io_*.py                one file per task
```

### The builder protocol (used by Tasks 6–8)

Each builder calls the plan through these methods only (defined in Task 6,
extended in Tasks 7–8):

```python
plan.bind(specs, start_time, timestep, step_index, xp) -> None
plan.stretches(time, step_index, n_steps) -> list[Stretch]
#   Stretch(n_steps: int, end_time, emits: tuple[str, ...], checkpoint: bool,
#           host_samples: dict[str, int])   # analysis name -> samples in this stretch
plan.device_init(xp) -> dict[str, carry]                      # name -> carry pytree
plan.device_step(carries, fields, step_index, xp) -> dict      # gated by each sample schedule
plan.device_emit(carries, fields, names, xp) -> (dict[str, dict[str, array]], carries)
plan.host_fields(fields, xp) -> dict[str, dict[str, array]]    # transformed copies a host analysis wants
plan.at_cut(stretch, emitted, host_samples, model) -> None     # store, worker, checkpoint, signals
```

`fields` is always `{**static_fields, **state}` in canonical form; `specs` is
`{name: ArraySpec}`.

---

### Task 1: Package skeleton, schedules and the cut planner

**Files:**
- Create: `climt/io/__init__.py`, `climt/io/schedule.py`
- Modify: `pyproject.toml` (extra `io`)
- Test: `tests/test_io_schedule.py`

**Interfaces:**
- Produces:
  - `Every(*, seconds=0, minutes=0, hours=0, days=0)`; `.step_multiple(timestep) -> int`
  - `Monthly()`; refused (`TypeError`) for elapsed-time runs
  - `emit_times(schedule, epoch, start, end) -> list` — emit times in `(start, end]`, counted from `epoch`
  - `plan_cuts(epoch, start, n_steps, timestep, emit_schedules: dict[str, schedule], checkpoint_schedule, max_stretch) -> list[tuple[int, datetime, tuple[str, ...], bool]]` — `(n_steps, end_time, names emitting, is_checkpoint)` per stretch; lengths sum to `n_steps`
  - `period_bounds(schedule, epoch, emit_time) -> (start, end)` — the period that ends at `emit_time`

- [ ] **Step 1: Install pyarrow in `climt-dev`** — `conda run -n climt-dev python -m pip install "pyarrow>=14"`; add the `io` extra to `pyproject.toml`.
- [ ] **Step 2: Write the failing tests**

```python
def test_every_must_divide_timestep():
    assert Every(hours=6).step_multiple(timedelta(minutes=10)) == 36
    with pytest.raises(ValueError, match="7 min"):
        Every(minutes=7).step_multiple(timedelta(minutes=10))

def test_monthly_emit_times_follow_the_calendar():
    t = emit_times(Monthly(), datetime(2000, 1, 1), datetime(2000, 1, 15), datetime(2000, 4, 1))
    assert t == [datetime(2000, 2, 1), datetime(2000, 3, 1), datetime(2000, 4, 1)]

def test_cuts_cover_n_steps_and_respect_max_stretch():
    cuts = plan_cuts(datetime(2000, 1, 1), datetime(2000, 1, 30, 12), 6 * 24 * 3,
                     timedelta(minutes=10), {"monthly": Monthly(), "daily": Every(days=1)},
                     None, timedelta(days=1))
    assert sum(c[0] for c in cuts) == 6 * 24 * 3
    assert all(c[0] <= 144 for c in cuts)
    assert [c[1] for c in cuts if "monthly" in c[2]] == [datetime(2000, 2, 1)]

def test_period_bounds():
    assert period_bounds(Monthly(), datetime(2000, 1, 1), datetime(2000, 3, 1)) == \
        (datetime(2000, 2, 1), datetime(2000, 3, 1))
    assert period_bounds(Every(hours=6), datetime(2000, 1, 1), datetime(2000, 1, 1, 12)) == \
        (datetime(2000, 1, 1, 6), datetime(2000, 1, 1, 12))

def test_monthly_refused_for_elapsed_time():
    with pytest.raises(TypeError, match="Monthly"):
        emit_times(Monthly(), timedelta(0), timedelta(0), timedelta(days=60))

def test_cftime_refused():
    cftime = pytest.importorskip("cftime")
    with pytest.raises(TypeError):
        emit_times(Every(days=1), cftime.DatetimeNoLeap(2000, 1, 1),
                   cftime.DatetimeNoLeap(2000, 1, 1), cftime.DatetimeNoLeap(2000, 1, 3))

def test_import_climt_does_not_import_io():
    code = "import sys, climt; assert 'climt.io' not in sys.modules and 'zarr' not in sys.modules and 'pyarrow' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True)
```

- [ ] **Step 3: Run** `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q tests/test_io_schedule.py` — expect FAIL (`ModuleNotFoundError: climt.io`).
- [ ] **Step 4: Implement `climt/io/schedule.py`** and a `climt/io/__init__.py` that re-exports lazily (module-level `__getattr__`), so `import climt.io` imports neither zarr nor pyarrow.
- [ ] **Step 5: Run** the tests — expect PASS.
- [ ] **Step 6: Commit** — `feat(io): schedules and the cut planner`.

---

### Task 2: The analysis interface and the time analyses

**Files:**
- Create: `climt/io/analysis.py`
- Test: `tests/test_io_analysis.py`

**Interfaces:**
- Consumes: `Every`, `Monthly` (Task 1).
- Produces:
  - `class Analysis`: attributes `name: str`, `fields: tuple`, `sample: Every`, `emit: schedule`, `on: "device" | "host"`; `signature() -> tuple` (class, fields, schedules, parameters — used for compile caching and resume checks)
  - `class DeviceAnalysis(Analysis)`: `init(specs, xp) -> carry`, `update(carry, fields, xp) -> carry`, `emit(carry, fields, xp) -> (dict[str, array], carry)`, `output_specs(specs) -> dict[str, ArraySpec]`, `cell_methods() -> str`
  - `Snapshot(fields, emit, levels=None, reduce=None, name=None)`
  - `TimeMean(fields, emit, sample=None, levels=None, reduce=None, name=None)` — float64 sums; emits the mean and `n_samples`; NaN-aware (counts valid samples per point, emits `n_valid` when `levels` is set)
  - `TimeMin`, `TimeMax` — same signature as `TimeMean`
  - `Derived(name, units, dims, inputs, fn)` — `fn(xp, **arrays) -> array`; usable wherever a field name is
  - `check_unique_names(analyses) -> None` — raises `ValueError` on a collision
  - Default names: `"<kind>_<schedule>[_<reduce>][_<levels>]"`, e.g. `time_mean_monthly_zonal_mean`, `snapshot_6h`.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("xp", [np, pytest.param("jnp", marks=pytest.mark.jax)])
def test_time_mean_is_the_mean_of_its_samples(xp):
    xp = _resolve(xp)        # helper: "jnp" -> jax.numpy with x64
    specs = {"air_temperature": ArraySpec("degK", ("mid_levels", "lat", "lon"), (3, 2, 4))}
    a = TimeMean(["air_temperature"], emit=Every(days=1))
    carry = a.init(specs, xp)
    samples = [np.random.default_rng(i).normal(280, 5, (3, 2, 4)) for i in range(5)]
    for s in samples:
        carry = a.update(carry, {"air_temperature": xp.asarray(s)}, xp)
    out, carry = a.emit(carry, {}, xp)
    np.testing.assert_allclose(np.asarray(out["air_temperature"]), np.mean(samples, 0), rtol=1e-14)
    assert int(out["n_samples"]) == 5
    out2, _ = a.emit(carry, {}, xp)          # reset after emit
    assert int(out2["n_samples"]) == 0

def test_time_min_max_and_snapshot():
    # samples 1.0, 5.0, -2.0 on a (2,) field: TimeMin emits -2.0, TimeMax 5.0,
    # Snapshot (update is a no-op, emit copies the fields passed at emit) emits the last

def test_derived_field_is_computed_before_accumulation():
    toa = Derived("toa_net_downward_radiative_flux", "W m^-2", ("lat", "lon"),
                  ["a", "b"], lambda xp, a, b: a - b)
    # TimeMean([toa]) of a=3, b=1 over 4 samples emits {"toa_net_downward_radiative_flux": 2.0, "n_samples": 4}

def test_default_names_differ_and_collisions_raise():
    a = TimeMean(["air_temperature"], emit=Monthly())
    b = TimeMean(["air_temperature"], emit=Every(days=1))
    assert a.name == "time_mean_monthly" and b.name == "time_mean_1d"
    check_unique_names([a, b])
    with pytest.raises(ValueError, match="time_mean_monthly"):
        check_unique_names([a, TimeMean(["eastward_wind"], emit=Monthly())])

def test_cell_methods():
    assert TimeMean(["x"], emit=Monthly()).cell_methods() == "time: mean"
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_analysis.py` — expect FAIL.
- [ ] **Step 3: Implement `climt/io/analysis.py`.** Carries are dicts of arrays (pytrees); `n_samples` is an array, not a Python int, so the carry traces. Snapshot's `emit` receives the current fields, so `DeviceAnalysis.emit` takes `(carry, fields, xp)`; `TimeMean` ignores `fields`. A name collision is the user's to resolve with `name=`.
- [ ] **Step 4: Run** — expect PASS (the `jnp` case with JAX installed).
- [ ] **Step 5: Commit** — `feat(io): analysis interface, Snapshot, TimeMean/Min/Max, Derived`.

---

### Task 3: Pressure levels and space reductions

**Files:**
- Create: `climt/io/fields.py`
- Modify: `climt/io/analysis.py` (apply `levels`, then `reduce`, in `update` and `Snapshot.emit`; extend `cell_methods`)
- Test: `tests/test_io_fields.py`

**Interfaces:**
- Produces:
  - `PressureLevels(pressures_pa)`: `apply(array, spec, fields, specs, xp) -> (array, ArraySpec)` — replaces `mid_levels` with `plev` (Pa); linear in log pressure using `fields["air_pressure"]`; NaN outside each column's range; monotonic in either direction along `mid_levels`, direction fixed at `bind` from the initial `air_pressure` (non-monotonic raises `ValueError`)
  - `GlobalMean()`: `apply(...)` — weights `cos(fields["latitude"])` over `("lat", "lon")`, NaN-ignoring; `cell_methods` `"area: mean"`
  - `ZonalMean()`: unweighted mean over `"lon"`, NaN-ignoring; `cell_methods` `"longitude: mean"`
  - `TimeMean(..., levels=PressureLevels([...]), reduce=ZonalMean())` composes as levels → reduce → accumulate; `cell_methods()` gives `"time: mean longitude: mean"`.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("xp", [np, pytest.param("jnp", marks=pytest.mark.jax)])
def test_pressure_levels_exact_for_log_linear_field(xp):
    p = climt.get_grid(nx=4, ny=3, nz=10)["air_pressure"].values        # (mid_levels, lat, lon), decreasing
    field = 3.0 * np.log(p) + 1.0
    out, spec = PressureLevels([85000.0, 30000.0]).apply(xp.asarray(field), SPEC, {"air_pressure": xp.asarray(p)}, SPECS, xp)
    np.testing.assert_allclose(np.asarray(out), 3.0 * np.log([[[85000.0]], [[30000.0]]]) + 1.0 + 0 * field[:2], rtol=1e-12)
    assert spec.dims == ("plev", "lat", "lon")

def test_pressure_levels_nan_outside_column():  # 120000 Pa and 1 Pa -> all NaN

def test_global_mean_is_area_weighted():
    # field = 1 at lat 0, 0 elsewhere on a 3-lat grid: weighted mean == cos(0)/sum(cos(lat))

def test_zonal_mean_ignores_nan():
    # a row with one NaN out of 4 longitudes averages the other three

def test_numpy_and_jax_agree():                    # @pytest.mark.jax; all three transforms, atol 1e-13

def test_reduced_mean_gets_its_own_default_name_and_cell_methods():
    b = TimeMean(["air_temperature"], emit=Monthly(), reduce=ZonalMean())
    assert b.name == "time_mean_monthly_zonal_mean"
    assert b.cell_methods() == "time: mean longitude: mean"
    check_unique_names([TimeMean(["air_temperature"], emit=Monthly()), b])
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_fields.py` — expect FAIL.
- [ ] **Step 3: Implement.** For pressure, per target: `k = xp.sum(logp_sorted < log_target, axis=level)`, clipped to `[1, n-1]`; gather both neighbours with `xp.take_along_axis`; weight linearly in log p; then `xp.where(inside, value, nan)`. No Python branching on values.
- [ ] **Step 4: Run** — expect PASS.
- [ ] **Step 5: Commit** — `feat(io): pressure levels, global and zonal means`.

---

### Task 4: The store

**Files:**
- Create: `climt/io/store.py`
- Test: `tests/test_io_store.py`

**Interfaces:**
- Produces:
  - `RunStore(root, plan_signature, epoch, time_kind)`; `RunStore.open(root) -> RunStore` (reads `run.json`)
  - `append_grids(group, time, bounds, arrays: dict, specs: dict, attrs: dict) -> None` — one time entry per call into `output.zarr/<group>` (CF time `"seconds since <epoch>"`, `calendar="proleptic_gregorian"`, or `units="s"` for elapsed time; `time_bnds(time, nv)`; per-variable `units`, `cell_methods`)
  - `append_table(group, df: pandas.DataFrame) -> None` — writes `<root>/<group>/part-NNNN.parquet`, NNNN = 4-digit, from the committed count
  - `commit() -> None` — writes `run.json` to a temp name and `os.replace`s it; records per group the committed emit count and last emit time, the epoch, the time kind and the plan signature
  - `truncate_to_commit() -> None` — resizes every zarr group's time-leading arrays and deletes parquet parts beyond `run.json`
  - `open_run(root) -> dict[str, xarray.Dataset | pandas.DataFrame]` — every group, cut at the commit point

- [ ] **Step 1: Write the failing tests**

```python
def test_round_trip_with_cf_time_and_bounds(tmp_path):
    s = RunStore(tmp_path, ("sig",), datetime(2000, 1, 1), "datetime")
    s.append_grids("time_mean_daily", datetime(2000, 1, 2),
                   (datetime(2000, 1, 1), datetime(2000, 1, 2)),
                   {"air_temperature": np.full((3,), 280.0), "n_samples": np.array(144)},
                   {"air_temperature": ArraySpec("degK", ("mid_levels",), (3,))},
                   {"air_temperature": {"cell_methods": "time: mean"}})
    s.commit()
    ds = open_run(tmp_path)["time_mean_daily"]
    assert ds["time"].values[0] == np.datetime64("2000-01-02")
    assert ds["air_temperature"].attrs["units"] == "degK"
    assert ds["air_temperature"].attrs["cell_methods"] == "time: mean"
    assert "time_bnds" in ds

def test_uncommitted_append_is_invisible_and_truncated(tmp_path):
    # append twice, commit once, append again without commit:
    # open_run shows 2; RunStore.open(...).truncate_to_commit() leaves zarr with 2

def test_table_parts(tmp_path):     # two appends+commits -> part-0000, part-0001; open_run concatenates

def test_zarr_2_and_3_layouts(tmp_path):   # parametrize zarr_format=2/3 where the installed zarr supports it
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_store.py` — expect FAIL.
- [ ] **Step 3: Implement** with `xarray.Dataset.to_zarr(store, group=..., mode="a", append_dim="time", consolidated=False)`; first write per group uses `mode="a"` without `append_dim`. Chunk along time so one chunk stays near 4 MB and scalars do not produce one file per emit.
- [ ] **Step 4: Run** — expect PASS.
- [ ] **Step 5: Commit** — `feat(io): zarr and parquet run store with an atomic commit point`.

---

### Task 5: Host analyses and the worker

**Files:**
- Create: `climt/io/host.py`
- Test: `tests/test_io_host.py`

**Interfaces:**
- Consumes: `Analysis` (Task 2), `PressureLevels` (Task 3).
- Produces:
  - `class HostAnalysis(Analysis)`: `on = "host"`; `inputs` (field names, optional `levels=`); `init(specs) -> carry`; `update(carry, fields: dict[str, np.ndarray], time) -> carry`; `emit(carry, time) -> (dict[str, np.ndarray] | pandas.DataFrame | None, carry)`
  - `HostWorker(store, maxsize=4)`: `submit(name, kind, payload)` where `kind` is `"samples"` (list of `(time, fields)`) or `"emit"` (`time, bounds`); blocks when full; `raise_pending()` re-raises the first worker exception in the caller's thread; `drain()` waits for everything submitted; `close()`
  - Host analyses' outputs are appended to the store by the worker (grids with `append_grids`, tables with `append_table`); the plan commits after `drain()` at each cut (Task 6)

- [ ] **Step 1: Write the failing tests**

```python
def test_samples_and_emits_arrive_in_order(tmp_path):   # a recording analysis sees times 1..10, emit after 5 and 10

def test_worker_exception_raised_in_caller():
    # update raises ValueError("boom"); after submit+drain, raise_pending() raises ValueError("boom")

def test_full_queue_blocks_not_drops():
    # an analysis that sleeps 0.05 s per update, maxsize=1, 20 submits: all 20 seen, submit took >= 0.5 s

def test_dataframe_emit_becomes_parquet_part(tmp_path)
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_host.py` — expect FAIL.
- [ ] **Step 3: Implement** with `queue.Queue(maxsize)` and one daemon `threading.Thread`.
- [ ] **Step 4: Run** — expect PASS.
- [ ] **Step 5: Commit** — `feat(io): host analyses on a bounded worker thread`.

---

### Task 6: `OutputPlan`, the numba builder, and the sympl Monitor

**Files:**
- Create: `climt/io/plan.py`, `climt/io/monitor.py`
- Modify: `climt/_core/column_model.py` (`ColumnModel.run`)
- Test: `tests/test_io_plan_numba.py`

**Interfaces:**
- Consumes: Tasks 1–5.
- Produces:
  - `OutputPlan(root, analyses, *, resume=None, max_stretch=timedelta(days=1), host_queue=4)`; `.close(emit_partial=False)`; `.monitor() -> PlanMonitor`; `.signature() -> tuple`; the builder protocol above
  - `bind` raises `KeyError("<analysis>: <field> is not in the model")` for a missing field; it records the epoch (the start time of the first `bind`, or the store's epoch on resume)
  - The first period of each time analysis starts at the run's start time, not the schedule's period start (partial period; `time_bnds` and `n_samples` say so)
  - `ColumnModel.run(n_steps, output_every=1, outputs=None)`: when `outputs` is an `OutputPlan`, step in Python, call `device_step` with `xp=numpy` after every step, `at_cut` at each stretch end, return `None`; a list keeps today's behaviour and `RunResult`
  - `PlanMonitor(plan)`: a `sympl.Monitor`; `store(state)` converts the state with the active backend to canonical numpy arrays (works for `DataArray` and `UnytStateContainer`), binds on first call, and drives the same protocol with one step per call

- [ ] **Step 1: Write the failing tests**

```python
def test_time_mean_equals_mean_of_snapshots(tmp_path):
    # build_column_model on demo_state("earth") with surface, dt=10 min
    plan = OutputPlan(tmp_path, [TimeMean(["air_temperature"], emit=Every(hours=6)),
                                 Snapshot(["air_temperature"], emit=Every(minutes=10))])
    model.run(72, outputs=plan); plan.close()
    out = open_run(tmp_path)
    snaps = out["snapshot_10min"]["air_temperature"].values.reshape(2, 36, -1)
    np.testing.assert_allclose(out["time_mean_6h"]["air_temperature"].values.reshape(2, -1),
                               snaps.mean(1), rtol=1e-13)

def test_one_plan_across_two_runs_equals_one_run(tmp_path)   # run(36)+run(36) == run(72), same store

def test_mid_period_start_is_partial(tmp_path):
    # start 2000-01-01 03:00, daily mean, run 1 day: first emit bounds (03:00, 1/2 00:00), n_samples 126

def test_missing_field_raises_keyerror_naming_both(tmp_path)

def test_list_outputs_still_return_runresult()

def test_host_analysis_error_raises_in_run_at_next_cut(tmp_path):
    # HostAnalysis whose update raises RuntimeError("tracker failed"), emit=Every(hours=1), dt=10 min:
    # model.run(12, outputs=plan) raises RuntimeError("tracker failed"); run.json commits only the first hour

def test_monitor_matches_built_model(tmp_path):
    # demo sympl_loop with plan.monitor().store(state) each step vs build_column_model + plan: same daily mean, rtol 1e-12

def test_monitor_with_unyt_backend(tmp_path):
    # sympl.set_backend(climt.UnytBackend()); monitor.store(state); stored units == state units
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_plan_numba.py` — expect FAIL.
- [ ] **Step 3: Implement `climt/io/plan.py`** (the protocol; `at_cut` hands emits to the store, host samples and emits to the worker, then `drain()`, `raise_pending()`, `commit()`).
- [ ] **Step 4: Implement the `ColumnModel.run` branch and `climt/io/monitor.py`.**
- [ ] **Step 5: Run** the new tests and `tests/test_column_model.py` — expect PASS.
- [ ] **Step 6: Commit** — `feat(io): OutputPlan, numba ColumnModel and sympl Monitor`.

---

### Task 7: The JAX builders

**Files:**
- Modify: `climt/_core/column_model_jax.py` (`JaxColumnModel.run`, `run_function`), `climt/_core/gcm_jax.py` (`JaxGCM.run`, `run_function`)
- Create: `climt/io/_jax.py` (the stretch kernel shared by both models)
- Test: `tests/test_io_plan_jax.py`

**Interfaces:**
- Consumes: the builder protocol (Task 6).
- Produces:
  - `make_stretch_kernel(step_fn, plan, n_steps, host_samples: dict[str, int], static_fields) -> jitted f(state, params, model_carry, analysis_carries, step_index0) -> (state, model_carry, analysis_carries, host_buffers)` — one `lax.scan` of length `n_steps`; each step calls `step_fn`, then `plan.device_step(..., xp=jnp)` with each analysis gated by `lax.cond((step_index - offset) % every == 0, …)`; host-requested (transformed) fields are written into preallocated buffers of shape `(host_samples[name], *shape)` with `lax.dynamic_update_index_in_dim`
  - Emits at the end of a stretch: `plan.device_emit(..., xp=jnp)` inside the same jitted function, so only emitted arrays and host buffers are copied to the host
  - Compiled kernels cached on the model by `(n_steps, tuple(sorted(host_samples.items())), plan.signature())`
  - `JaxColumnModel.run(n_steps, params=None, outputs=plan)` / `JaxGCM.run(...)`: loop over `plan.stretches(...)`, return `None`
  - `run_function(n_steps, plan)` on both: pure `(state, params, carry) -> (state, carry, emitted: dict[str, dict[str, array]])`; refused (`ValueError`) if the plan has a host analysis, a `Checkpoint`, or a root other than `None`; `OutputPlan(None, analyses)` is the in-memory plan for this

- [ ] **Step 1: Write the failing tests**

```python
def test_jax_matches_numba_for_the_same_plan(tmp_path):
    # demo column, earth, dt=10 min, 2 days; TimeMean daily + Snapshot 6h + GlobalMean;
    # rtol as in tests/test_column_model_jax.py::_assert_models_match

def test_static_field_is_available():   # GlobalMean needs latitude, which is static in the JAX builders

def test_only_emitted_arrays_cross():
    # jax.make_jaxpr of the stretch kernel: its outputs are the emitted means and host buffers, not the full state record

def test_grad_through_a_monthly_mean():
    # JaxColumnModel, OutputPlan(None, [TimeMean(["surface_temperature"], emit=Every(days=2))]),
    # f(p) = emitted mean from run_function(288, plan) with a jax_parameters parameter p;
    # jax.grad(f) matches a central difference with step 1e-4, rtol 1e-4 (pattern: tests/test_column_model_jax_gradients.py)

def test_gcm_daily_zonal_mean_is_finite(tmp_path):
    # _gcm_state("earth", ...) from tests/test_build_gcm_jax.py (nx=79, ny=40, nz=25), 1 day:
    # TimeMean(["air_temperature"], emit=Every(days=1), reduce=ZonalMean()) has shape (1, 25, 40), all finite

def test_host_tracker_receives_pressure_level_slices(tmp_path):
    # a recording HostAnalysis(inputs=["northward_wind"], levels=PressureLevels([30000.0]), sample=Every(hours=6));
    # it sees arrays of shape (1, lat, lon) at 6 h spacing
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_plan_jax.py` — expect FAIL.
- [ ] **Step 3: Implement `climt/io/_jax.py`** and the `run`/`run_function` branches in both models. Reuse each model's `_step`; merge `self._static_raw` into `fields`.
- [ ] **Step 4: Run** the new tests plus `tests/test_column_model_jax.py tests/test_build_gcm_jax.py tests/test_column_model_jax_gradients.py` — expect PASS.
- [ ] **Step 5: Commit** — `feat(io): OutputPlan in the JAX column and GCM builders`.

---

### Task 8: Checkpoints, resume, `run_until` and signals

**Files:**
- Modify: `climt/io/plan.py` (`Checkpoint`, resume, signals), `climt/_core/column_model.py`, `climt/_core/column_model_jax.py`, `climt/_core/gcm_jax.py`
- Test: `tests/test_io_restart.py`

**Interfaces:**
- Consumes: Tasks 4, 6, 7.
- Produces:
  - `Checkpoint(every, keep=2)` — an entry in `analyses`; its times are cuts
  - `model.checkpoint() -> dict` (numpy and Python values only, picklable) and `model.restore(dict)` on all three models:
    - `ColumnModel`: `state`, `time`, `step_index`, `_history`, `_cached`, `_surface_carry`
    - `JaxColumnModel`: `state`, `_carry` (AB history, `cached`, `surface`), `time`, `step_index`
    - `JaxGCM`: `state`, `_carry` (including `spec_state`), `time`, `step_index`
  - Checkpoint on disk: `<root>/checkpoints/ckpt-<ISO time>/checkpoint.pkl` holding `{"model": model.checkpoint(), "device": carries, "host": host carries, "commit": run.json contents, "signature": plan.signature()}`, written to a temp name then renamed; the newest `keep` are kept
  - `OutputPlan(..., resume="latest" | path)`: at `bind`, restores the model and carries, truncates the store to the checkpoint's commit point, and refuses (`ValueError`, both signatures in the message) a plan whose signature differs
  - `model.run_until(end_time, outputs=plan)` on all three models: runs `(end_time - model.time) / timestep` steps (must be whole; `<= 0` does nothing)
  - During `run`, SIGTERM and SIGINT (main thread only) set a flag; at the next cut the plan writes a checkpoint and `run` raises `climt.io.RunInterrupted`; previous handlers are restored on exit
  - `close(emit_partial=False)`: the open period is not emitted unless `emit_partial=True`; if the plan has a `Checkpoint`, `close` writes one so the open period survives

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("backend", ["numba", pytest.param("jax", marks=pytest.mark.jax)])
def test_resume_mid_month_equals_uninterrupted(tmp_path, backend):
    # A: run_until(2000-02-01) in one go, monthly TimeMean + Checkpoint(Every(days=5))
    # B: run_until(2000-01-12), drop the model, rebuild from the initial state,
    #    OutputPlan(..., resume="latest"), run_until(2000-02-01)
    # the January mean in A and B is identical (atol 0), and the stores have the same groups and lengths

def test_resume_truncates_uncommitted(tmp_path)   # append beyond the commit by hand, resume, length back at commit

def test_resume_with_different_plan_refused(tmp_path)

def test_run_until_twice_is_a_noop_the_second_time(tmp_path)

def test_sigterm_checkpoints_at_next_cut(tmp_path):
    # a host analysis that calls os.kill(os.getpid(), signal.SIGTERM) on its first update;
    # run raises RunInterrupted, a checkpoint exists, its time is the first cut after the signal

def test_close_keeps_open_period_in_checkpoint(tmp_path)

def test_gcm_checkpoint_round_trip():   # @pytest.mark.jax; restore(checkpoint()) then run(6) equals run(6) from the original, atol 0
```

- [ ] **Step 2: Run** `... pytest -q tests/test_io_restart.py` — expect FAIL.
- [ ] **Step 3: Implement `checkpoint`/`restore`/`run_until`** on the three models (JAX carries via `jax.device_get` and back with `jnp.asarray`, keeping dtypes).
- [ ] **Step 4: Implement `Checkpoint`, resume, signals and `close`** in `climt/io/plan.py`.
- [ ] **Step 5: Run** — expect PASS.
- [ ] **Step 6: Commit** — `feat(io): checkpoints, resume, run_until and SIGTERM`.

---

### Task 9: The worked example, docs and history

**Files:**
- Modify: `examples/aquaplanet/run.py`, `HISTORY.rst`, `docs/_quarto.yml` (sidebar)
- Create: `docs/user-guide/output.qmd`
- Test: `tests/test_aquaplanet_example.py`

**Interfaces:**
- Consumes: everything above.

- [ ] **Step 1: Write the failing test** — in `tests/test_aquaplanet_example.py` (it already runs the example; follow `test_column_day_writes_the_floor_heat_and_profiles`), add `test_output_plan_store(planet="earth", mode="column", backend)` for `backend in ("numba", "jax")`: `main(["--planet", "earth", "--mode", "column", "--days", "2", "--backend", backend, "--out", str(tmp_path)])`; `open_run(tmp_path / <the run's directory>)` has the daily global-mean and zonal-mean profile groups with 2 times and one checkpoint. Update the existing test's assertions about the old netCDF output to the new store in the same step. The example's numba paths (column and GCM) are plain sympl loops and go through `plan.monitor()`; there the checkpoint holds the plan's carries and commit point only.
- [ ] **Step 2: Run it** — expect FAIL.
- [ ] **Step 3: Rewrite `examples/aquaplanet/run.py`** on one `OutputPlan`: daily `TimeMean(..., reduce=GlobalMean())` and `TimeMean(..., reduce=ZonalMean())` of its `PROFILE_FIELDS`, a daily `TimeMean` of a `Derived("toa_net_downward_radiative_flux", …)` with `GlobalMean`, `Checkpoint(Every(days=30))`, `resume="latest"`. The JAX path goes through `run_until`; the numba path through `plan.monitor()`. Delete the hand-written accumulators and the netCDF checkpoint code.
- [ ] **Step 4: Write `docs/user-guide/output.qmd`**: the organising idea, schedules, device vs host analyses, pressure levels, the store layout, restarts, differentiating through `run_function`, and a host analysis using waper's forward linker (`waper.tracking.feature_tracks.track_features`) as a non-executed code block. Log-pressure axes in any figure (teaching-notebook style).
- [ ] **Step 5: `HISTORY.rst`** — an **Added** entry for `climt.io` (every public name) and the `io` extra; a **Changed** entry for `examples/aquaplanet/run.py`.
- [ ] **Step 6: Run** `tests/test_aquaplanet_example.py`, then the full suite: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`. Compare failures with `feature/jax-build` and report any that are new.
- [ ] **Step 7: Commit** — `docs(io): aquaplanet example on OutputPlan, user guide, history`.
