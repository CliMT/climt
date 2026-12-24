# Filters for output plans: design

Date: 2026-12-24. Branch: `feature/output-filters`, from `develop` 0dbb15cb.
Extends `2026-12-20-output-plan-design.md`.

## Intent

Say what an analysis sees as a sentence whose parts can each change: "track
Rossby wave packets in the 3-hourly mean of v at 300 hPa".

```python
RWPTracker(["northward_wind"], emit=Monthly(),
           filters=[PressureLevels([30000]), Mean(Every(hours=3))])

TimeMax(["air_temperature"], emit=Monthly(),      # monthly maximum of daily means
        filters=[Mean(Every(days=1))])
```

Before this, `PressureLevels` had a fixed slot (`levels=`, then `reduce=`), a
host analysis took no `reduce=`, and a time mean could only be stored: a tracker
sampling every 3 hours got the wind of one step, not the mean of 18.

## Goals

- `filters=[...]` on every analysis, device and host, run in the order written.
- `Mean(Every(...))`, a time mean that feeds what follows it.
- The running mean lives on the device, in the scan carry and in checkpoints. A
  run resumed inside a window writes the same store as an uninterrupted one.
- Same results from the numba builder, the JAX builders and the sympl monitor.
- `levels=` and `reduce=` keep their results, names, signatures and
  `cell_methods`, bit for bit, so stores and checkpoints already written resume.

## Non-goals

- Horizontal regridding (Joy, 24 Dec: vertical only for now). It would be one
  more filter with the existing `spec`/`apply` interface.
- Windowed minimum and maximum. `TimeMax` over `Mean` works; the mean of daily
  maxima does not, yet.
- Sharing one running mean between analyses.

## Approaches

1. **An ordered list on each analysis (chosen by Joy, 24 Dec).** Reads in the
   order it runs; the next filter is one more entry. Two analyses with the same
   filters each keep their own mean.
2. **Analyses that feed analyses** (`RWPTracker(TimeMean(...))`). No new class,
   shared means; but order comes from nesting, and averaging before
   interpolating needs `air_pressure` listed by hand.
3. **Average on the host, before the tracker.** Smallest change, but the field
   crosses to the host every step and device analyses gain nothing.

## Behaviour

**Order.** `[PressureLevels, Mean]` averages the wind on the pressure surface.
`[Mean, PressureLevels]` averages the wind on model levels, then interpolates
with the mean pressure of the same window.

**What a filter reads.** The model fields a filter names in `requires`
(`air_pressure`, `latitude`) go through the filters before it too. That is how
the mean pressure above arises, and why `[ZonalMean, PressureLevels]` uses the
zonal-mean pressure. A filter that cannot act on such a field (no `lon` to
average) leaves it unchanged. A filter sees only the fields it names.

**Windows.** `Mean(Every(p))` closes at multiples of `p` from 00:00 of the
epoch's date, as emits do. What follows it runs once per window, and a host
analysis gets the window's *end* as `time`. A run that starts inside a window
closes a shorter first one. Each window counts as one sample downstream, so
`n_samples` counts windows.

**`sample=`** keeps its meaning, how often the model is read: `sample=Every(hours=1)`
with `Mean(Every(hours=3))` averages 3 samples.

**Schedules must nest**, or a mean would straddle an output period. `sample`
divides the first window, each window divides the next, and the last divides the
emit period (one day, for `Monthly`). Anything else is a `ValueError` when the
analysis is made.

**NaN.** Unchanged: filters after `PressureLevels` ignore NaN, and time
aggregates then store `n_valid_<field>`. A window mean is valid if any of its
samples is. Before `PressureLevels`, NaN propagates.

**`close(emit_partial=True)`** closes open windows first, so the last steps
reach the partial output.

**Refused:** `filters=` with `levels=` or `reduce=`; two `PressureLevels`; `Mean`
in a `Snapshot` (use `TimeMean(emit=Every(hours=3))`).

**Metadata.** The default name appends the filters' labels in order
(`rwp_tracker_monthly_plev300_mean3h`). With `filters=`, `cell_methods` lists the
operations in the order applied, as CF asks:
`time: mean (comment: over 3h) time: maximum`.

## How

- `climt/io/filters.py` holds `Mean`, the averaging kernels (`TimeMean` calls the
  same ones, so there is one implementation) and `FilterChain`, which splits the
  list at each `Mean` and works out the specs in between. `FilterChain` is
  internal. It is not a plug-in layer: filters keep the `spec`/`apply` interface
  that `levels=` and `reduce=` already have, and those two become chains.
- A window keeps its sums after it closes and is cleared by the next sample. The
  closed mean is thus read from the carry by device and host analyses alike,
  with no second buffer.
- A window sums departures from its first sample, so a constant field (a
  coordinate a tracker reads) comes out with its exact value whatever the
  number of samples.
- Window carries sit in `plan.carries` under `<analysis>/<i>`, so checkpoints,
  the layout check and `run_function` cover them unchanged.
- The builder protocol gains `filter_step(carries, fields, step_index, xp)`,
  called once per step before `device_step` and `host_step`.
