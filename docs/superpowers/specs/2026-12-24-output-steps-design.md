# Outputs made of steps: design

Date: 2026-12-24. Branch: `feature/output-filters`, from `develop` 0dbb15cb.
Replaces the user-facing API of `2026-12-20-output-plan-design.md`; the store,
the schedules, the stretches and the restarts of that design stay.

## Intent

One way to say what a run writes. An `Output` is a name, a list of fields and a
list of steps; whatever leaves the last step is written under the name.

```python
Output("daily", fields, [PressureLevels(levels), Mean(Every(days=1))])
Output("hottest_day", ["surface_temperature"], [Mean(Every(days=1)), Max(Monthly())])
Output("rwp", ["northward_wind"], [PressureLevels([30000]), Mean(Every(hours=3)),
                                   RWPTracker(Monthly(), config)])
```

## Why it replaces the old API

`TimeMean(emit=...)` both averaged and decided when to write. A first version of
this branch added `filters=[...]` beside it. Joy, 24 Dec: "That doesn't look like
a composable API, just a second one doing the same thing." So `TimeMean`,
`TimeMin`, `TimeMax`, `Snapshot`, `Analysis`, `DeviceAnalysis`, `HostAnalysis`
and the keywords `levels=`, `reduce=`, `sample=`, `emit=` and `filters=` go, with
no aliases. `climt.io` is in no numbered release, and only two example scripts
use it. A run started with the old names finishes on the climt that started it.

## Steps

| Kind | Built in | Your own |
|---|---|---|
| `Transform`: acts at one time | `PressureLevels`, `ZonalMean`, `GlobalMean` | `apply(field, xp, **fields named in requires)`, and `spec(spec)` if the dimensions change |
| `TimeStep`: takes a period, passes one result on at its end | `Sample`, `Mean`, `Min`, `Max` | `init(specs, xp)`, `update(carry, fields, xp)`, `value(carry, xp)` |
| `HostStep`: Python on numpy, last in the list | none | `init(specs)`, `update(carry, fields, time)`, `emit(carry, time)` |

Transforms and time steps run on the device, in numpy or inside the JAX scan.

## Rules

- **An output needs a time step or a host step**, or nothing says when to write.
- **Periods nest**: each is a whole multiple of the one before it. `Monthly()` can
  only be the last period, and what precedes it must divide a day.
- **A host step comes last.** It gets one call per result of the last time step
  (per model step if there is none), with the end of the period as `time`.
- **One `PressureLevels` per output.**
- **The model fields a transform names in `requires`** pass through the steps
  before it. A transform acts on them only if it changes their dimensions:
  `ZonalMean` must average the pressure too, but a step that takes anomalies
  must leave it alone. Every time step but `Sample` takes their *mean*, so
  `[Max(...), PressureLevels(...)]` interpolates with the mean pressure. A
  transform sees only the fields it names.
- **NaN** propagates, except after `PressureLevels`, where it means "no value
  here" and is ignored. If the last step is a `Mean`, `Min` or `Max` after
  `PressureLevels`, `n_valid_<field>` counts the valid samples.
- **`n_samples`** is written by every output without a host step whose last time
  step is not a `Sample`. It counts what that step received.
- **`time_bnds`** is written by every output that covers a period; a last step
  of `Sample` is instantaneous and has none.
- **`cell_methods`** lists the operations in the order applied, as CF asks.
- **`close(emit_partial=True)`** ends every open period at the current time and
  hands it on. A `Sample` passes nothing between its times.

## How

- `steps.py` holds the steps; `output.py` holds `Derived`, `Output` and
  `BoundOutput`, an output with the specs of its fields before every step.
- Each time step but `Sample` has a carry in `plan.carries` under
  `<output>/<k>`. A period's carry stays until the next sample clears it, so its
  result can be read after it ends, by the next step and by the host alike.
  `Sample` needs no carry: periods nest, so its input is there when it fires.
- A period that ends inside the scan closes by a gate on `step_index`. The last
  device step closes at a cut, where `Monthly()` is known.
- `Mean` sums departures from the period's first sample. A constant field (a
  coordinate a tracker reads) keeps its exact value; other means differ from the
  old `TimeMean` at round-off.
- The builder protocol is `device_step` (pure), `host_step`, then `stepped`, which
  hands the plan the new carries and counts the step.
- Checkpoints are format 2. Format 1 is refused with a message that says which
  climt to finish the run with.

## Non-goals

Horizontal regridding (it would be one more `Transform`); sharing a running mean
between outputs.
