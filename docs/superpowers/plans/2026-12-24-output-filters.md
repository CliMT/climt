# Output Filters Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `filters=[...]` on every `climt.io` analysis, run in order, with a time mean that can feed a tracker.

**Architecture:** A `FilterChain` is split at each `Mean`. The plan advances the windows once per step in the carry (`filter_step`); an analysis then updates when its last window closes, on that window's mean. `levels=`/`reduce=` become a chain without windows.

**Tech Stack:** numpy, JAX (`lax.cond` in the scan), pytest.

**Spec:** `docs/superpowers/specs/2026-12-24-output-filters-design.md`

## Global Constraints

- `levels=`/`reduce=` keep results, names, signatures and `cell_methods` bit for bit; every existing `tests/test_io_*.py` passes unedited, but for the list of public names.
- Device code is written once against `xp` and never branches on array values.
- `import climt` does not import `climt.io`.
- One averaging implementation: `TimeMean` and `Mean` call the same kernels.
- No push, no pull request.

## Review Focus

- A run that starts inside a window (01:00 with 3-hour windows): first mean over the steps it has. (Task 2)
- A stretch cut or checkpoint inside a window: same store as an uninterrupted run. (Tasks 2, 3)
- A target below the surface for part of a window: mean over the valid samples, no NaN. (Task 1)
- `close(emit_partial=True)` inside a window: the last steps are counted, for device and host. (Task 2)
- A monitor whose host step raises: the window carries do not run ahead of the plan. (Task 2)

---

### Task 1: `Mean`, `FilterChain` and `filters=`

**Files:** create `climt/io/filters.py`, `tests/test_io_filters.py`; modify `climt/io/analysis.py`, `climt/io/fields.py`, `climt/io/host.py`, `climt/io/__init__.py`.

**Produces:**
- `Mean(over: Every)`: `.over`, `.label == "mean3h"`, `.requires == ()`, `.signature()`, `.cell_methods()`.
- `FilterChain(filters, nan_from=None)`: `.filters`, `.windows` (positions of each `Mean`), `.requires`, `.check_schedules(sample, emit)`, `.coords()`, `.gives_nan`, `.bind(raw_specs, specs) -> BoundChain`.
- `BoundChain`: `.specs` (output specs), `.source(raw, fields)`, `.run(values, start, stop, xp)`, `.window_init(i, xp)`, `.window_add(i, carry, values, closes, xp)`, `.window_mean(i, carry, xp)`.
- `Analysis.chain`, `Analysis.bind_filters(specs) -> BoundChain`, keyword `filters=` on every analysis.

- [x] Tests, for numpy and jnp where they compute: order (`[PressureLevels, Mean]` and `[Mean, PressureLevels]` against hand-computed means); `filters=[L, R]` equals `levels=L, reduce=R`; `[ZonalMean, PressureLevels]` uses zonal-mean pressure; part-valid window; the refusals; names, signatures, `cell_methods`; signatures without `filters=` equal the literal tuples of before.
- [x] Run, see them fail; implement; run with all `tests/test_io_*.py` that use no model.
- [x] Commit.

### Task 2: the plan, the numba builder and the monitor

**Files:** modify `climt/io/plan.py`, `climt/io/monitor.py`, `climt/_core/column_model.py`; test `tests/test_io_filters.py`.

**Produces:** `OutputPlan.filter_step(carries, fields, step_index, xp) -> carries`; `host_values(analysis, fields, xp, carries)`; `host_step(samples, fields, step_index, time, xp, carries)`; `gates` with one entry per window.

- [x] Tests on the dry column (10-minute step): a host analysis gets the 3-hour means and their end times; monthly-style maximum of means; two chained `Mean`s; `sample=`; start inside a window; `max_stretch` shorter than the window; `emit_partial`; monitor equals builder; monitor whose host filter raises.
- [x] Run, see them fail; implement; run all model-based io tests.
- [x] Commit.

### Task 3: JAX and restarts

**Files:** modify `climt/io/_jax.py`; test `tests/test_io_filters.py`.

- [x] Tests: JAX equals numba for one plan with device and host filters; only window means cross to the host; resume inside a window equals uninterrupted (both backends); gradient through a `Mean` is finite and matches a finite difference.
- [x] Run, see them fail; implement; run the JAX io tests.
- [x] Commit.

### Task 4: docs and the full suite

**Files:** modify `docs/user-guide/output.qmd`, `HISTORY.rst`.

- [x] Section "Filters" in place of "Pressure levels"; waper example on 3-hourly means; HISTORY entry.
- [x] Full suite, failures compared with `develop`; commit.
