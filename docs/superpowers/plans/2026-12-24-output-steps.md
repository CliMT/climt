# Outputs Made of Steps Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the analysis classes of `climt.io` by one `Output(name, fields, steps)`.

**Architecture:** `BoundOutput` splits the steps at each time step. The plan keeps one carry per time step, advances them in `device_step`, and writes what leaves the last step at each cut.

**Tech Stack:** numpy, JAX (`lax.cond` in the scan), pytest.

**Spec:** `docs/superpowers/specs/2026-12-24-output-steps-design.md`

## Global Constraints

- No alias for a removed name; `git grep` finds none outside `docs/superpowers`.
- Stored values equal those of `develop` to round-off (rtol 1e-12), on numba and JAX.
- The AMIP and aquaplanet examples keep their group names.
- Device code never branches on array values; `import climt` does not import `climt.io`.
- Every behaviour the old tests covered stays covered.

## Review Focus

- `Output("x", "air_temperature", ...)`: a string where a list belongs is refused, not read letter by letter.
- A transform of the user's that changes the shape but not `spec`: an error naming it, not a mislabelled store.
- A tracker's coordinates have the same bits after a full and a short period.
- A run that starts, is cut, is killed or is closed inside a period.
- A store or checkpoint of the old API: refused with a message that says what to do.

## Tasks

- [x] 1. `steps.py`, `output.py`, `host.py`; `tests/test_io_steps.py` on made-up fields.
- [x] 2. `plan.py`, `monitor.py`, `_jax.py`, `column_model.py`; the plan, JAX and restart tests moved over.
- [x] 3. Examples, scripts and their tests; comparison with `develop`.
- [x] 4. `output.qmd` rewritten, `output_recipes.qmd` with code that has been run, HISTORY.
- [ ] 5. Full suite.
