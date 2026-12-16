# Post-2026 Style Refactor Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Bring the code written since February 2026 back to the readability of the pre-2026 components, with outputs unchanged.

**Architecture:** In a pre-2026 component, three things live in separate layers: the state interface (property dicts), the units, and a short vectorised physics body. Much post-2026 code puts these together, and the costs pile up in three places. Superseded versions are still kept (Emanuel v1, v2 and v3). Test-only copies of the physics are written by hand (`_sundqvist_step_numpy`). And long numba kernels take wide signatures, with magic numbers and many switches written inline. Not all of it is like this: `surfaces.py` on `feature/ocean-ladder` is well decomposed. Every task changes structure only. It is proved behaviour-preserving by golden outputs recorded before anything moves, and a ruff ratchet stops the problem coming back.

**Tech Stack:** Python 3.10–3.12, numpy, numba (optional; `climt/_core/backend.py:jit_compile`), JAX (optional ports), sympl, pytest, ruff.

**Spec:** No separate spec. The review that motivates this plan is the "Why" section below. The style rules this plan writes down are Task 6.

## Why (the review this plan argues from)

Sampled on 2026-12-16: `grid_scale_condensation.py` and `emanuel/component.py` (pre-2026); `sundqvist_condensation.py`, `emanuel/pure_python*.py`, `simple_boundary_layer/component.py`, `simcloud/component.py` and `surfaces.py` (ocean-ladder) (post-2026).

- **Superseded versions are still live.** Emanuel has `pure_python.py` (v1, 895 lines), `pure_python_v2.py` (1066 lines) and `pure_python_v3.py` (1083 lines), plus `kernel_jax.py` and the Fortran/C extension. v3 is the one `climt` exports. v1 survives only as the oracle in `tests/test_emanuel_v3_parity.py`. `tests/test_emanuel_optimization.py::test_emanuel_v2_parity` is a copy of that same test. v2 survives only through `EmanuelConvectionPythonComponent`, which nothing imports. Three scripts named like tests (`tests/verify_v3_basic.py`, `tests/verify_nonzero_parity.py`, `tests/compare_emanuel_parity.py`) import v1/v2.
- **Test-only copies of the physics.** `sundqvist_condensation.py:502-766` repeats the jit kernels as `_cover_sbk89_py`, `_liquid_fraction_and_slope_py`, `_supersat_guard_layer_py` and `_sundqvist_step_numpy`. Only `tests/test_sundqvist_condensation.py` uses them. The magic numbers 250, 268 and 233 appear 10 times in the file because of this.
- **Long kernels.** Examples: `_step5_and_6_column` (Sundqvist; nested `use_*` switches and the literals 250, 268, 233, 17, 18, 0.15, 1.07); `_boundary_layer_kernel` (168 lines, 25 arguments); `sundqvist_condensation.py` (1040 lines in one file).
- **No enforced gate.** flake8 runs with `max-line-length = 150` and no complexity rule.

**Not a problem, so this plan keeps them:** the numba/JAX twins (`kernel_jax.py`, `simcloud/kernels_jax.py`). They exist for differentiability and are parity-tested. The NumPy `simcloud_core` beside `simcloud_kernel` is also kept: it is the runtime path when numba is absent (Pyodide). The rule Task 6 writes down: *a second implementation of the same physics stays only if it runs in production on some backend, and then it carries a parity test. A copy kept only for tests, or a superseded version, is deleted and its outputs are frozen as golden fixtures.*

## Global Constraints

- **Gate:** start only when `feature/ocean-ladder` (which carries the Codron ocean) and `feature/unified-spectral` (the SOCRATES builder) are both merged into `develop`. Task 0 checks this.
- Do not touch `climt/_components/sea_ice/` until `feature/sea-ice-itd` has landed. Do not touch `build_column_model` either.
- Outputs must not change. Golden comparisons use `rtol=1e-12, atol=1e-14`, unless a task states otherwise.
- Every refactored module keeps working with numba absent (the `py310-pure` tox environment).
- No mass reformatting (`ruff format` is not run). Only lines a task changes are restyled, so the blame history stays readable.
- Environment: run the full suite in conda env `climt-dev` with `PYTHONPATH=$PWD` (inside a worktree), and always pass `--deselect tests/test_hd209458b_reproduction.py`.
- Public names stay importable from `climt` (`EmanuelConvection`, `EmanuelConvectionPython`, `SundqvistCondensation`, `SimpleBoundaryLayer`). Private module paths may move.

## Review Focus

1. **Golden fixtures that test nothing.** A golden recorded from a state where convection or condensation never fires would pass for any refactor. Every golden case asserts that some output is nonzero (Task 1).
2. **Memory across calls.** `SundqvistCondensation` with `closure="sbk89"` keeps the previous step's state (`reset_memory`, the moisture-supply terms). A single-call golden would miss a bug in moving that memory. Golden cases call the component three times in a row (Task 1).
3. **Runs without numba.** After the Sundqvist twin is deleted, the no-numba path is the `.py_func` of the jit kernels. A test runs the component with numba disabled (Task 4).
4. **Numba compile of split kernels.** Helpers taken out of a `parallel=True` kernel must themselves be `@jit_compile`, or numba fails on the first call. The golden test runs the compiled path whenever numba is installed (Tasks 4 and 5).
5. **Private imports elsewhere in the repo.** Examples, notebooks and `scripts/experiments/` may import `climt._components.sundqvist_condensation` or `emanuel.pure_python_v3`. Each move task greps the whole repo, not only `climt/` and `tests/` (Tasks 3 and 4).

---

### Task 0: Gate and baseline

**Files:** none changed.

- [ ] **Step 1: Check the gate**

Run: `git merge-base --is-ancestor feature/ocean-ladder develop && git merge-base --is-ancestor feature/unified-spectral develop && echo GATE-OK`
Expected: `GATE-OK`. If not, stop and tell the user which branch has not landed.

- [ ] **Step 2: Rebase this branch onto develop**

Run: `git rebase develop` (on `chore/style-refactor`)
Expected: clean rebase. The only commit is this plan.

- [ ] **Step 3: Recheck the target list**

Run `wc -l` on `climt/_components/sundqvist_condensation.py`, `climt/_components/emanuel/pure_python*.py` and `climt/_components/simple_boundary_layer/component.py`. Also run `git log --oneline develop -- <same files> | head`. If a merged branch reshaped one of these files, write down what changed in this plan, under the task that owns the file, before starting that task.

- [ ] **Step 4: Run the full suite as the baseline**

Run: `conda run -n climt-dev env PYTHONPATH=$PWD python -m pytest tests -x -q --deselect tests/test_hd209458b_reproduction.py`
Expected: all pass. Record the pass/skip counts in the commit message of Task 1.

### Task 1: Golden outputs for every refactor target

**Files:**
- Create: `tests/states.py`, which holds the shared state builders, moved here
- Create: `tests/test_golden_outputs.py`
- Create: `tests/golden/*.npz` (written by record mode)
- Modify: `tests/test_emanuel_v3_parity.py` and `tests/test_sundqvist_condensation.py`, which now import the builders from `tests/states.py`

**Interfaces:**
- Produces: `tests.states.emanuel_state(nlev: int, ncol: int, moisture_type: str) -> dict`. This is `create_test_state` from `test_emanuel_v3_parity.py`, moved without change.
- Produces: `tests.states.emanuel_python_state(state: dict) -> dict[str, np.ndarray]`. It builds the hPa, `(nlev, ncol)` dict that `test_emanuel_v3_parity.py:46-55` builds inline.
- Produces: `tests.states.sundqvist_default_params(**overrides)`, `tests.states.sundqvist_multi_regime_columns(params)` and `tests.states.sundqvist_column_state(...)`. These are `_default_params`, `_make_multi_regime_columns` and `_make_column_state`, moved without change.
- Produces: `tests.test_golden_outputs.check_golden(name: str, outputs: dict[str, np.ndarray], rtol=1e-12, atol=1e-14) -> None`. When `CLIMT_RECORD_GOLDEN=1` it writes `tests/golden/{name}.npz`. Otherwise it loads the file, asserts the same key set, and runs `assert_allclose` on each key.

- [ ] **Step 1: Move the builders into `tests/states.py` and repoint the two test files**

Run: `python -m pytest tests/test_emanuel_v3_parity.py tests/test_sundqvist_condensation.py -q`
Expected: same pass count as the baseline.

- [ ] **Step 2: Write `tests/test_golden_outputs.py`**

Golden cases. Each one flattens tendencies and diagnostics into one dict with keys `"tend:<name>"` and `"diag:<name>"` (`.values` for DataArrays).

| name | what runs | non-trivial assertion |
|---|---|---|
| `emanuel_python_{ncol}_{moisture}` for ncol ∈ {1, 4}, moisture ∈ {moist, dry, unstable} | `EmanuelConvectionPython().array_call(emanuel_python_state(emanuel_state(30, ncol, m)), timedelta(minutes=15))` | over the `moist`/`unstable` cases, some temperature tendency ≠ 0 |
| `emanuel_v1_reference_{ncol}_{moisture}` (same grid) | v1 `pure_python.EmanuelConvectionPython().array_call(...)`. **Record only**: the test is skipped once v1 is gone (Task 3), but the file is kept | as above |
| `sundqvist_{closure}` for closure ∈ {sbk89, equilibrium} | `SundqvistCondensation(closure=closure)` called 3 times in a row on `sundqvist_column_state` built from the multi-regime columns, 1200 s step. Golden of the third call | precipitation diagnostic > 0 in some column |
| `sbl_{mode}` for mode ∈ {bulk, external, none} | `SimpleBoundaryLayer(surface_fluxes=mode)` on `climt.get_default_state` with a 2 K air–surface temperature difference; for `external`, sensible/latent fluxes set to 10 and 50 W m⁻² | some sensible-flux or wind-stress output ≠ 0 |

- [ ] **Step 3: Record the fixtures**

Run: `CLIMT_RECORD_GOLDEN=1 python -m pytest tests/test_golden_outputs.py -q`, then `python -m pytest tests/test_golden_outputs.py -q`
Expected: 17 `.npz` files in `tests/golden/` (6 + 6 + 2 + 3), and the second run passes.

- [ ] **Step 4: Commit**

```bash
git add tests/states.py tests/test_golden_outputs.py tests/golden tests/test_emanuel_v3_parity.py tests/test_sundqvist_condensation.py
git commit -m "test: golden outputs for Emanuel, Sundqvist and SBL before the style refactor"
```

### Task 2: Ruff ratchet replaces flake8

**Files:**
- Modify: `pyproject.toml` (add `[tool.ruff]`), `tox.ini` (the `flake8` env becomes `lint`, running `ruff check climt`), `.github/workflows/python-package.yml:34-37` (lint step)
- Modify: `setup.cfg` and `tox.ini` (delete the `[flake8]` sections)

**Interfaces:**
- Produces: the per-file-ignore list in `pyproject.toml`. Tasks 3–5 delete their own entries from it.

- [ ] **Step 1: Add the config**

```toml
[tool.ruff]
line-length = 150            # what flake8 enforced; not tightened here
extend-exclude = ["climt/_lib", "build", ".worktrees", "docs"]

[tool.ruff.lint]
select = ["E9", "F", "C90", "PLR0913", "PLR0915"]
ignore = ["F403", "F405"]    # star re-exports in climt/__init__.py

[tool.ruff.lint.mccabe]
max-complexity = 15

[tool.ruff.lint.pylint]
max-args = 12
max-statements = 60
```

- [ ] **Step 2: Generate the ratchet**

Run `ruff check climt --output-format json` and write one `[tool.ruff.lint.per-file-ignores]` entry per file, listing only the codes that file breaks today. Put the comment `# ratchet: remove entries, never add` above the table. Fix any `F` findings that are real bugs (undefined name, unused variable hiding a typo) rather than ignoring them, and list each fix in the commit message.

- [ ] **Step 3: Verify**

Run: `ruff check climt && tox -e lint`
Expected: both exit 0.

- [ ] **Step 4: Commit**

```bash
git commit -am "build: ruff lint gate with a complexity ratchet, replacing flake8"
```

### Task 3: One Python Emanuel

**Files:**
- Delete: `climt/_components/emanuel/pure_python.py`, `pure_python_v2.py`, `pure_python_component.py`
- Rename: `pure_python_v3.py` → `python_component.py`; update `emanuel/__init__.py` and the lazy import in `kernel_jax.py`
- Delete: `tests/test_emanuel_optimization.py` (a copy of the v3 parity test), `tests/verify_v3_basic.py`, `tests/verify_nonzero_parity.py`, `tests/compare_emanuel_parity.py`
- Modify: `tests/test_emanuel_v3_parity.py`, renamed to `tests/test_emanuel_python.py`
- Move: `climt/_components/emanuel/convect_history.pdf`, `reference.pdf`, `essentials.txt` → `docs/references/emanuel/`

**Interfaces:**
- Consumes: `tests/golden/emanuel_v1_reference_*.npz` and `emanuel_python_*.npz` (Task 1)
- Produces: `climt._components.emanuel.python_component.EmanuelConvectionPython` and `.EmanuelParams`. The alias `EmanuelConvectionPythonV3` is deleted.

- [ ] **Step 1: Rewrite the parity test against the frozen v1 outputs**

`test_emanuel_python_matches_v1_reference(ncol, moisture_type)` runs `EmanuelConvectionPython` and compares with `emanuel_v1_reference_{ncol}_{moisture}.npz` at `atol=1e-3, rtol=1e-3`, the tolerance of the test it replaces. Keep `test_component_runs_with_the_jit_disabled` unchanged. Mark the `emanuel_v1_reference` golden case in `test_golden_outputs.py` as record-only (skip in compare mode).

- [ ] **Step 2: Grep the whole repo for the old modules**

Run: `git grep -n "pure_python_v2\|pure_python_v3\|emanuel.pure_python\b\|EmanuelConvectionPythonV[23]\|EmanuelConvectionPythonComponent\|pure_python_component"`
Expected: after the edits in this task, matches only in `docs/superpowers/plans/` and `HISTORY.rst`.

- [ ] **Step 3: Delete, rename and move**

Replace the local `njit` fallback in the renamed file (`pure_python_v3.py:20-25`) with `from ..._core.backend import jit_compile`.

- [ ] **Step 4: Verify**

Run: `python -m pytest tests/test_emanuel_python.py tests/test_emanuel_jax_parity.py tests/test_emanuel_detrainment.py tests/test_golden_outputs.py tests/test_components.py -k "emanuel or Emanuel" -q && ruff check climt`
Expected: pass. Also remove any ratchet entries for the deleted files.

- [ ] **Step 5: Commit**

```bash
git commit -am "refactor(emanuel): keep one Python implementation; freeze v1 outputs as the oracle"
```

### Task 4: Sundqvist as a package, physics written once

**Files:**
- Create: `climt/_components/sundqvist/__init__.py` (exports `SundqvistCondensation`, `SundqvistParams`, `require_cloud_tracers_registered`)
- Create: `climt/_components/sundqvist/params.py`, which holds `SundqvistParams` plus the empirical constants below
- Create: `climt/_components/sundqvist/microphysics.py`, which holds the single-layer jit helpers
- Create: `climt/_components/sundqvist/kernels.py`, which holds `_step5_and_6_column`, `_sundqvist_step_kernel`, `_equilibrium_eval_layer`, `_equilibrium_step_kernel` and `_compute_moisture_supply`
- Create: `climt/_components/sundqvist/component.py`, which holds `SundqvistCondensation`
- Delete: `climt/_components/sundqvist_condensation.py`
- Modify: `climt/_components/__init__.py` and `tests/test_sundqvist_condensation.py`

**Interfaces:**
- Produces: in `params.py`, new `SundqvistParams` fields with defaults, appended after `use_phase_split`: `T_bergeron_max=268.0`, `T_cold_switch=250.0`, `T_ice_centre=233.0`, `ice_ramp_width=17.0`, `c0_ramp_width=18.0`, `c0_cold_gain=4.0`, `ice_factor_a=0.15`, `ice_factor_b=1.07`. Each one gets a comment citing its SBK89 equation; look the numbers up in the paper (Zotero), not in this plan. `SundqvistCondensation.__init__` does not expose them.
- Produces: in `microphysics.py`: `cover_sbk89(U, u00) -> float`, `liquid_fraction_and_slope(T, params) -> (float, float)`, `coalescence_factor(precip_above, params) -> float` and `temperature_factors(T, params) -> (F_T_c0, F_T_mr)`. The last two are the bodies of the `use_coalescence` and `use_cold_microphysics` branches at `sundqvist_condensation.py:147-168`, and they return 1.0 when their switch is off. `supersat_guard_layer(...)` is the same as `_supersat_guard_layer`. All are `@jit_compile(cache=True)`.
- Produces: `component.py` calls the kernels through the module (`from . import kernels`, then `kernels._sundqvist_step_kernel(...)`), so the no-numba test can monkeypatch them.
- Consumes: `tests/golden/sundqvist_*.npz` (Task 1).

- [ ] **Step 1: Replace the twin-based test**

The test at `tests/test_sundqvist_condensation.py:271` compares `_sundqvist_step_kernel` with `_sundqvist_step_numpy`. Change it to `test_kernel_matches_its_python_function`, which compares `_sundqvist_step_kernel` with `_sundqvist_step_kernel.py_func` on the multi-regime columns at `rtol=1e-12` (skip if `not HAS_NUMBA`). Also add `test_component_runs_without_numba`: it monkeypatches `kernels._sundqvist_step_kernel` and `kernels._equilibrium_step_kernel` to their `.py_func` and checks the `sundqvist_sbk89` golden at `rtol=1e-12`. Any `_*_py` helper tests call the `.py_func` of the jit version.

- [ ] **Step 2: Grep the whole repo for `sundqvist_condensation` and the `_py` names, then split the file**

Delete `_cover_sbk89_py`, `_liquid_fraction_and_slope_py`, `_supersat_guard_layer_py`, `_sundqvist_step_numpy` and `_huang_q_sat_and_slope_py`. Replace the inline literals in `_step5_and_6_column` and the equilibrium path with the `params` fields above and with calls to `coalescence_factor` and `temperature_factors`. Each kernel helper's docstring cites its SBK89 step and equation.

- [ ] **Step 3: Verify**

Run: `python -m pytest tests/test_sundqvist_condensation.py tests/test_golden_outputs.py -k "sundqvist" -q && ruff check climt`
Expected: pass. `git grep -nE "\b(250|268|233)\.0\b" climt/_components/sundqvist` matches only `params.py`. No file in `sundqvist/` is over 400 lines. Remove the ratchet entry for the old file. Add none for the new files unless `_step5_and_6_column` still breaks C901; if it does, say so in the commit message.

- [ ] **Step 4: Commit**

```bash
git commit -am "refactor(sundqvist): package split, one implementation, named SBK89 constants"
```

### Task 5: Split the boundary-layer kernel into named steps

**Files:**
- Create: `climt/_components/simple_boundary_layer/kernels.py`, which holds `_diffuse_profile` and `_boundary_layer_kernel`, moved from `component.py`, plus the helpers below
- Modify: `climt/_components/simple_boundary_layer/component.py`, which keeps only `SimpleBoundaryLayer`

**Interfaces:**
- Produces, all `@jit_compile(cache=True)` and per column. Split at the kernel's existing loop boundaries (the loops at `component.py:142`, `:152`, `:162` and `:181`, and the `flux_mode` branch at `:198-217`):
  - `_mid_level_heights(air_temperature_col, air_pressure_col, air_pressure_int_col, params) -> z_mid`
  - `_eddy_diffusivity(z_mid, wind_speed_int, boundary_height, params) -> k_int`
  - `_surface_fluxes(flux_mode, ...) -> (sensible, latent)`, the branch on `flux_mode` 0/1/2
  - `_surface_stress(new_u0, new_v0, drag) -> (tau_x, tau_y)`
- `_boundary_layer_kernel` keeps its signature; it now reads as a loop over columns that calls these helpers and `_diffuse_profile`. Narrowing the 25-argument signature is out of scope: the arrays are written in place, and grouping them would cost a NamedTuple-of-arrays layer for no reader benefit.

- [ ] **Step 1: Move and split**

The helper names and boundaries above are the contract. Where a helper's inputs differ from the sketch, follow the code and record the actual signature in the commit message.

- [ ] **Step 2: Verify**

Run: `python -m pytest tests/test_golden_outputs.py -k sbl tests/test_components.py -k "BoundaryLayer" tests/test_simple_boundary_layer.py -q && ruff check climt`
Expected: pass. `_boundary_layer_kernel` is at most 80 lines, and its ratchet entry is removed.

- [ ] **Step 3: Commit**

```bash
git commit -am "refactor(sbl): kernel reads as named per-column steps"
```

### Task 6: Write the house style down; remove stale top-level docs

**Files:**
- Modify: `CONTRIBUTING.rst`, adding a "Writing a component" section
- Delete: `GEMINI.md` (it describes `graphify-out/`, which was removed 2026-08-08)
- Move: `EMANUEL_OPTIMIZATION.md` → `docs/dev/emanuel_optimization.md`. Rewrite the claim that a `JaxBackend` sympl backend exists (it was never merged) and the V2/V3 section, so they describe the single `python_component.py`.

- [ ] **Step 1: Write the section**

It holds these rules, each in one or two sentences, with `grid_scale_condensation.py` as the worked example of the target shape:
1. Layout: a component is either a module, or a package with `component.py` (property dicts, validation in `__init__`, a thin `array_call`), `kernels.py` (numba-compilable), optionally `kernels_jax.py`, and optionally `params.py`.
2. `array_call` unpacks the state, calls a kernel and packs the outputs. Physics does not go there.
3. A second implementation of the same physics stays only if it runs in production on some backend (no-numba fallback, JAX) and has a parity test. A copy kept only for tests, or a superseded version, is deleted and its outputs are frozen in `tests/golden/`. No `_v2`/`_v3` modules: the history lives in git.
4. Physical constants come from `sympl.get_constant`. Empirical numbers are `params` fields with a citation and an equation number. Kernels contain no other numeric literals except 0, 1, 2 and 0.5.
5. A helper's docstring names the equation or step it implements.
6. Experiment scripts go in `scripts/experiments/`, never in `tests/`.
7. The ruff ratchet in `pyproject.toml` only shrinks.

- [ ] **Step 2: Verify**

Run: `git grep -n "GEMINI.md\|EMANUEL_OPTIMIZATION.md"`
Expected: no matches outside `docs/superpowers/plans/`.

- [ ] **Step 3: Commit**

```bash
git commit -am "docs: component house style; drop stale top-level notes"
```

### Task 7: Whole-branch check

- [ ] **Step 1:** Run the full suite as in Task 0, Step 4. Expected: the same pass count, minus the deleted duplicate Emanuel tests, plus the new golden and Sundqvist tests.
- [ ] **Step 2:** Run `tox -e py311-pure -- tests/test_golden_outputs.py tests/test_sundqvist_condensation.py tests/test_emanuel_python.py`. Expected: pass without numba.
- [ ] **Step 3:** Rerun the size measurement from Task 0, Step 3, and report before and after line counts and the number of ratchet entries removed in the PR description.

## Left for later (listed so nobody adds it to this branch)

- SimCloud `simcloud_core` / `simcloud_kernel` / `kernels_jax`. All three run in production, and the JAX port follows `simcloud_core` op for op. Splitting them means splitting all three in step; do it only alongside a SimCloud physics change.
- `sea_ice/component.py` (`_sea_ice_columns`, 138 lines; `array_call`, 110 lines): wait until the ITD work lands.
- `build_column_model` (127 lines) and `initialization.get_grid` (121 lines, pre-2026). The ratchet lists them.
- Tightening `line-length` below 150. Do it as a separate formatting-only commit, if at all.
