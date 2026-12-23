# Post-2026 Style Refactor Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Bring the code written since February 2026 back to the readability of the pre-2026 components, with outputs unchanged.

**Architecture:** In a pre-2026 component, three things live in separate layers: the state interface (property dicts), the units, and a short vectorised physics body. Much post-2026 code puts these together, and the costs pile up in three places. Superseded versions are still kept (Emanuel v1, v2 and v3). Test-only copies of the physics are written by hand (`_sundqvist_step_numpy`). And long numba kernels take wide signatures, with magic numbers and many switches written inline. Not all of it is like this: `surfaces.py` on `feature/ocean-ladder` is well decomposed. Every task changes structure only. It is proved behaviour-preserving by golden outputs recorded before anything moves, and a ruff ratchet stops the problem coming back.

**Tech Stack:** Python 3.10–3.12, numpy, numba (optional; `climt/_core/backend.py:jit_compile`), JAX (optional ports), sympl, pytest, ruff.

**Spec:** No separate spec. The review that motivates this plan is the "Why" section below. The style rules this plan writes down are Task 13.

## Status, 23 Dec 2026: paused, revised against `develop` 200c26f9

**Paused (Joy, 23 Dec 2026):** start only after all other development work has merged. That now includes the Earth CORK tables, the table optimizer, the Earth shortwave and the JAX AMIP. Before Task 0, rebase this branch onto `develop` and repeat the checks below, since they will be out of date by then.

What changed since 16 December, from the 19 December condensible refactor, #238 (the unified builder and land surfaces), #240 (Huang saturation everywhere) and #241 (JAX AMIP). Each task below starts with a "23 Dec" note giving its revision.

| Task | State on `develop` | Revision |
|---|---|---|
| 0 Gate | met: ocean-ladder and sea-ice-itd merged 20 Dec, the unified builder in #238 | gate now waits on the rest of the development work too (above) |
| 1 `earth.toml` | superseded | drop; keep one test that loading "earth" changes no constant |
| 2 profiles | not done | keep; `reference_air_pressure` has three meanings in nine readers; Step 5b is one override |
| 3 goldens | not done | add `StableBoundaryLayer`, `LandIceSurface` and `SimpleBoundaryLayer`'s three flux modes |
| 4 ruff | not done | unchanged |
| 5 one Emanuel | not done; `condensate_heat_capacity` done | drop that step; literal counts now 56 (v3) and 92 (`kernel_jax.py`) |
| 6 Sundqvist | not done; its Huang twin is gone | four `_py` twins left; 43 literals |
| 7 boundary layer | not done; coupled mode removed, `drag.py` added | 0.608 nine times; flux branch has three modes; `StableBoundaryLayer` is open (below) |
| 8 SimCloud | not done | 64 literals (was 78) |
| 9 thermodynamics | mostly done another way (#240) | shrinks to Bolton once and five local numba fallbacks |
| 10 ice column | not done; #238 changed both files | Step 1 compares against `develop` |
| 11, 12 | not done | unchanged |
| 13, 14 | not done | unchanged |

Commits that change stored outputs are now five: Task 2 Step 5, Task 2 Step 5b, Task 7 (the 0.608), Task 11 and Task 12.

**Open for Joy (added 23 Dec):**
1. Emanuel's fall-speed reference density (`pure_python_v3.py:59`) and the condensible check (`condensibles.py:209`) read `reference_air_pressure`. Once Task 2 splits it, do they take the surface pressure or the reference pressure of potential temperature?
2. Should Task 7 also split `StableBoundaryLayer`'s kernel? Both AMIPs now use it.
3. Task 9: keep `condensibles.py` and `saturation.py` as two modules, or merge them?

## Why (the review this plan argues from)

Sampled on 2026-12-16: `grid_scale_condensation.py` and `emanuel/component.py` (pre-2026); `sundqvist_condensation.py`, `emanuel/pure_python*.py`, `simple_boundary_layer/component.py`, `simcloud/component.py` and `surfaces.py` (ocean-ladder) (post-2026).

- **Superseded versions are still live.** Emanuel has `pure_python.py` (v1, 895 lines), `pure_python_v2.py` (1066 lines) and `pure_python_v3.py` (1083 lines), plus `kernel_jax.py` and the Fortran/C extension. v3 is the one `climt` exports. v1 survives only as the oracle in `tests/test_emanuel_v3_parity.py`. `tests/test_emanuel_optimization.py::test_emanuel_v2_parity` is a copy of that same test. v2 survives only through `EmanuelConvectionPythonComponent`, which nothing imports. Three scripts named like tests (`tests/verify_v3_basic.py`, `tests/verify_nonzero_parity.py`, `tests/compare_emanuel_parity.py`) import v1/v2.
- **Test-only copies of the physics.** `sundqvist_condensation.py:502-766` repeats the jit kernels as `_cover_sbk89_py`, `_liquid_fraction_and_slope_py`, `_supersat_guard_layer_py` and `_sundqvist_step_numpy`. Only `tests/test_sundqvist_condensation.py` uses them. The magic numbers 250, 268 and 233 appear 10 times in the file because of this.
- **Long kernels.** Examples: `_step5_and_6_column` (Sundqvist; nested `use_*` switches and the literals 250, 268, 233, 17, 18, 0.15, 1.07); `_boundary_layer_kernel` (168 lines, 25 arguments); `sundqvist_condensation.py` (1040 lines in one file).
- **No enforced gate.** flake8 runs with `max-line-length = 150` and no complexity rule.
- **Formulas written more than once.** The Bolton saturation vapour pressure is coded separately in `_core/util.py:bolton_q_sat`, inline in the `grid_scale_condensation` numba kernel (whose import of `bolton_q_sat` is commented out at line 6), in `second_best/component.py:_saturation_specific_humidity`, and as the water branch of `_core/condensibles._sat_vap_pressure` (the same formula in °C and hPa, since T − 29.65 = TC + 243.5). The Huang fit is coded three times in numpy/numba: `simcloud/component.py:huang_q_sat` and `:_huang_es`, and `simcloud/condensation.py:_huang_q_sat_and_slope`. Sundqvist reaches across components to import the last one. Seven files carry their own `HAS_NUMBA`/`njit` fallback instead of `_core/backend.jit_compile`. Earth's constants are set in four places: sympl's defaults, `climt/__init__.py:72-74`, `condensibles._H2O_DEFAULTS`, and again by hand in `tests/conftest.py:47-57`. `sea_ice` and `land_ice` are 76–100% the same function by function; they differ only in the bottom boundary condition, basal growth and clipping. `feature/ocean-ladder` added the same implicit surface-flux code to both files separately, which shows what the copy costs.
- **Constants written by hand.** Numeric literals inside functions (ignoring 0, 1, 2, 0.5 and a few round numbers): `emanuel/kernel_jax.py` 84, `simcloud/component.py` 78, `emanuel/pure_python_v3.py` 40, `sundqvist_condensation.py` 29, `simple_boundary_layer/component.py` 7 (all 0.608). The pre-2026 `grid_scale_condensation.py` has 4, all coefficients of the Bolton fit. Emanuel's `lf=333550.0, t_min=233.15, t_max=268.15` appear as keyword defaults in five signatures across the numba and JAX files, and again in `__init__`. The component passes them explicitly, so the defaults are dead code, but they silently cover any caller that forgets to pass them.

**Not a problem, so this plan keeps them:** the numba/JAX twins (`kernel_jax.py`, `simcloud/kernels_jax.py`). They exist for differentiability and are parity-tested. The NumPy `simcloud_core` beside `simcloud_kernel` is also kept: it is the runtime path when numba is absent (Pyodide). The rule Task 13 writes down: *a second implementation of the same physics stays only if it runs in production on some backend, and then it carries a parity test. A copy kept only for tests, or a superseded version, is deleted and its outputs are frozen as golden fixtures.*

## Global Constraints

- **Gate:** start only when `feature/ocean-ladder` (which carries the Codron ocean), `feature/unified-spectral` (the SOCRATES builder) and `feature/sea-ice-itd` (the sea-ice thickness distribution) are all merged into `develop`. Task 0 checks this.
- Do not touch `build_column_model`.
- Outputs must not change. Golden comparisons use `rtol=1e-12, atol=1e-14`. The one exception is the re-record commit described below.
- **Constants fall into four groups, each with its own treatment.**
  1. Physical constants → `sympl.get_constant`.
  2. Coefficients of a cited closed-form fit → stay inline, in the one function that implements the fit.
  3. Empirical or tunable parameters → fields of the component's `params` NamedTuple, with a citation.
  4. Numerical tolerances and iteration limits → named module constants, each with a one-line comment.
- **273.15 in a fit is a °C conversion, not a freezing point.** Every 273.15 in the target files sits inside, or feeds, a saturation-vapour-pressure fit written in °C, so it is group 2 and stays a literal. It is not replaced by `freezing_temperature_of_liquid_phase`, even after Task 1 sets that constant to 273.15: a planet file may change the freezing point, but it may not change the definition of °C. Where a 273.15 sits outside its fit function (for example `simcloud/component.py:295`), move the conversion into the fit function instead of naming the number.
- **Re-recording fixtures.** Only a change to a physical constant, or one of the two ice fixes this plan names, may re-record fixtures. There are six: Task 1 (climt's freezing temperature 273.0 → 273.15 K), Task 2 Step 5 (Earth's irradiance, surface pressure and θ reference moving to their sourced values), Task 2 Step 5b (one set of water properties at 0 °C), Task 7 (0.608 → Rv/Rd − 1 = 461.5/287 − 1 = 0.60801), Task 11 (ice melt conserves energy) and Task 12 (backward-Euler ice column on a stretched grid). Each goes in its own commit, re-records only the fixtures of the components it names, and states the largest relative change in the message. Every other commit must pass the existing fixtures unchanged. Task 2 Steps 1–4 change no Earth value. They may update the expected values of tests that run a non-Earth profile, as Step 4 describes, but they may not re-record fixtures.
- Every refactored module keeps working with numba absent (the `py310-pure` tox environment).
- No mass reformatting (`ruff format` is not run). Only lines a task changes are restyled, so the blame history stays readable.
- Environment: run the full suite in conda env `climt-dev` with `PYTHONPATH=$PWD` (inside a worktree), and always pass `--deselect tests/test_hd209458b_reproduction.py`.
- Public names stay importable from `climt` (`EmanuelConvection`, `EmanuelConvectionPython`, `SundqvistCondensation`, `SimpleBoundaryLayer`). Private module paths may move.

## Review Focus

1. **Golden fixtures that test nothing.** A golden recorded from a state where convection or condensation never fires would pass for any refactor. Every golden case asserts that some output is nonzero (Task 3).
2. **Memory across calls.** `SundqvistCondensation` with `closure="sbk89"` keeps the previous step's state (`reset_memory`, the moisture-supply terms). A single-call golden would miss a bug in moving that memory. Golden cases call the component three times in a row (Task 3).
3. **Runs without numba.** After the Sundqvist twin is deleted, the no-numba path is the `.py_func` of the jit kernels. A test runs the component with numba disabled (Task 6).
4. **A fixture re-recorded to hide a change.** An implementer who hits a golden failure may be tempted to re-record. Only the six re-record commits listed under Global Constraints may, each in its own commit and only for the components it names. For Task 1, the reviewer checks that the failing caches belong only to components that read the freezing temperature. For Task 7, that the stated relative change is about the expected size: (0.60801 − 0.608) · q / (1 + 0.608 q) is under 1e-5 for q ≤ 0.03. For Tasks 11 and 12, that only ice caches moved, and that the new energy-budget tests pass (Tasks 1, 7, 11, 12, 14).
5. **Private imports elsewhere in the repo.** Examples, notebooks and `scripts/experiments/` may import `climt._components.sundqvist_condensation` or `emanuel.pure_python_v3`. Each move task greps the whole repo, not only `climt/` and `tests/` (Tasks 5 and 6).

---

### Task 0: Gate and baseline

> **23 Dec:** the three branches are merged (ocean-ladder and sea-ice-itd on 20 Dec; the builder in #238). `feature/unified-spectral` is one commit ahead of `develop`; check whether that commit is needed. The plan is paused until the rest of the development work merges (see Status).

**Files:** none changed.

- [ ] **Step 1: Check the gate**

Run: `for b in feature/ocean-ladder feature/unified-spectral feature/sea-ice-itd; do git merge-base --is-ancestor $b develop || echo "NOT MERGED: $b"; done`
Expected: no output. If any `NOT MERGED` line appears, stop and tell the user which branch has not landed.

- [ ] **Step 2: Rebase this branch onto develop**

Run: `git rebase develop` (on `chore/style-refactor`)
Expected: clean rebase. The only commit is this plan.

- [ ] **Step 3: Recheck the target list**

Run `wc -l` on `climt/_components/sundqvist_condensation.py`, `climt/_components/emanuel/pure_python*.py` and `climt/_components/simple_boundary_layer/component.py`. Also run `git log --oneline develop -- <same files> | head`. If a merged branch reshaped one of these files, write down what changed in this plan, under the task that owns the file, before starting that task.

- [ ] **Step 4: Run the full suite as the baseline**

Run: `conda run -n climt-dev env PYTHONPATH=$PWD python -m pytest tests -x -q --deselect tests/test_hd209458b_reproduction.py`
Expected: all pass. Record the pass/skip counts in the commit message of Task 1, the first commit.

### Task 1: `earth.toml` is the one source of Earth constants, loaded at import

> **23 Dec: drop this task.** The 19 December condensible refactor did it another way: the freezing point is 273.15 K, and `earth.toml` deliberately restates no water constants, which live in sympl and in `CLIMT_CONSTANTS` (`climt/_core/constants.py`). There is no `_H2O_DEFAULTS` and no `load_base_profile`. Keep only one test: loading the "earth" profile changes no constant.

Today climt has three overlapping sets of constants: sympl's defaults, the three `sympl.set_constant` overrides in `climt/__init__.py:72-74`, and the `_H2O_DEFAULTS` dict in `climt/_core/condensibles.py:20-31`, which repeats `earth.toml`. `earth.toml` itself is applied only when a user calls `load_atmospheric_properties`. This is how the freezing point came to be 273.0 K (sympl's value, read by `land_ice`, `sea_ice` and `second_best`) while `earth.toml` says 273.15 K. After this task, `earth.toml` is loaded at import and holds every non-universal constant climt reads. sympl's defaults are left for the universal constants only: Stefan–Boltzmann, Planck, Boltzmann, Avogadro, the universal gas constant, the speed of light, Loschmidt, and `seconds_per_day` as a unit. This task runs before Task 3 records the golden outputs, so the goldens carry the corrected freezing point.

**Files:**
- Modify: `climt/_core/atmospheric_properties.py`: add `load_base_profile`
- Modify: `climt/__init__.py:72-74`: the three `sympl.set_constant` lines become one `load_base_profile("earth")` call
- Modify: `climt/_core/condensibles.py`: delete `_H2O_DEFAULTS` and the loop that registers it (lines 20-31)
- Modify: `tests/conftest.py:47-57`: the autouse fixture re-sets the three overrides and `_H2O_DEFAULTS` by hand after `sympl.reset_constants()`. Replace both with `_ap._snapshot_stack.clear()` followed by `load_base_profile("earth")`, so that the tests reset to the same single source.
- Modify: `climt/_data/atmospheric_properties/earth.toml`: add the sections below
- Create: `tests/test_constants.py`
- Modify: `tests/cached_component_output/`, only for the components whose output moves with the freezing point

**Interfaces:**
- Produces: `climt._core.atmospheric_properties.load_base_profile(name_or_path: str = "earth") -> None`. It applies the profile's constants and sets the active profile and condensible, like `load_atmospheric_properties`, but pushes no snapshot. So `reset_atmospheric_properties()` after `load_atmospheric_properties("mars")` returns to Earth, and `reset_atmospheric_properties()` with nothing loaded still raises `RuntimeError`.
- Produces: new sections in `earth.toml`, using sympl's canonical names (look each one up with `climt.list_available_constants()`, so that the alias names components read, such as `freezing_temperature_of_liquid_phase` and `latent_heat_of_fusion`, resolve to them). Every value is what `climt.get_constant` returns today, except the one marked:
  - `[water]`, water's own properties, which stay water's on every planet: freezing temperature **273.15 K (today 273.0)**; latent heat of fusion 333550 J/kg; latent heat of vaporisation 2.5e6 J/kg; gas constant of water vapour 461.5 J/kg/K; heat capacity of water vapour 1846 J/kg/K; heat capacity of liquid water 4185.5 J/kg/K; density of liquid water 1000 kg/m³; ice 916.7 kg/m³ and 2108 J/kg/K; snow 100 kg/m³ and 2108 J/kg/K
  - `[planetary]` (added to): `stellar_irradiance` 1367 W/m², `reference_air_pressure` 101320 Pa. Task 2 splits the pressure into `mean_surface_air_pressure` and `potential_temperature_reference_pressure`, and moves these values to their sourced ones.
  - `[ocean]`: `heat_capacity_of_sea_water` 3985 J/kg/K
  - `[model]`: `top_of_model_pressure` 20 Pa and `von_karman_constant` 0.4, with the comment "not planet-specific; other profiles inherit these, because a profile sets only the keys it lists"
- The `[condensible_properties]` section stays as it is: it describes the active condensible, which on other planets is not water.

- [ ] **Step 1: Write the failing tests** in `tests/test_constants.py`

  - `test_earth_toml_is_applied_at_import`: for every `(name, (value, units))` that `_parse_toml` returns for `earth.toml`, `float(climt.get_constant(name, units)) == value`.
  - `test_freezing_temperature_is_273_15`: `get_constant("freezing_temperature_of_liquid_phase", "degK") == 273.15`.
  - `test_reset_after_mars_returns_to_earth`: load `"mars"`, reset, then re-run the first test's assertion.
  - `test_condensible_and_water_names_agree_on_earth`: for the pairs (`gas_constant_of_condensible_vapor`, `gas_constant_of_vapor_phase`), (`density_of_condensible_liquid`, `density_of_liquid_phase`) and (`freezing_point_of_condensible`, `freezing_temperature_of_liquid_phase`), the two values are equal.

Run: `python -m pytest tests/test_constants.py -q`. Expected: FAIL. The first and fourth fail on the freezing point, and the new `earth.toml` keys do not exist yet.

- [ ] **Step 2: Implement**

Add `load_base_profile`, extend `earth.toml`, replace the overrides in `climt/__init__.py`, and delete `_H2O_DEFAULTS`.

Run: `python -m pytest tests/test_constants.py tests/test_atmospheric_properties.py tests/test_condensibles.py tests/test_constant_error_wrapper.py -q`. Expected: pass. If an existing test asserted that nothing is active before a load (for example that `_active_profile["name"]` is `None` at import), update it to expect `"earth"` and say so in the commit message.

- [ ] **Step 3: Re-record only what moved**

Run: `python -m pytest tests/test_components.py -q`. Expected: failures only in components that read the freezing temperature: `TestLandIce`, `TestSeaIce`, `TestSecondBEST`, and `TestIceSheet*` if it reads it. Any other failure means some other constant's value changed; stop and find it, because every other value was meant to be unchanged. Print the largest absolute change per output, delete just those cache files and rerun to regenerate them (`ComponentBase.get_cached_output` writes a missing cache).

- [ ] **Step 4: Run the full suite and commit**

Run the full suite as in Task 0, Step 4. This includes the sea-ice thickness-distribution tests, which read the freezing point, so their expected values may move by the 0.15 K change; update them in this commit, listing each one.

```bash
git add climt tests/test_constants.py tests/cached_component_output
git commit -m "fix(constants): load earth.toml at import as the one source; freezing point 273.15 K (max change <stated>)"
```

**Decided before execution, not in this task** (they are listed in "Open questions" below): the values where the water names and the condensible names disagree on Earth.

### Task 2: Every planet profile is authoritative, sourced and documented

> **23 Dec:** not done: no `REQUIRED_KEYS`, no `source=` entries, `stellar_irradiance` in no profile (`get_constant` gives 1367). `reference_air_pressure` (101320) now has three meanings in nine readers: surface pressure (`initialization.get_grid`, the AMIP dycore settings); the reference pressure of potential temperature (`held_suarez`, `dry_convection`, the Louis drag in `simple_boundary_layer/drag.py` and `stable_boundary_layer/{drag,component}.py`); and a reference air density (Emanuel's fall speed, `pure_python_v3.py:59`; the condensible check, `condensibles.py:209`). Step 5b: water and condensible names now agree on sympl's values (Lv 2.5e6, cpv 1846, condensate cp 4185.5), so the decided 0 °C values become one override in `CLIMT_CONSTANTS`.

A profile sets only the keys it lists, and anything it leaves out keeps the value of whatever was loaded before. So no profile sets `stellar_irradiance` (read by `berger_solar_insolation.py:539`, `rrtmg/sw/component.py:402` and `socrates/shortwave.py:134`) or `reference_air_pressure`, and every planet runs with Earth's values. Also, `trappist1e.toml`, `trappist1e_hab2.toml` and `hot_jupiter.toml` have no `[condensible]` section. That is valid (a planet need not have a condensible), but today the loader treats a missing section as `h2o` and keeps whatever condensible properties were set before. Loading one of these files after `mars` without a reset gives Mars's CO₂ properties under the name `h2o`.

`reference_air_pressure` also means two things. `get_grid` (`initialization.py:494`) uses it as the default surface pressure. `held_suarez.py:67`, used at `:122` inside the equilibrium-temperature formula, and `dry_convection/component.py:62` use it as the p₀ of potential temperature. Held & Suarez (1994) fix that p₀ at 1000 hPa.

After this task:
- every profile is complete for every planet-dependent quantity, and the loader refuses one that is not;
- `reference_air_pressure` is split by meaning;
- every built-in value carries its source as data;
- the docstrings and the docs say where each value comes from.

Substance properties (gas molar masses, water's own properties in `[water]`) and `[model]` settings are not planet-dependent: they come from the Earth base, and a profile overrides them only by listing them.

**Files:**
- Modify: `climt/_core/atmospheric_properties.py`: `REQUIRED_KEYS`, validation in both `load_atmospheric_properties` and `load_base_profile`, and a module docstring listing each built-in profile with its references
- Modify: `climt/_core/exceptions.py`: add `IncompleteProfileError(ValueError)`
- Modify: `climt/_core/condensibles.py`: support a profile with no condensible
- Modify: all six files in `climt/_data/atmospheric_properties/`
- Modify: `climt/_core/initialization.py` (`get_grid`), `climt/_components/held_suarez.py`, `climt/_components/dry_convection/component.py`, plus `berger_solar_insolation.py`, `rrtmg/sw/component.py` and `socrates/shortwave.py` (docstrings only)
- Modify: every other use of `reference_air_pressure` found by `git grep -n reference_air_pressure -- climt examples scripts docs tests ':!docs/superpowers'`. Today that includes `examples/baroclinic_wave.py:19` and `examples/simcloud_test/{amip_runs,diagnose_crash,rest_test}.py`, which set it as the atmosphere's mass, so they become `mean_surface_air_pressure`.
- Modify: `docs/radiative-transfer/08-multiplanet.qmd`, `docs/user-guide/utilities.qmd`, `references.bib`, `HISTORY.rst`
- Modify: `tests/test_atmospheric_properties.py`, `tests/test_constants.py`, `tests/cached_component_output/` (Step 5 only)

**Interfaces:**
- Produces: profile entries take an optional third field, `{ value = ..., units = ..., source = "..." }`. `_parse_toml_from_dict` keeps ignoring it when setting constants. `profile_sources(name_or_path) -> dict[str, str]` returns key → source for the docs.
- Produces: `REQUIRED_KEYS: dict[str, str]` (name → units) containing `gravitational_acceleration`, `planetary_radius`, `planetary_rotation_rate`, `stellar_irradiance`, `mean_surface_air_pressure`, `molar_mass_of_dry_air`, `gas_constant_of_dry_air` and `heat_capacity_of_dry_air_at_constant_pressure`.
- Produces: the `[condensible]` section is optional: a profile without one has no condensible. A profile that has it must give `species` and all six `[condensible_properties]` keys (`gas_constant_of_condensible_vapor`, `heat_capacity_of_condensible_vapor`, `heat_capacity_of_condensible_liquid`, `latent_heat_of_condensible_vaporization`, `density_of_condensible_liquid` and `freezing_point_of_condensible`). `[condensible_properties]` without `[condensible]`, or the reverse, is an error.
- Produces: loading an incomplete profile raises `IncompleteProfileError`, whose message names the file and every missing key. Nothing is applied and no snapshot is pushed.
- Produces: loading a profile without a condensible sets the active condensible to `None`, in place of today's default of `"h2o"`. While it is `None`, `get_condensible_params()` raises `ConstantNotFoundError` naming the active profile. `reset_atmospheric_properties()` restores the previous species, as it does now.
- Produces: `mean_surface_air_pressure` (required in every profile; the default `p_surf_in_Pa` of `get_grid`) and `potential_temperature_reference_pressure` (in `earth.toml [model]`, 100000 Pa, inherited by every profile; p₀ for `held_suarez` and `dry_convection`). climt stops reading `reference_air_pressure`. `HISTORY.rst` records the rename as a breaking change, because a user's `set_constant("reference_air_pressure", ...)` no longer has any effect.

- [ ] **Step 1: Write the failing tests**

In `tests/test_atmospheric_properties.py`:
  - `test_every_builtin_profile_is_complete`, parametrised over the six built-in names: loading succeeds and, for every key in `REQUIRED_KEYS`, `get_constant(key, units)` equals the file's value.
  - `test_every_builtin_value_has_a_source`, parametrised over the six built-in files: every `{value, units}` entry also has a non-empty `source`.
  - `test_incomplete_profile_raises`: a `tmp_path` copy of `mars.toml` without `stellar_irradiance` raises `IncompleteProfileError` naming `stellar_irradiance`. Afterwards the active profile and constants are unchanged.
  - `test_no_leak_between_profiles`: load `"mars"`, then `"trappist1e"`, with no reset in between. Every required key equals trappist1e's value, `get_active_condensible()` is `None`, and `get_condensible_params()` raises `ConstantNotFoundError`.
  - `test_no_condensible_profile`: after loading `"hot_jupiter"`, `get_condensible_params()` raises `ConstantNotFoundError`, and a reset restores `get_active_condensible() == "h2o"`.
  - `test_half_condensible_section_raises`: a `tmp_path` profile with `[condensible]` but no `[condensible_properties]` raises `IncompleteProfileError`.

In `tests/test_constants.py`:
  - `test_potential_temperature_reference_is_1000_hpa`: `get_constant("potential_temperature_reference_pressure", "Pa") == 100000.0`.
  - `test_held_suarez_reads_theta_reference`: monkeypatch `potential_temperature_reference_pressure` to 90000 Pa; `HeldSuarez()._p0 == 90000`.
  - `test_get_grid_reads_mean_surface_pressure`: after `load_atmospheric_properties("mars")`, `get_grid(nz=10)` has a surface interface pressure of 636 Pa.

Run: `python -m pytest tests/test_atmospheric_properties.py tests/test_constants.py -q`. Expected: the new tests FAIL.

- [ ] **Step 2: Complete the profiles, with a source on every value**

Every entry in all six files gains `source = "..."`. For keys already present, the source is the one the file's comments name today (for example THAI/Turbet for `trappist1e_hab2`). Where the file names none, find one and record it; a value you cannot source stays as it is, with `source = "unsourced; inherited from <file/commit>"`. In this step, Earth keeps today's numbers (`stellar_irradiance` 1367, `mean_surface_air_pressure` 101320, `potential_temperature_reference_pressure` 101320), so that Step 4 can show Earth unchanged. The new non-Earth values come from the sourced table in "Open questions", which Joy accepted on 2026-12-16:

| profile | `stellar_irradiance` (W/m²) | `mean_surface_air_pressure` (Pa) | `source` text |
|---|---|---|---|
| mars | 586.2 | 636 | "NSSDC Mars fact sheet (irradiance 586.2 W/m²; surface pressure 6.36 mb at mean radius)" |
| titan | 14.82 | 146700 | "NSSDC Saturn fact sheet (irradiance at Saturn's semi-major axis); Fulchignoni et al. 2005, Nature 438, 785 (Huygens HASI, 1467 hPa)" |
| trappist1e, trappist1e_hab2 | 900 | 100000 | "Fauchez et al. 2020, GMD 13, 707, Tables 1 and 2 (THAI)" |
| hot_jupiter | 1.0e6 | 100000 | "HD 209458 b-like: σT★⁴(R★/a)² with T★ = 6065 K, a/R★ = 8.76 (Torres et al. 2008, ApJ 677, 1324); 1 bar is a reference level, not a surface" |

`trappist1e.toml`, `trappist1e_hab2.toml` and `hot_jupiter.toml` stay without a condensible. Rename `reference_air_pressure` everywhere, as listed under Files.

- [ ] **Step 3: Implement validation, `profile_sources` and the no-condensible case**

Before changing the condensible default, run `git grep -n "get_active_condensible\|get_condensible_params" climt` and check that no caller relies on `"h2o"` when no condensible is set. A caller that does must be given the condensible explicitly, or raise an error.

Run: `python -m pytest tests/test_atmospheric_properties.py tests/test_condensibles.py tests/test_constants.py -q`. Expected: pass.

- [ ] **Step 4: Check that Earth is unchanged, find who moved, and commit**

Run: `python -m pytest tests/test_golden_outputs.py tests/test_components.py -q`. Expected: pass unchanged, because Earth still has today's numbers. Then run the full suite as in Task 0, Step 4. Any newly failing test runs a non-Earth profile and was relying on an inherited Earth value. List each one in the commit message with the key it inherited, and update its expected values only after confirming that the new value is the profile's own.

```bash
git add climt examples tests HISTORY.rst && git commit -m "fix(profiles): authoritative, sourced planet profiles; split reference_air_pressure by meaning"
```

- [ ] **Step 5: Move Earth to the sourced values (re-record commit)**

In `earth.toml`, change `stellar_irradiance` from 1367 to 1361.0 (source: "NSSDC Earth fact sheet; Kopp & Lean 2011, GRL 38, L01706: 1360.8 ± 0.5"), `mean_surface_air_pressure` from 101320 to 101325 (source: "US Standard Atmosphere 1976"), and `potential_temperature_reference_pressure` from 101320 to 100000 (source: "conventional p₀ = 1000 hPa; Held & Suarez 1994, BAMS 75, 1825").

Run `python -m pytest tests/test_components.py -q`. Expected failures:
- irradiance: `TestBergerSolarInsolation*`, `TestInstellation`, `TestRRTMGShortwave*` and anything SOCRATES-shortwave, with relative change ≈ 6/1367 ≈ 4.4e-3;
- p₀: `TestHeldSuarez` and `TestDryConvection*`;
- surface pressure: any cache whose input state takes `get_grid`'s default surface pressure, with relative change about 5e-5 in pressure-dependent outputs.

Print the largest relative change per cache file. Any failure outside these groups, or any change far beyond these sizes, means something else moved: stop and report. Otherwise delete exactly those cache files, regenerate them, and commit with the table of changes:

```bash
git add climt/_data/atmospheric_properties/earth.toml tests/cached_component_output
git commit -m "fix(earth): sourced irradiance 1361 W/m2, surface 101325 Pa, theta p0 1000 hPa (re-record; see table)"
```

- [ ] **Step 5b: One set of water properties, at 0 °C (re-record commit)**

On Earth the condensible is water, so `[condensible_properties]` and `[water]` must give the same numbers. Today they differ, and the two Emanuel paths differ with them: the Fortran path reads sympl's 2.5e6 J/kg and 1846 J/kg/K, while the Python path reads the condensible's 2.501e6 and 1870. Decided 2026-12-16 (Joy: "choose the scientifically accurate version"). Values are taken at 0 °C, the reference temperature of the Kirchhoff relation the Emanuel scheme uses, Lv(T) = Lv0 − (cl − cpv)(T − 273.15):

| quantity | both sections become | source to cite | was (water / condensible) |
|---|---|---|---|
| latent heat of vaporisation | 2.501e6 J/kg | saturated-water table at 0.01 °C (Çengel & Boles, *Thermodynamics*, Table A-4) | 2.5e6 / 2.501e6 |
| heat capacity of water vapour | the ideal-gas cp of H₂O at 273.15 K from the NIST-JANAF tables (≈1860 J/kg/K; read the table, do not use this estimate) | NIST-JANAF Thermochemical Tables, H₂O (g) | 1846 / 1870 |
| heat capacity of liquid water | 4217 J/kg/K | same saturated-water table, 0.01 °C | 4185.5 / 2500 |

**Emanuel's CL = 2500 is not a property of water.** Emanuel's CONVECT 4.3c reference (`docs/references/emanuel/reference.pdf` after Task 5) calls it artificially small on purpose and says not to change it. It therefore becomes a scheme parameter:
- add `condensate_heat_capacity: float | None = None` to `EmanuelConvection.__init__` and `EmanuelConvectionPython.__init__`;
- with `None`, the default is 2500 J/kg/K when the active condensible is `h2o` (citing the CONVECT 4.3c reference), and the profile's `heat_capacity_of_condensible_liquid` for any other condensible (CO₂ on Mars, CH₄ on Titan), which is what runs today;
- the Fortran path stops reading `specific_enthalpy_of_vapor_phase` and takes this value instead.

So Emanuel's CL does not move on any planet. Its Lv0 and cpv do: on the Fortran path to the new values from sympl's, and on the Python path to the new values from 2.501e6 / 1870.

Tests (in `tests/test_constants.py`):
- `test_condensible_and_water_names_agree_on_earth` now covers all six pairs, adding latent heat of vaporisation, vapour heat capacity and liquid heat capacity.
- `test_emanuel_condensate_heat_capacity_defaults`: on Earth both `EmanuelConvection()` and `EmanuelConvectionPython()` use 2500; after `load_atmospheric_properties("mars")` they use 709; with `condensate_heat_capacity=4217` they use 4217.

Write the tests, check that they fail, implement, then run `python -m pytest tests/test_components.py tests/test_emanuel*.py -q`. Expected failures, with relative change roughly the size of the input change:
- Lv (4e-4): `TestGridScaleCondensation`, `TestSimplePhysics*`, `TestSecondBEST`, `TestSimpleBoundaryLayer`, and any SimCloud or Sundqvist cache;
- cpv (≈1 %): `TestDryConvection*` (it reads `Cvap`);
- Lv0 and cpv: `TestEmanuel`, plus the Emanuel parity tests, which must still pass at their own tolerances.

Print the largest relative change per cache, stop on anything outside these groups, then re-record and commit:

```bash
git add climt tests && git commit -m "fix(water): one set of water properties at 0 C (Lv0 2.501e6, cpv <JANAF>, cl 4217); Emanuel CL=2500 as a scheme parameter (re-record; see table)"
```

- [ ] **Step 6: Sources in docstrings and in the docs**

- `atmospheric_properties.py` module docstring: one paragraph per built-in profile naming its references. `load_atmospheric_properties` and `load_base_profile` docstrings: the required keys, the optional condensible, `source`, and `IncompleteProfileError`.
- Every function or class that reads one of these constants names it in its docstring, with its meaning and where the default comes from. For example, `HeldSuarez`: "p₀ is `potential_temperature_reference_pressure` (1000 hPa, as in Held & Suarez 1994)". `get_grid`: "`p_surf_in_Pa` defaults to the active profile's `mean_surface_air_pressure`". `BergerSolarInsolation`, `RRTMGShortwave` and `SocratesShortwave`: "uses the active profile's `stellar_irradiance`; see the profile for its source".
- `docs/radiative-transfer/08-multiplanet.qmd`: rewrite "Profile TOML format". It covers the required keys, the optional condensible, `source`, and the inheritance of `[water]`, `[gas_species]` and `[model]` from Earth. It adds a "Built-in profiles and their sources" table, generated by a code cell that calls `profile_sources` for each built-in profile, so the table cannot drift from the files. The papers are cited in the prose with `[@key]`, after adding Fauchez2020, Fulchignoni2005, Torres2008, KoppLean2011 and HeldSuarez1994 to `references.bib` where missing.
- `docs/user-guide/utilities.qmd`, "Constants" section: `earth.toml` is loaded at import as the one source of non-universal constants. sympl supplies only universal constants. Switching planets replaces every planet-dependent value. Link to chapter 8.
- Rebuild the API pages: run `quartodoc build` in `docs/`, and check that `docs/api/load_atmospheric_properties.qmd` shows the new docstring.

Run: `python -m pytest tests -q -k "atmospheric or constants or condensible"` and `cd docs && quarto render radiative-transfer/08-multiplanet.qmd user-guide/utilities.qmd`. Expected: pass, and the rendered table lists all six profiles with a source on every row.

```bash
git add climt docs references.bib && git commit -m "docs(profiles): sources in docstrings and in the multiplanet chapter"
```

### Task 3: Golden outputs for every refactor target

> **23 Dec:** not done (no `tests/states.py`). Add cases for `StableBoundaryLayer` and `LandIceSurface`, and one per `SimpleBoundaryLayer` flux mode (`None`, `'bulk'`, `'external'`).

**Files:**
- Create: `tests/states.py`, which holds the shared state builders, moved here
- Create: `tests/test_golden_outputs.py`
- Create: `tests/golden/*.npz` (written by record mode)
- Modify: `tests/test_emanuel_v3_parity.py`, `tests/test_sundqvist_condensation.py` and `tests/test_simcloud_components.py`, which now import the builders from `tests/states.py`

**Interfaces:**
- Produces: `tests.states.emanuel_state(nlev: int, ncol: int, moisture_type: str) -> dict`. This is `create_test_state` from `test_emanuel_v3_parity.py`, moved without change.
- Produces: `tests.states.emanuel_python_state(state: dict) -> dict[str, np.ndarray]`. It builds the hPa, `(nlev, ncol)` dict that `test_emanuel_v3_parity.py:46-55` builds inline.
- Produces: `tests.states.sundqvist_default_params(**overrides)`, `tests.states.sundqvist_multi_regime_columns(params)` and `tests.states.sundqvist_column_state(...)`. These are `_default_params`, `_make_multi_regime_columns` and `_make_column_state`, moved without change.
- Produces: `tests.states.simcloud_moist_state(components, nx=8, ny=6, nz=20, seed=0)`. This is `moist_state` from `test_simcloud_components.py`, moved without change.
- Produces: `tests.test_golden_outputs.check_golden(name: str, outputs: dict[str, np.ndarray], rtol=1e-12, atol=1e-14) -> None`. When `CLIMT_RECORD_GOLDEN=1` it writes `tests/golden/{name}.npz`. Otherwise it loads the file, asserts the same key set, and runs `assert_allclose` on each key.

- [ ] **Step 1: Move the builders into `tests/states.py` and repoint the two test files**

Run: `python -m pytest tests/test_emanuel_v3_parity.py tests/test_sundqvist_condensation.py tests/test_simcloud_components.py -q`
Expected: same pass count as the baseline.

- [ ] **Step 2: Write `tests/test_golden_outputs.py`**

Golden cases. Each one flattens tendencies and diagnostics into one dict with keys `"tend:<name>"` and `"diag:<name>"` (`.values` for DataArrays).

| name | what runs | non-trivial assertion |
|---|---|---|
| `emanuel_python_{ncol}_{moisture}` for ncol ∈ {1, 4}, moisture ∈ {moist, dry, unstable} | `EmanuelConvectionPython().array_call(emanuel_python_state(emanuel_state(30, ncol, m)), timedelta(minutes=15))` | over the `moist`/`unstable` cases, some temperature tendency ≠ 0 |
| `emanuel_v1_reference_{ncol}_{moisture}` (same grid) | v1 `pure_python.EmanuelConvectionPython().array_call(...)`. **Record only**: the test is skipped once v1 is gone (Task 5), but the file is kept | as above |
| `sundqvist_{closure}` for closure ∈ {sbk89, equilibrium} | `SundqvistCondensation(closure=closure)` called 3 times in a row on `sundqvist_column_state` built from the multi-regime columns, 1200 s step. Golden of the third call | precipitation diagnostic > 0 in some column |
| `sbl_{mode}` for mode ∈ {bulk, external, none} | `SimpleBoundaryLayer(surface_fluxes=mode)` on `climt.get_default_state` with a 2 K air–surface temperature difference; for `external`, sensible/latent fluxes set to 10 and 50 W m⁻² | some sensible-flux or wind-stress output ≠ 0 |
| `simcloud` | `SimCloud()` on `simcloud_moist_state([SimCloud()])` | some cloud fraction > 0 |
| `sea_ice_{growing,melting}`, `land_ice_{cold,melting}` | `SeaIce(implicit_surface_flux=True)` / `LandIce(implicit_surface_flux=True)` on `get_default_state` with 1 m of ice and 0.1 m of snow, called 3 times. The surface flux is −50 W m⁻² for `growing`/`cold` and +150 W m⁻² for `melting`, with a turbulent-flux derivative of 20 W m⁻² K⁻¹ | thickness changes in every case; `melting` cases melt snow and then ice (the snow is fully consumed by the third call) |

- [ ] **Step 3: Record the fixtures**

Run: `CLIMT_RECORD_GOLDEN=1 python -m pytest tests/test_golden_outputs.py -q`, then `python -m pytest tests/test_golden_outputs.py -q`
Expected: 22 `.npz` files in `tests/golden/` (6 + 6 + 2 + 3 + 1 + 4), and the second run passes.

- [ ] **Step 4: Commit**

```bash
git add tests/states.py tests/test_golden_outputs.py tests/golden tests/test_emanuel_v3_parity.py tests/test_sundqvist_condensation.py tests/test_simcloud_components.py
git commit -m "test: golden outputs for Emanuel, Sundqvist, SBL and SimCloud before the style refactor"
```

### Task 4: Ruff ratchet replaces flake8

> **23 Dec:** not done; flake8 is still in `tox.ini` and `setup.cfg`. Unchanged.

**Files:**
- Modify: `pyproject.toml` (add `[tool.ruff]`), `tox.ini` (the `flake8` env becomes `lint`, running `ruff check climt`), `.github/workflows/python-package.yml:34-37` (lint step)
- Modify: `setup.cfg` and `tox.ini` (delete the `[flake8]` sections)
- Create: `scripts/literal_census.py`

**Interfaces:**
- Produces: the per-file-ignore list in `pyproject.toml`. Tasks 5–10 delete their own entries from it.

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

- [ ] **Step 3: Write the literal census**

`python scripts/literal_census.py FILE...` parses each file with `ast`. It counts int and float `ast.Constant` nodes inside function bodies (excluding `__init__` and bools), and ignores {0, 1, 2, 0.5, -1}. For each file it prints the count, the number of distinct values and the path, then one line per distinct value with its line numbers. Run it on `climt/_components/emanuel/pure_python_v3.py`, `climt/_components/emanuel/kernel_jax.py`, `climt/_components/sundqvist_condensation.py`, `climt/_components/simple_boundary_layer/component.py` and `climt/_components/simcloud/component.py`, plus `simcloud/kernels_jax.py`, and put the totals in the commit message. Expect totals somewhat higher than those in "Why", which also ignored 3, 4, 10, 100 and 1e-3.

- [ ] **Step 4: Verify**

Run: `ruff check climt && tox -e lint`
Expected: both exit 0.

- [ ] **Step 5: Commit**

```bash
git add scripts/literal_census.py && git commit -am "build: ruff lint gate with a complexity ratchet, replacing flake8; literal census"
```

### Task 5: One Python Emanuel

> **23 Dec:** not done: `pure_python.py`, `pure_python_v2.py`, `pure_python_component.py` and the verify/compare scripts are all still there. `condensate_heat_capacity` already exists (`emanuel_condensible_params` in `pure_python_v3.py`): drop that step. Literals inside functions are now 56 in `pure_python_v3.py` (1217 lines) and 92 in `kernel_jax.py`.

**Files:**
- Delete: `climt/_components/emanuel/pure_python.py`, `pure_python_v2.py`, `pure_python_component.py`
- Rename: `pure_python_v3.py` → `python_component.py`; update `emanuel/__init__.py` and the lazy import in `kernel_jax.py`
- Delete: `tests/test_emanuel_optimization.py` (a copy of the v3 parity test), `tests/verify_v3_basic.py`, `tests/verify_nonzero_parity.py`, `tests/compare_emanuel_parity.py`
- Modify: `tests/test_emanuel_v3_parity.py`, renamed to `tests/test_emanuel_python.py`
- Move: `climt/_components/emanuel/convect_history.pdf`, `reference.pdf`, `essentials.txt` → `docs/references/emanuel/`

**Interfaces:**
- Consumes: `tests/golden/emanuel_v1_reference_*.npz` and `emanuel_python_*.npz` (Task 3)
- Produces: `climt._components.emanuel.python_component.EmanuelConvectionPython` and `.EmanuelParams`. The alias `EmanuelConvectionPythonV3` is deleted.
- Produces: `EmanuelParams` gains the required fields `LF`, `T_MIN` and `T_MAX`, taking the place of the `lf`, `t_min` and `t_max` keyword arguments. Those arguments are removed from `pure_python_v3.py:377`, `:996` and `:1064` and from `kernel_jax.py:102` and `:926`, so no literal defaults remain. `__init__` sets `LF` from `get_constant("latent_heat_of_fusion", "J/kg")`, as it does today, and `T_MIN=233.15`, `T_MAX=268.15` (group 3, citing Emanuel's ice ramp). The values do not change, so the goldens do not change.
- Produces: `climt/_components/emanuel/constants.py`, holding the group-4 constants (tolerances such as 1e-30, iteration limits), imported by both `python_component.py` and `kernel_jax.py`. Group-3 literals in either file become `EmanuelParams` fields. Group-2 fit coefficients (the saturation fits in `kernel_jax.py:18-37`, including 273.15 and 1013.25) stay where they are.

- [ ] **Step 1: Rewrite the parity test against the frozen v1 outputs**

`test_emanuel_python_matches_v1_reference(ncol, moisture_type)` runs `EmanuelConvectionPython` and compares with `emanuel_v1_reference_{ncol}_{moisture}.npz` at `atol=1e-3, rtol=1e-3`, the tolerance of the test it replaces. Keep `test_component_runs_with_the_jit_disabled` unchanged. Mark the `emanuel_v1_reference` golden case in `test_golden_outputs.py` as record-only (skip in compare mode).

- [ ] **Step 2: Grep the whole repo for the old modules**

Run: `git grep -n "pure_python_v2\|pure_python_v3\|emanuel.pure_python\b\|EmanuelConvectionPythonV[23]\|EmanuelConvectionPythonComponent\|pure_python_component"`
Expected: after the edits in this task, matches only in `docs/superpowers/plans/` and `HISTORY.rst`.

- [ ] **Step 3: Delete, rename and move**

Replace the local `njit` fallback in the renamed file (`pure_python_v3.py:20-25`) with `from ..._core.backend import jit_compile`.

- [ ] **Step 4: Move the constants**

Run `scripts/literal_census.py` on `python_component.py` and `kernel_jax.py`. Classify every literal it lists into the four groups and put the table in the commit message. Move groups 3 and 4 as described under Interfaces. A literal that appears in both files must end up as a single definition.

- [ ] **Step 5: Pin numba–JAX agreement off the defaults**

Add `test_numba_and_jax_agree_with_non_default_params` to `tests/test_emanuel_jax_parity.py`. It runs both paths on `emanuel_state(30, 4, "unstable")` with `T_MIN=238.15` and `T_MAX=263.15` and asserts agreement at the tolerance the existing JAX parity test uses. It also asserts that the result differs from the default-parameter run, so the parameters really reach both paths. Skip it if JAX is absent.

- [ ] **Step 6: Verify**

Run: `python -m pytest tests/test_emanuel_python.py tests/test_emanuel_jax_parity.py tests/test_emanuel_detrainment.py tests/test_golden_outputs.py tests/test_components.py -k "emanuel or Emanuel" -q && ruff check climt`
Expected: pass. Also remove any ratchet entries for the deleted files.

- [ ] **Step 7: Commit**

```bash
git commit -am "refactor(emanuel): keep one Python implementation; freeze v1 outputs as the oracle; shared constants"
```

### Task 6: Sundqvist as a package, physics written once

> **23 Dec:** not done; `sundqvist_condensation.py` is 1055 lines and still has its `_py`/numpy twins, but it now imports `huang_q_sat_and_slope` from `_core/saturation.py`, so that twin is gone. 43 literals.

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
- Produces: also in `params.py`, the group-4 constants (the 1e-12 and 1e-13 tolerances and the 40/50 iteration limits that the census lists) as named module constants, each named for what it bounds.
- Produces: in `microphysics.py`: `cover_sbk89(U, u00) -> float`, `liquid_fraction_and_slope(T, params) -> (float, float)`, `coalescence_factor(precip_above, params) -> float` and `temperature_factors(T, params) -> (F_T_c0, F_T_mr)`. The last two are the bodies of the `use_coalescence` and `use_cold_microphysics` branches at `sundqvist_condensation.py:147-168`, and they return 1.0 when their switch is off. `supersat_guard_layer(...)` is the same as `_supersat_guard_layer`. All are `@jit_compile(cache=True)`.
- Produces: `component.py` calls the kernels through the module (`from . import kernels`, then `kernels._sundqvist_step_kernel(...)`), so the no-numba test can monkeypatch them.
- Consumes: `tests/golden/sundqvist_*.npz` (Task 3).

- [ ] **Step 1: Replace the twin-based test**

The test at `tests/test_sundqvist_condensation.py:271` compares `_sundqvist_step_kernel` with `_sundqvist_step_numpy`. Change it to `test_kernel_matches_its_python_function`, which compares `_sundqvist_step_kernel` with `_sundqvist_step_kernel.py_func` on the multi-regime columns at `rtol=1e-12` (skip if `not HAS_NUMBA`). Also add `test_component_runs_without_numba`: it monkeypatches `kernels._sundqvist_step_kernel` and `kernels._equilibrium_step_kernel` to their `.py_func` and checks the `sundqvist_sbk89` golden at `rtol=1e-12`. Any `_*_py` helper tests call the `.py_func` of the jit version.

- [ ] **Step 2: Grep the whole repo for `sundqvist_condensation` and the `_py` names, then split the file**

Delete `_cover_sbk89_py`, `_liquid_fraction_and_slope_py`, `_supersat_guard_layer_py`, `_sundqvist_step_numpy` and `_huang_q_sat_and_slope_py`. Replace the inline literals in `_step5_and_6_column` and the equilibrium path with the `params` fields above and with calls to `coalescence_factor` and `temperature_factors`. Each kernel helper's docstring cites its SBK89 step and equation.

- [ ] **Step 3: Verify**

Run: `python -m pytest tests/test_sundqvist_condensation.py tests/test_golden_outputs.py -k "sundqvist" -q && ruff check climt`
Expected: pass. `git grep -nE "\b(250|268|233)\.0\b" climt/_components/sundqvist` matches only `params.py`. `scripts/literal_census.py climt/_components/sundqvist/*.py` lists only group-2 fit coefficients outside `params.py`. No file in `sundqvist/` is over 400 lines. Remove the ratchet entry for the old file. Add none for the new files unless `_step5_and_6_column` still breaks C901; if it does, say so in the commit message.

- [ ] **Step 4: Commit**

```bash
git commit -am "refactor(sundqvist): package split, one implementation, named SBK89 constants"
```

### Task 7: Split the boundary-layer kernel into named steps

> **23 Dec:** `SimpleBoundaryLayer` gained `drag.py`, lost its coupled mode, and still uses 0.608 nine times; its kernel's flux branch has three modes (`_FLUX_MODES`) and reports its response for the owns-flux coupling. The new `StableBoundaryLayer` (Louis 1979, 607 lines, no 0.608) is the boundary layer of both AMIPs. Whether to split it as well is open (see Status).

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

- [ ] **Step 2: Verify the split alone**

Run: `python -m pytest tests/test_golden_outputs.py -k sbl -q`
Expected: pass against the existing fixtures. Commit: `git commit -am "refactor(sbl): kernel reads as named per-column steps"`.

- [ ] **Step 3: Derive the virtual-temperature factor (the plan's only re-record)**

Add the field `virtual_factor` to the SBL params tuple. `SimpleBoundaryLayer.__init__` sets it to `get_constant("gas_constant_of_vapor_phase", "J/kg/degK") / get_constant("gas_constant_of_dry_air", "J/kg/degK") - 1` (0.60801 with climt's defaults). Replace the seven uses of `0.608` with it. Run the golden test and confirm that it fails only for `sbl_*`. Then re-record those three fixtures with `CLIMT_RECORD_GOLDEN=1 python -m pytest tests/test_golden_outputs.py -k sbl`, and before re-recording print the largest relative change per key. Expected: under 1e-5.

- [ ] **Step 4: Verify**

Run: `python -m pytest tests/test_golden_outputs.py -k sbl tests/test_components.py -k "BoundaryLayer" tests/test_simple_boundary_layer.py -q && ruff check climt`
Expected: pass. `_boundary_layer_kernel` is at most 80 lines, and its ratchet entry is removed.

- [ ] **Step 5: Commit**

```bash
git add tests/golden && git commit -am "refactor(sbl): virtual-temperature factor from gas constants (max rel. change <stated>)"
```

### Task 8: SimCloud constants, in all three implementations

> **23 Dec:** not done; `simcloud/component.py` has 64 literals inside functions (was 78).

**Files:**
- Modify: `climt/_components/simcloud/component.py` (`SimCloudParams`, `simcloud_core`, `simcloud_kernel`, `SimCloud.__init__`)
- Modify: `climt/_components/simcloud/kernels_jax.py`

**Interfaces:**
- Consumes: `tests/golden/simcloud.npz` (Task 3); the existing core-vs-kernel test (`tests/test_simcloud_components.py:58`) and `tests/test_simcloud_jax.py`.
- Produces: new `SimCloudParams` fields for each group-3 literal the census lists (for example the 2750 m inversion offset, the 80000 Pa level and 0.05), with the citation in a comment. Each new field is static: it is not added to `_NUMBER_FIELDS`, so it lands in `SimCloudConstants`, and the traced set (and therefore which gradients exist) is unchanged. Group-4 constants go to module level in `component.py` and are imported by `kernels_jax.py`. Group 2 (the Huang and Park fits: 34.4942, 1.57, 105, 1.3, −0.1 …) stays inside the fit functions.
- Out of scope: splitting `simcloud_core` or `simcloud_kernel` into smaller functions.

- [ ] **Step 1: Classify**

Run `scripts/literal_census.py climt/_components/simcloud/component.py climt/_components/simcloud/kernels_jax.py` and put the table of literals and groups in the commit message. A literal that appears in all three implementations must end up as a single definition.

- [ ] **Step 2: Move groups 3 and 4 in all three implementations**

Move each 273.15 that sits outside its fit function into the fit function (see Global Constraints).

- [ ] **Step 3: Verify**

Run: `python -m pytest tests/test_golden_outputs.py -k simcloud tests/test_simcloud_components.py tests/test_simcloud_jax.py -q && ruff check climt`
Expected: pass with the fixture unchanged. The census on the two files lists only group-2 coefficients outside `SimCloudParams` and the module constants.

- [ ] **Step 4: Commit**

```bash
git commit -am "refactor(simcloud): name tunable constants once for numpy, numba and JAX"
```

### Task 9: One thermodynamics module; every formula written once

> **23 Dec: mostly done another way.** #240 writes Huang once, in `_core/saturation.py` and `saturation_jax.py`, and the Rankine–Kirchhoff curve with `saturation_reference_{temperature,pressure}_of_water` takes the place of this task's `clausius_clapeyron_es` and its T_REF/P_REF keys. Left: Bolton, written in `util.bolton_q_sat`, inline in `grid_scale_condensation.py:152`, in `condensibles.py:280` (in hPa) and in `emanuel/kernel_jax.py:29`; and local `HAS_NUMBA` fallbacks in `cork/common.py`, `grid_scale_condensation.py`, `held_suarez.py`, `radiation.py` and `condensibles.py` (437 lines). Whether `condensibles.py` and `saturation.py` stay two modules is open.

`condensibles.py` loses its defaults in Task 1. What remains is thermodynamics that only Emanuel uses (`CondensibleParams`, `get_condensible_params`, `_sat_vap_pressure`, `_lv`, `_lcl_pressure`, `compute_qs`). Its water branch repeats Bolton, which other files also repeat, and the Huang fit is coded three times. This task puts each formula in one place, `_core/thermodynamics.py`, and deletes `condensibles.py`. The JAX ports (`emanuel/kernel_jax.py`, `simcloud/kernels_jax.py`) stay separate by the rule in "Why", but they call one JAX version of each formula and use no literals of their own.

**Files:**
- Create: `climt/_core/thermodynamics.py`
- Delete: `climt/_core/condensibles.py`
- Modify: `climt/_core/util.py` (remove `bolton_q_sat`, `bolton_dqsat_dT`, `calculate_q_sat`), `climt/_core/__init__.py`, `climt/__init__.py` (public names re-exported from the new module and unchanged)
- Modify: `climt/_components/grid_scale_condensation.py`, `second_best/component.py`, `simcloud/component.py`, `simcloud/condensation.py`, `sundqvist/kernels.py` (from Task 6), `emanuel/python_component.py` and `emanuel/kernel_jax.py` (from Task 5)
- Modify: the files that define a local `HAS_NUMBA`/`njit` fallback: `cork/common.py`, `grid_scale_condensation.py`, `held_suarez.py` and `radiation.py`. Emanuel's fallback goes in Task 5.
- Modify: `earth.toml`, `mars.toml`, `titan.toml` (two new condensible keys), `REQUIRED_KEYS` handling in `atmospheric_properties.py`
- Modify: `tests/test_condensibles.py`, renamed to `tests/test_thermodynamics.py`; `tests/test_emanuel_detrainment.py:332`; `tests/test_per_column_parameters.py:135`; `tests/test_utils.py`

**Interfaces** (all `@jit_compile(cache=True)` scalar functions unless stated; T in K, pressures in Pa):
- `bolton_es(T) -> float`: 611.2·exp(17.67(T − 273.15)/(T − 29.65)), citing Bolton (1980, MWR 108, 1046), eq. 10. `bolton_q_sat(T, p, Rd, Rv)` and `bolton_dqsat_dT(T, Lv, Rv, q_sat)` keep their public signatures and call it.
- `buck_q_sat(surf_temp, surf_press, Rd, Rv)`: today's `calculate_q_sat` (Buck 1981, with enhancement factor). `calculate_q_sat` stays as a public alias. `simple_physics/kernel.py` keeps its own float32 copy, because the DCMIP simple-physics protocol fixes single precision; its docstring says so.
- `huang_es_liquid(tc) -> float`, `huang_es_ice(tc) -> float` (tc in °C, already floored): Huang (2018, JAMC 57, 1265). `huang_q_sat` and `_huang_es` (simcloud) and `_huang_q_sat_and_slope` (simcloud and Sundqvist) call them, and keep only the derivative terms of the slope as their own code.
- `clausius_clapeyron_es(T, Lv, Rv, T_ref, p_ref) -> float`: p_ref·exp((Lv/Rv)(1/T_ref − 1/T)).
- `emanuel_ice_es(T) -> float`: the sub-freezing branch of today's `_sat_vap_pressure`, citing the Emanuel CONVECT 4.3c reference.
- `CondensibleParams` gains `T_REF` and `P_REF`, read from two new keys required in every `[condensible_properties]`: `reference_saturation_temperature` and `reference_saturation_pressure`. Titan gets 111.65 K and 101325 Pa (the normal boiling point of CH₄), Mars 194.7 K and 101325 Pa (the 1-atm sublimation point of CO₂), and Earth 373.15 K and 101325 Pa (the normal boiling point; Bolton is used for water, so these are not read). Each has a `source`. `_sat_vap_pressure` becomes `saturation_vapor_pressure(T, cond) -> float` (Pa): `bolton_es` / `emanuel_ice_es` for `h2o`, and `clausius_clapeyron_es(T, cond.LV0, cond.RV, cond.T_REF, cond.P_REF)` otherwise. The literals `5.1e5/518.3`, `5.71e5/188.9`, `111.65`, `194.7` and `1013.25` disappear from both Emanuel paths. Their values equal Titan's and Mars's LV0/RV exactly, so outputs do not change. **Units:** callers that use hPa today (Emanuel) divide by 100 at the call site.
- `latent_heat(T, cond) -> float`: today's `_lv`, which only tests use. Emanuel's kernels call it in place of their inline `cond.LV0 - CPVMCL * (T - cond.T_freeze)`.
- `lcl_pressure(P, RH, T, cond)`, `compute_qs(T, P, cond, RD)`, `get_condensible_params()` and `SPECIES_ID` move unchanged.

- [ ] **Step 1: Write the tests** in `tests/test_thermodynamics.py`

Move the existing `test_condensibles.py` assertions across, adapting them to Pa. Add:
- `test_bolton_written_once`: `bolton_es(T) / 100` equals Emanuel's water branch `saturation_vapor_pressure(T, cond_h2o) / 100` for T ∈ {250, 273.15, 300} K at rtol 1e-12;
- `test_cc_branch_reads_profile`: under the Titan profile, `saturation_vapor_pressure(111.65, cond)` is 101325 Pa;
- `test_no_formula_literals_outside_thermodynamics`: `git grep -nE "17\.67|34\.4942|5\.1e5|5\.71e5" -- climt/_components` returns only `grundner_cloud_cover.py`, whose RH closed form is that paper's own formula and stays.

- [ ] **Step 2: Implement, then delete `condensibles.py`**

Run `git grep -n "condensibles\|calculate_q_sat\|bolton_q_sat\|_huang_\|huang_q_sat" -- climt tests examples scripts docs ':!docs/superpowers'` and update every hit. Replace each local `HAS_NUMBA`/`njit` fallback with `from .._core.backend import jit_compile, HAS_NUMBA`.

- [ ] **Step 3: Verify**

Run: `python -m pytest tests/test_thermodynamics.py tests/test_golden_outputs.py tests/test_components.py tests/test_emanuel*.py tests/test_simcloud*.py tests/test_sundqvist_condensation.py tests/test_utils.py -q && ruff check climt`. Expected: pass with every fixture unchanged at rtol 1e-12. This task changes no value. Rerun the Task 0 suite without numba (`tox -e py311-pure` on the same tests).

- [ ] **Step 4: Commit**

```bash
git commit -am "refactor(thermo): one module for saturation and condensible thermodynamics; drop condensibles.py and local njit fallbacks"
```

### Task 10: One snow–ice column for sea ice and land ice

> **23 Dec:** not done; `sea_ice` (501 lines) and `land_ice` (563 lines) are still separate. #238 changed both and added `LandIceSurface` (`land_ice/surface.py`) and the owns-flux surface coupling, so Step 1 must compare against `develop`, not the 16 December files.

`_sea_ice_columns` (sea_ice/component.py, 149 lines after ocean-ladder) and `_land_ice_columns` (land_ice/component.py) share about two thirds of their lines. `__init__`, `_update_constants` and `array_call` are 82%, 100% and 76% the same. The shared steps are: layer properties from the snow fraction; the column solve with the surface-melt switch and the implicit surface flux; surface melt of snow and then ice; and the output writing (temperatures, interface heights, albedo). Only the bottom of the column differs:

| | sea ice | land ice |
|---|---|---|
| bottom boundary | flux, `-q_ocean_in` | fixed temperature, `soil_surface_temperature` |
| bottom flux output | `_round6((T₁ − T₀)(κ₀ + κ₁)/2 / dz)` → `q_ocean_out`; basal growth `−flux·dt/(ρ₀ L_f)` | `(T₀ − T₁) κ₀ / dz` → `ground_flux_out`; no basal growth |
| negative thickness | ice set to 0; the leftover energy goes to `q_ocean_out` | ice **and snow** set to 0; the leftover energy is dropped |

This task moves the shared steps into `_core/snow_ice_column.py` and leaves each component with only its bottom. **Both components must give exactly the outputs they give today.** The two differences in the last two rows look like divergence rather than design, but this task does not resolve them; they are listed under "Decisions and open questions" for Joy.

**Files:**
- Modify: `climt/_core/snow_ice_column.py` (add the helpers below, beside `_solve_column_kernel`)
- Modify: `climt/_components/sea_ice/component.py`, `climt/_components/land_ice/component.py`
- Create: `climt/_components/_ice_base.py` (the shared Stepper code)
- Test: `tests/test_golden_outputs.py` (the four ice cases from Task 3), `tests/test_components.py` (`TestSeaIce`, `TestLandIce`, `TestIceSheet*`), plus the existing `tests/test_sea_ice*.py` and `tests/test_land_ice*.py`

**Interfaces** (all `@jit_compile(cache=True)`, called once per column from each component's `prange` loop):
- `snow_ice_layer_properties(snow_fraction, num_layers, rho_ice, rho_snow, C_ice, C_snow, K_ice, K_snow) -> (rho, heat_capacity, kappa)`: arrays of length `num_layers − 1`, the loop at today's lines 57–68.
- `solve_with_surface_melt(temperature, rho, heat_capacity, kappa, dt, dz, net_flux, beta, T_melt, eps, bot_flag, bot_val) -> (new_temperature, melting, flux_at_melt, flux_through_top)`: from `check_melting` through the second solve, today's lines 70–103. `flux_through_top` is the conductive flux through the top interface of the final solve.
- `surface_melt(melting, flux_at_melt, flux_through_top, dt, rho_top, Lf, ice_thickness, snow_thickness_in) -> (ice_thickness, snow_thickness, melt_height, negative_energy)`: today's lines 122–143. `negative_energy` is the value to flag, or 0. `ice_thickness` comes in already updated for basal growth (sea ice) or equal to the input (land ice).
- `write_column(new_temperature, ice_thickness, snow_thickness, melt_height, albedo_snow, albedo_ice, albedo_melt, temperature_out_col, height_out_col) -> (surface_temperature, albedo)`: today's lines 151–165.
- Produces: `_ice_base.SnowIceStepper(Stepper)`, holding the identical `_update_constants`, the shared part of `__init__` (the constants, `implicit_surface_flux`, the `TURBULENT_FLUX_DERIVATIVE` input) and the shared part of `array_call` (building the active mask, pre-filling pass-through columns, unpacking constants). `SeaIce` and `LandIce` subclass it and implement `_bottom(...)` and their property dicts. The two kernels keep their own names and signatures, so `array_call`'s calls into them do not change.

- [ ] **Step 1: Check the starting point**

Run `git diff feature/ocean-ladder develop -- climt/_components/sea_ice climt/_components/land_ice`. The line numbers above are from `feature/ocean-ladder`'s version of `sea_ice/component.py`. If the diff is not empty, map each helper to the same code by content, not by line number, and note the mapping in the commit message.

- [ ] **Step 2: Extract the column helpers, one at a time**

Extract each helper in the order listed and run `python -m pytest tests/test_golden_outputs.py -k ice tests/test_components.py -k "SeaIce or LandIce or IceSheet" -q` after each one. Expected: pass at rtol 1e-12 every time. Keep `_round6` exactly where sea ice applies it today. Delete the second copy of `_round6`, and import it from `snow_ice_column.py`.

- [ ] **Step 3: Extract `SnowIceStepper`**

Run the same tests plus `python -m pytest tests/test_sea_ice*.py tests/test_land_ice*.py tests/test_sea_ice_itd*.py -q`. Expected: pass. `ThicknessDistributionSeaIce` does not use these classes (per its plan), so its tests confirm that nothing outside was touched.

- [ ] **Step 4: Verify size**

`_sea_ice_columns` and `_land_ice_columns` are each at most 50 lines. `git diff --stat` shows a net reduction. Remove both files' ratchet entries. Run `ruff check climt`.

- [ ] **Step 5: Commit**

```bash
git commit -am "refactor(ice): sea ice and land ice share one snow–ice column; each keeps only its bottom"
```

### Task 11: Ice melt conserves energy (re-record)

> **23 Dec:** not done. Unchanged.

Two energy errors sit in the melt step that Task 10 moves into `surface_melt`:
1. **Land ice drops the excess.** When the melt energy exceeds the snow and ice present, `LandIce` sets both to 0 and the rest of the energy disappears. `SeaIce` gives the rest to the ocean (`q_ocean_out`).
2. **Both convert energy to height with the top layer's density.** `height = energy / (ρ_top L_f)`, with ρ_top the density of the top layer, is then taken from the snow first and from the ice for the remainder. When melt crosses from snow into ice in one step, the ice part is melted at snow density, so more ice melts than the energy allows (ρ_ice / ρ_snow ≈ 2.8 times too much). When the snow is thinner than the top layer, the top layer counts as ice and the snow melts at ice density. Sea ice's leftover flux uses the same ρ_top, so it inherits the error.

The fix melts in energy, and sends what is left to the medium under the column: the ocean for sea ice, the soil for land ice. `SlabSurface` already reads `upward_heat_flux_at_ground_level_in_soil` from `LandIce`, so energy put there reaches the soil.

**Files:**
- Modify: `climt/_core/snow_ice_column.py` (`surface_melt`, from Task 10)
- Modify: `climt/_components/sea_ice/component.py`, `climt/_components/land_ice/component.py` (their bottom code only)
- Test: `tests/test_snow_ice_column.py`, `tests/test_sea_ice.py`, `tests/test_land_ice.py`; golden ice cases from Task 3

**Interfaces:**
- Consumes: Task 10's `surface_melt` and the two kernels.
- Produces: `surface_melt(energy, snow_in, ice_in, rho_snow, rho_ice, Lf) -> (snow_out, ice_out, leftover)`. `energy` and `leftover` are in J m⁻², with `energy ≥ 0`. Energy melts snow at ρ_snow·L_f per metre until the snow is gone, then ice at ρ_ice·L_f, and returns what is left. Basal growth and melt in `SeaIce` use ρ_ice, not the bottom layer's density.
- Sea ice: `q_ocean_out += leftover / dt`, as now. Land ice: `ground_flux_out -= leftover / dt`, i.e. the leftover goes down into the soil. Both docstrings say where the leftover goes.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("energy", [0.0, 1e6, 2.0e7, 5.0e8])  # none, part of the snow, snow and some ice, everything
def test_surface_melt_closes_energy(energy):
    snow, ice, lf = 0.05, 0.5, 3.34e5
    snow_out, ice_out, leftover = surface_melt(energy, snow, ice, 330.0, 917.0, lf)
    used = ((snow - snow_out) * 330.0 + (ice - ice_out) * 917.0) * lf
    assert used + leftover == pytest.approx(energy, rel=1e-12, abs=1e-9)
    assert snow_out >= 0 and ice_out >= 0 and leftover >= 0
    assert leftover == 0 or (snow_out == 0 and ice_out == 0)
```

In `tests/test_land_ice.py`, `test_melt_out_goes_to_soil` calls `_land_ice_columns` directly on one column: 0.01 m of ice, no snow, all nodes at the melting point, a downward surface flux of 500 W m⁻², β = 0 and dt = 1 day. From the returned temperatures and the input layer thickness dz = 0.01/(N − 1), compute the bottom conductive flux (T₀ − T₁)k/dz and the top one, F_top. The melt energy is E = (500 − F_top)·86400 and the leftover is E − 0.01·ρ_ice·L_f. Expected: thickness 0, and `ground_flux_out` equal to the bottom conductive flux minus leftover/86400, to 1e-9 relative. Add the same test for `_sea_ice_columns`, with the leftover added to `q_ocean_out`.

- [ ] **Step 2: Run them**

Run: `python -m pytest tests/test_snow_ice_column.py -k surface_melt tests/test_land_ice.py::test_melt_out_goes_to_soil -q`. Expected: FAIL (wrong signature, and no leftover in land ice).

- [ ] **Step 3: Implement as in Interfaces.** Keep `_round6` and the negative-energy flag where they are.

- [ ] **Step 4: Re-record and commit**

Run the ice tests and the golden ice cases. Only ice caches may fail. Print the largest relative change per cache. Expected: no change where the melt stays inside the snow layer; changes in the melting cases. Re-record those and commit:

```bash
git commit -am "fix(ice): melt in energy, snow then ice at their own densities; land ice sends leftover melt energy to the soil (re-record; see message)"
```

### Task 12: Backward-Euler ice column on a stretched grid (re-record)

> **23 Dec:** not done; `snow_ice_column.py` (130 lines) is still Crank–Nicolson on uniform layers, with no `surface_melt`. With `implicit_surface_flux=True` from #238, this task's argument (thin layers only at the top) holds as written.

`_solve_column_kernel` is Crank–Nicolson on uniform layers dz = H/(N − 1), with N = 30 interface nodes by default in `get_default_state`. Each step multiplies the shortest mode by (1 − 2r)/(1 + 2r), with r = D·dt/(2dz²) and D = k/(ρc) ≈ 1.1 × 10⁻⁶ m² s⁻¹. On thin ice r is large and the factor is close to −1. The kernel, measured with dt = 30 min and a 1 K interior bump between fixed ends, shows this (see "Decisions and open questions"): at 0.3 m of ice the bump goes −0.69, +0.70, −0.55, +0.56 over four steps. Backward Euler multiplies every mode by 1/(1 + 4r sin²(…)), which lies between 0 and 1, so it damps every mode. Once the surface flux is implicit, accuracy needs only the top layer thinner than about √(D·dt) ≈ 4.5 cm. The layers below can be thicker.

Thickness changes still move the nodes with the column, as now. A conservative enthalpy remap is not part of this task (see "Left for later").

**Files:**
- Modify: `climt/_core/snow_ice_column.py` (solver, `snow_ice_layer_properties`, new `ice_node_fractions`)
- Modify: `climt/_components/sea_ice/component.py`, `climt/_components/land_ice/component.py`, `climt/_components/land_ice/surface.py` (its `np.linspace` heights at line 188), `climt/_core/initialization.py` (`get_default_state`'s `n_ice_interface_levels` default 30 → 10)
- Modify: `HISTORY.rst` (new scheme, new default level count, new `layer_stretching` argument)
- Test: `tests/test_snow_ice_column.py`, `tests/test_sea_ice.py`, `tests/test_land_ice.py`, `tests/test_conservation.py`; golden ice cases

**Interfaces:**
- `ice_node_fractions(n_nodes, stretching) -> ndarray`: node heights as fractions of the column height, 0 at the base and 1 at the top. The n_nodes − 1 layers thin upward geometrically, each `stretching` times thinner than the one below; `stretching = 1` is uniform. With 10 nodes and stretching 1.5, the top layer is 0.5/(1.5⁹ − 1) = 1.34% of the column: 1.3 cm at 1 m, 4 cm at 3 m and 13 cm at 10 m.
- `_solve_column_kernel(rho, c, kappa, temperature, dt, dz, top_flag, top_val, bot_flag, bot_val, top_coef=0.0)`: `dz` becomes the array of the n − 1 layer thicknesses. The scheme becomes backward Euler in finite-volume form: node j holds half of each layer next to it, and the boundary conventions stay as they are. `solve_column` changes the same way.
- `snow_ice_layer_properties` takes the layer edges and the ice thickness, and assigns material by position instead of by `snow_level = int((1 − f)N) − 1`. A layer that straddles the snow–ice boundary gets the thickness-weighted ρc and the series (harmonic) conductivity of its two parts.
- `SeaIce(layer_stretching=1.5)` and `LandIce(layer_stretching=1.5)` write `height_on_ice_interface_levels` as `ice_node_fractions(N, layer_stretching) · H`.

- [ ] **Step 1: Write the failing tests** in `tests/test_snow_ice_column.py`

```python
def test_backward_euler_never_rings():           # 0.1 m, 30 nodes, dt 1800 s, 1 K bump between fixed ends
    ...                                          # bump > 0 and decreasing on each of 4 steps
def test_column_conserves_enthalpy():            # flux top and bottom, stretched grid, random T
    ...                                          # sum(rho*c*V_j*(T_new - T_old)) == dt*(F_top - F_bot), rel 1e-12
def test_uniform_fractions_are_linspace():       # ice_node_fractions(7, 1.0) == np.linspace(0, 1, 7)
def test_straddling_layer_is_in_series():        # half snow, half ice: kappa == 2/(1/K_snow + 1/K_ice)
def test_stretched_matches_fine_reference():
    # diurnal surface flux 100 sin(2 pi t / 1 day) W m^-2, beta = 20 W m^-2 K^-1 (implicit),
    # base fixed at 271.35 K; H in {0.3, 1, 3} m sea ice and 10 m land ice.
    # 10 nodes, stretching 1.5, dt 1800 s versus 400 uniform nodes, dt 60 s.
    ...                                          # RMS surface-temperature difference over days 3-5 < 0.2 K
```

Keep the existing steady-state and linearised-flux tests; their expected values do not depend on the time scheme.

- [ ] **Step 2: Run them**

Run: `python -m pytest tests/test_snow_ice_column.py -q`. Expected: the first, second, fourth and fifth fail (the scheme rings, there is no array `dz`, the layer is all one material), and the third errors (`ice_node_fractions` undefined).

- [ ] **Step 3: Implement as in Interfaces.**

- [ ] **Step 4: Check the reference comparison**

If any thickness fails the 0.2 K test, report the RMS errors for 10, 15 and 20 nodes at stretching 1.3, 1.5 and 1.8, and stop. Do not change the defaults without Joy.

- [ ] **Step 5: Re-record and commit**

Run all ice tests, `tests/test_conservation.py` and the golden ice cases. Only ice caches may fail. Print the largest change per cache, and the explicit-flux stability number β·dz_top/k for 3 m of ice before and after (0.94 with 30 uniform nodes, 0.36 with the stretched grid). Re-record and commit:

```bash
git commit -am "fix(ice): backward-Euler column on a stretched grid; straddling layers in series; 10 levels by default (re-record; see message)"
```

### Task 13: Write the house style down; remove stale top-level docs

**Files:**
- Modify: `CONTRIBUTING.rst`, adding a "Writing a component" section
- Delete: `GEMINI.md` (it describes `graphify-out/`, which was removed 2026-08-08)
- Delete: `appveyor.yml` (Python 3.6, replaced by GitHub Actions) and its badge at `README.rst:14-15`.
- Move: `generate_test_table.py` (root) and `climt/_data/cork/parmentier/generate_data.py` (a generator script inside the package data) → `scripts/`. Fix any path they hard-code.
- Delete: `climt/_core/fortran.py:imported_extension` (nothing references it).
- Move: `EMANUEL_OPTIMIZATION.md` → `docs/dev/emanuel_optimization.md`. Rewrite the claim that a `JaxBackend` sympl backend exists (it was never merged) and the V2/V3 section, so they describe the single `python_component.py`.

- [ ] **Step 1: Write the section**

It holds these rules, each in one or two sentences, with `grid_scale_condensation.py` as the worked example of the target shape (after Task 9 it again calls the shared Bolton function, as its pre-2026 version did):
1. Layout: a component is either a module, or a package with `component.py` (property dicts, validation in `__init__`, a thin `array_call`), `kernels.py` (numba-compilable), optionally `kernels_jax.py`, and optionally `params.py`.
2. `array_call` unpacks the state, calls a kernel and packs the outputs. Physics does not go there.
3. A second implementation of the same physics stays only if it runs in production on some backend (no-numba fallback, JAX) and has a parity test. A copy kept only for tests, or a superseded version, is deleted and its outputs are frozen in `tests/golden/`. No `_v2`/`_v3` modules: the history lives in git.
4. Constants fall into four groups:
   - physical constants come from `sympl.get_constant`;
   - coefficients of a cited closed-form fit stay inline, in the one function that implements the fit;
   - empirical or tunable numbers are `params` fields with a citation and an equation number;
   - tolerances and iteration limits are named module constants.

   A constant used by both a numba and a JAX implementation is defined once. `scripts/literal_census.py` lists the literals in a file.
5. A helper's docstring names the equation or step it implements. A component's docstring names every sympl constant it reads, with its meaning. Every value in a built-in planet profile carries a `source`.
6. Experiment scripts go in `scripts/experiments/`, never in `tests/`.
7. The ruff ratchet in `pyproject.toml` only shrinks.

- [ ] **Step 2: Verify**

Run: `git grep -n "GEMINI.md\|EMANUEL_OPTIMIZATION.md"`
Expected: no matches outside `docs/superpowers/plans/`.

- [ ] **Step 3: Commit**

```bash
git commit -am "docs: component house style; drop stale top-level notes"
```

### Task 14: Whole-branch check

- [ ] **Step 1:** Run the full suite as in Task 0, Step 4. Expected: the same pass count, minus the deleted duplicate Emanuel tests, plus the new golden, Sundqvist and Emanuel numba–JAX tests.
- [ ] **Step 2:** Run `tox -e py311-pure -- tests/test_golden_outputs.py tests/test_sundqvist_condensation.py tests/test_emanuel_python.py`. Expected: pass without numba.
- [ ] **Step 3:** Rerun the size measurement from Task 0, Step 3, and report before and after line counts and the number of ratchet entries removed in the PR description. Rerun `scripts/literal_census.py` on the five target modules, and report the before/after totals alongside them.

## Decisions and open questions

**Resolved 2026-12-16:** the water values where the condensible and water names disagreed (Lv 2.501e6 vs 2.5e6, cpv 1870 vs 1846, condensate cp 2500 vs 4185.5) now take the accurate value at 0 °C, and Emanuel's CL = 2500 becomes a scheme parameter. Task 2 Step 5b carries this out.

Also `reference_air_pressure` is 101320 Pa, not the standard 101325 Pa. It is used by `held_suarez`, `dry_convection` and `get_grid`.

**Resolved 2026-12-16:** Joy accepted these sourced values and the split of `reference_air_pressure`. Task 2 carries them out, and this table is kept for reference:

| profile | `stellar_irradiance` (W/m²) | surface / reference pressure (Pa) | sources |
|---|---|---|---|
| earth | 1361.0 (climt uses 1367 today) | 101325 (standard atmosphere; climt uses 101320 today) | NSSDC Earth/Saturn fact sheet comparison table; Kopp & Lean (2011, GRL 38, L01706) give 1360.8 ± 0.5 |
| mars | 586.2 | 636 (6.36 mb at mean radius, varying from 4.0 to 8.7 mb with season) | NSSDC Mars fact sheet (current: 586.2 W/m²; an archived version gave 6.36 mb) |
| titan | 14.82 (at Saturn's semi-major axis) | 146700 (1467 ± 1 hPa) | NSSDC Saturn fact sheet; Fulchignoni et al. (2005, Nature 438, 785), Huygens HASI |
| trappist1e, trappist1e_hab2 | 900 | 100000 (1 bar in every THAI case) | Fauchez et al. (2020, GMD 13, 707), Tables 1 and 2 |
| hot_jupiter | 1.0 × 10⁶, computed as σ T★⁴ (R★/a)² with T★ = 6065 K and a/R★ = 8.76 | 100000 (1 bar, the usual reference level; the planet has no surface) | Torres et al. (2008, ApJ 677, 1324), HD 209458. The profile's g = 9.42 m/s² and its 3.53-day rotation match HD 209458 b |

Notes:
- `hot_jupiter.toml` should say it is HD 209458 b-like. `scripts/generate_hd209458b_reference.py` uses T_irr = 1450 K, which corresponds to σT⁴ ≈ 2.5 × 10⁵ W/m². That is an equilibrium-temperature choice, not the substellar flux, so it is not a conflict, but the TOML comment should say which one it holds.
- THAI's Table 1 also gives R = 0.91 R⊕, g = 0.93 g⊕ and a 6.1-day rotation, which `trappist1e*.toml` already match. THAI's Ben1/Hab1 dry air molar mass is 28 g/mol, against 28.97 in `trappist1e.toml`. That is outside this plan, but worth knowing.

**`reference_air_pressure` means two things.** `get_grid` uses it as the default *surface pressure*. `held_suarez` and `dry_convection` use it as the *p₀ of potential temperature*, which Held & Suarez (1994) fix at 1000 hPa. With one constant, Earth's choice is between 101325 (correct surface) and 100000 (correct θ, and the Held–Suarez protocol). On Mars, 636 Pa makes θ ≈ T at the surface, which is a sensible Mars convention, but it is a different convention from Earth's. Recommendation: in Task 2, split the constant into `mean_surface_air_pressure` (planet-dependent, required in every profile, used by `get_grid`) and `potential_temperature_reference_pressure` (in `[model]`, 100000 Pa, inherited by every profile, used by `held_suarez` and `dry_convection`). With that split, Earth's Held–Suarez output moves to the published protocol (1000 hPa instead of 1013.2 hPa), which is a value change and needs its own re-record commit.

**Open (for Joy; Task 10 keeps today's behaviour):**
- **Bottom conductive flux.** Sea ice uses the mean conductivity of the two bottom layers and rounds to 1e-6. Land ice uses the bottom layer's conductivity and does not round. One form is probably intended for both.
- **Land-ice clipping drops energy.** Resolved: Task 11 sends the leftover melt energy into the soil and also fixes the snow/ice density error in the melt.
- **`_round6`** reproduces Python's `round(x, 6)` from an older reference implementation. It quantises energies to 1e-6 J m⁻², with no physical reason given.
- **Layer thickness and the time scheme (found 2026-12-16).** The ice layers were made thin for stability of the *explicit* surface flux: an error in the skin temperature grows by β·dz/k per step, with β = −dF/dTs ≈ 20 W m⁻² K⁻¹, which is 4.5 at dz = 0.5 m and 0.45 at 0.05 m (`land_ice/surface.py` docstring). With `implicit_surface_flux=True` that limit is gone. Two things remain:
  1. **Accuracy needs only the *top* layer thin.** The top node is a skin, Ts = T_below + F·dz/k, which holds only if T is close to linear across dz, i.e. dz ≲ √(D·dt) ≈ 4.5 cm for ice at dt = 30 min (D = k/ρc ≈ 1.1 × 10⁻⁶ m² s⁻¹; the diurnal skin depth √(2D/ω) is ≈ 18 cm). The layers below can be much thicker.
  2. **Thin layers harm this solver.** `_solve_column_kernel` is Crank–Nicolson: the shortest mode is multiplied by (1 − 2r)/(1 + 2r) per step, with r = D·dt/(2dz²), which tends to −1 as dz shrinks. The layers are uniform, dz = H/N, so thin sea ice gets millimetre layers. Measured with the real kernel, 30 nodes, dt = 30 min, and a 1 K interior bump between fixed ends, the bump after steps 1–4 is:

     | H | dz | r | Crank–Nicolson | backward Euler |
     |---|---|---|---|---|
     | 2 m | 6.7 cm | 0.23 | +0.44 +0.31 +0.25 +0.21 | +0.59 +0.40 +0.30 +0.25 |
     | 1 m | 3.3 cm | 0.92 | −0.08 +0.27 +0.06 +0.14 | +0.35 +0.19 +0.14 +0.12 |
     | 0.3 m | 1.0 cm | 10 | −0.69 +0.70 −0.55 +0.56 | +0.11 +0.05 +0.04 +0.03 |
     | 0.1 m | 0.33 cm | 92 | −0.91 +0.88 −0.86 +0.84 | +0.03 +0.01 +0.00 +0.00 |

     So thin sea ice under Crank–Nicolson keeps a sign-flipping interior error that barely decays.
  - **Fix (Task 12; a value change):** make the column backward Euler, which damps every mode, in line with the rule that every diffusion column is implicit. Then use a fixed number of layers (≈ 10) on a stretched grid: the top layer at min(5 cm, H/N), the rest growing downward, in place of 30 uniform layers. This would be its own task after Task 10, so it is done once, in the shared column, with its own re-record commit. It also cuts the cost of each column solve about threefold.

## Left for later (listed so nobody adds it to this branch)

- **Conservative enthalpy remap for the ice column.** Nodes sit at fixed fractions of the column height, so when the ice grows or melts the temperatures move with the nodes, and the column's heat content changes without a flux. A remap, as in CICE, would close this. It needs its own design and plan. What that design must settle is in `docs/superpowers/specs/2026-12-16-ice-column-enthalpy-remap-note.md`, with an estimated error of about 2 W m⁻² while ice grows.

- Splitting SimCloud's `simcloud_core` / `simcloud_kernel` / `kernels_jax` into smaller functions (its constants are done in Task 8). All three run in production, and the JAX port follows `simcloud_core` op for op. Splitting them means splitting all three in step; do it only alongside a SimCloud physics change.
- Smaller near-copies, to clear up only when someone is already in the file: `rrtmg/sw` and `rrtmg/lw` `_get_mcica_arrays` (80% the same), the `cork/sw` and `cork/lw` `input_properties` dicts (69%), and the `socrates` longwave and shortwave `__init__` (66%, beside an existing `_base.py`).
- `build_column_model` (127 lines) and `initialization.get_grid` (121 lines, pre-2026). The ratchet lists them.
- Tightening `line-length` below 150. Do it as a separate formatting-only commit, if at all.
