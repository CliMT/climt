# Huang condensation everywhere: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.
>
> **Implementer: Gemini ("neon").** If the superpowers skills are not available to you, keep their discipline anyway: work the tasks in order; write the test first and watch it fail, then implement, watch it pass and commit. Keep a ledger at `.superpowers/sdd/2026-12-20-huang-condensation-everywhere/progress.md` (git-ignored), with one line per finished task and a `Ruling:` line for every deviation, saying why and what it costs if wrong. Do not push and do not merge.
>
> **Order:** run this plan before Task 7 of `docs/superpowers/plans/2026-12-20-jax-ports-three-planet.md` (on `feature/jax-three-planet`). That task uses the helpers made in Task 1 here.

**Goal:** Every model in climt's examples, scripts, benchmarks, docs and modelling tour condenses with `HuangCondensation` instead of `GridScaleCondensation`.

**Why (Joy, 20 Dec):** `GridScaleCondensation` computes saturation over liquid water only (Bolton 1980). `HuangCondensation` uses Huang's (2018) mixed-phase fits, blending water and ice between SimCloud's `T_min` = 233.15 K and `T_max` = 268.15 K and adding the heat of fusion for the ice share. These are the fits SimCloud uses for its relative humidity. For a condensible other than water, it uses that condensible's Rankine–Kirchhoff curve. Both components take the same inputs and give the same outputs, so a swap is one line; the work is in the results that change.

**Architecture:** Swap the component at every use. Make the modelling tour's "saturation humidity" helper Huang's, so that relative humidity 1 is still exactly where the condensation starts. Regenerate the tour's moist equilibria and re-measure the numbers its pages quote. `GridScaleCondensation` itself stays in climt, with its tests, API page, manual page and benchmark.

**Tech Stack:** Python 3.11, climt, sympl, numba, Quarto (tour pages).

**Spec:** none beyond Joy's decision quoted above; rulings made without a spec are provisional.

## Global Constraints

- Branch `refactor/huang-everywhere`, worktree `/Users/joymonteiro/github/climt/.worktrees/huang-everywhere`, based on `refactor/condensible-sympl` so that every feature branch picks it up when it merges. Task 3 also commits on `feature/ocean-ladder` (worktree `.worktrees/ocean-ladder`).
- Run as `PYTHONPATH=$PWD conda run -n climt-dev python …`. Never run `tests/test_hd209458b_reproduction.py`.
- `GridScaleCondensation` stays in climt. Its own files keep using it:
  - `climt/_components/grid_scale_condensation.py`, `climt/__init__.py`, `climt/_components/__init__.py`;
  - `docs/api/GridScaleCondensation.qmd`, `docs/api/index.qmd`, `docs/user-guide/grid_scale_condensation.qmd`;
  - `benchmarks/benchmark_grid_scale_condensation.py`;
  - its tests: `tests/test_components.py`, `tests/test_gsc_optimization.py`, `tests/test_initialization.py`, `tests/test_compile.py`, `tests/test_condensible_components.py`.

  `docs/user-guide/rain_earth_titan.qmd` also keeps it, because it lists every component that follows the condensible, and so does `HISTORY.rst`.
- Plots in the tour follow its existing style (log-pressure axes).
- `HISTORY.rst`, unreleased section: one "Changed" line: "Examples, scripts, benchmarks and the modelling tour condense with `HuangCondensation` (mixed-phase saturation) instead of `GridScaleCondensation`; the tour's moist equilibria were regenerated."
- flake8: `--max-line-length 150 --ignore E226,W504,W605,E203,W503,E704,E241`.

## Review Focus

1. Tour pages that quote a number measured with `GridScaleCondensation`. Every such number is re-measured or removed, never left stale. Task 4 lists the measurement scripts; check each quoted number against their new output.
2. The tour's relative-humidity tests: after the switch, "relative humidity 1" must still be exactly the threshold where `HuangCondensation` starts to condense. Task 4 makes `saturation_specific_humidity` call the component's own function, and the existing tests at `tests/test_modelling_tour.py:1721-1830` pin this.
3. Below 268.15 K, Huang's saturation includes ice, so the upper column condenses earlier than with Bolton. The re-measured page-12 numbers will move most aloft; the text must not claim liquid-only saturation anywhere.
4. Old AMIP output was made with Bolton. The `--condensation bolton` option stays, so those runs can be reproduced, and the script records the scheme in its output as it does now.

---

### Task 1: Huang saturation helpers

**Files:**
- Modify: `climt/_components/simcloud/condensation.py`
- Test: `tests/test_huang_q_sat.py`

**Interfaces:**
- Produces: `huang_condensation_params() -> CondensationParams`. It builds exactly what `HuangCondensation._update_constants` builds today, from SimCloud's `T_min`, `T_max` and `epsilon` and `get_condensible_constants()`. `_update_constants` then calls it.
- Produces: `huang_q_sat(T, p, params) -> np.ndarray`. It broadcasts T and p, loops over the flattened elements calling `_huang_q_sat_and_slope`, and returns q_sat with the broadcast shape. It is `jit_compile`d for the loop, with a plain-NumPy fallback when numba is absent, following the module's existing pattern.
- Both are imported by `soundings.py` (Task 4) and by the JAX plan's Task 7 (`CodronOcean`).

- [ ] **Step 1: Write the failing tests:**
  - `test_matches_scalar_function`: on a 5 × 4 grid of T in [150, 310] K and p in [10, 1.1e5] Pa, `huang_q_sat` equals `_huang_q_sat_and_slope(T, p, params)[0]` element by element, exactly.
  - `test_params_are_the_components`: `huang_condensation_params() == climt.HuangCondensation()._params`.
  - `test_follows_titan`: under `load_atmospheric_properties("titan")` (reset afterwards), the params have `is_water` False and `huang_q_sat(93.5, 1.467e5, params) > 0.01`.
- [ ] **Step 2: Run** `pytest tests/test_huang_q_sat.py -v`. Expected: FAIL (ImportError).
- [ ] **Step 3: Implement** both functions.
- [ ] **Step 4: Run** the new tests and `pytest tests/test_simcloud_components.py tests/test_condensible_components.py tests/test_sundqvist_condensation.py -q`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(condensation): Huang saturation helpers for other components`.

### Task 2: Examples, scripts, benchmarks and docs

**Files:**
- Modify: `examples/full_gcm_land_ocean_ice.py`. Swap the component at `:106` and fix the docstring at `:29` and `:40-42`: now every component of that model uses Huang except where the docstring names another.
- Modify: `scripts/experiments/codron_aquaplanet.py:147`.
- Modify: `benchmarks/benchmark_all_components.py`, `benchmarks/benchmark_numba_speedups.py` and `benchmarks/benchmark_numba_x_backend.py`. Benchmark `HuangCondensation` where they benchmark `GridScaleCondensation`. `benchmark_grid_scale_condensation.py` stays.
- Modify: `docs/user-guide/plug-and-play.qmd:25` and `docs/PLUG_AND_PLAY_ARCHITECTURE.md:23`. Name `HuangCondensation` as the condensation component (mixed-phase), and `GridScaleCondensation` as the liquid-only alternative.
- Modify: `docs/user-guide/grid_scale_condensation.qmd`. Add one sentence near the top: climt's examples and tour use `HuangCondensation`; this component computes saturation over liquid water only.

- [ ] **Step 1: Swap and edit** as listed.
- [ ] **Step 2: Check** that each changed Python file still compiles (`python -m py_compile`), and run each changed script with its shortest built-in option, if it has one: `--days`, `--steps` or `--help` for the argument parser. Benchmarks: run each once with its smallest size.
- [ ] **Step 3: Render** `quarto render docs/user-guide/plug-and-play.qmd docs/user-guide/grid_scale_condensation.qmd` from `docs/`. Expected: exit 0.
- [ ] **Step 4: Commit** `refactor: examples, scripts and benchmarks condense with HuangCondensation`.

### Task 3: AMIP runs default to Huang

`examples/simcloud_test/amip_runs.py` already offers `--condensation {bolton,huang}`, defaulting to `bolton`.

**Files:**
- Modify: `examples/simcloud_test/amip_runs.py`. Move the selection at about `:827-835` into a module function `condensation_component(clouds, condensation)`, which returns the component that `build_components` then wraps. In it and at about `:1386` (`condensation or 'bolton'`), the default becomes `'huang'`. Update the `--condensation` help text and the comment at `:828`. `bolton` stays a choice, for reproducing earlier runs.
- The same edit on `feature/ocean-ladder`, in `.worktrees/ocean-ladder/examples/simcloud_test/amip_runs.py`, which is a newer copy (about `:830`, `:1430`, `:1576`). Giri's frozen-atmosphere runs are configured there; Joy tells Giri.

- [ ] **Step 1: Write the failing test** `tests/test_amip_condensation_default.py`. Import the module from its path as the existing `tests` do for examples (use `importlib.util.spec_from_file_location`). Assert that `condensation_component('simcloud', None)` is a `HuangCondensation`, that `condensation_component('simcloud', 'bolton')` is a `GridScaleCondensation`, and that `condensation_component('sundqvist', None)` is a `SundqvistCondensation`.
- [ ] **Step 2: Run.** Expected: FAIL (no `condensation_component`).
- [ ] **Step 3: Edit** both copies; commit each on its own branch: `refactor(amip): HuangCondensation by default; bolton kept for old runs`.
- [ ] **Step 4: Run** the test on both branches. Expected: PASS.

### Task 4: The modelling tour

**Files:**
- Modify: `docs/modelling-tour/_tour/soundings.py:23-43`. `saturation_specific_humidity(T, p)` returns `huang_q_sat(T, p, huang_condensation_params())`, so that relative humidity 1 stays exactly `HuangCondensation`'s threshold. Rewrite its docstring to say so.
- **Ruling (made here):** `saturation_vapour_pressure` (Bolton, liquid) stays. It feeds the prescribed `lapse_rate_sounding` profiles of the earlier pages, which no condensation acts on, and a test pins it to known values. Its docstring gains one line saying it is not the condensation threshold.
- Modify: `docs/modelling-tour/_tour/stepping.py:16`, `:523-525`; `docs/modelling-tour/_tour/budgets.py:162`; `docs/modelling-tour/_data/README.md:69`. These are docstrings and table text.
- Modify: `docs/modelling-tour/09-moisture-and-buoyancy.qmd` (`:53`, `:72`, `:99`, `:351`, `:418`, `:454`, `:480`) and `docs/modelling-tour/12-moist-rce.qmd` (`:60`, `:103`, `:118`, `:412`, `:447`): the component, its import and the prose. Where the prose says saturation is over liquid water, say mixed-phase (Huang 2018). Cite it as the pages cite other papers. `references.bib` has no entry yet: add `huang2018simple` (Huang, J., 2018: A simple accurate formula for calculating saturation vapor pressure of water and ice. *J. Appl. Meteor. Climatol.*, 57, 1265–1272, doi:10.1175/JAMC-D-17-0334.1; DOI checked 20 Dec).
- Modify: `scripts/generate_tour_equilibria.py:149`; `scripts/experiments/tour_page9_measurements.py` (`:8`, `:62`, `:64`); `scripts/experiments/tour_page12_measurements.py` (`:32`, `:292`, `:398`); `scripts/experiments/tour_rce_measurements.py` (`:77`, `:300`).
- Modify: `tests/test_modelling_tour.py` at every `GridScaleCondensation` (`:1656`, `:1694`, `:1721`, `:1784`, `:1806`, `:1863`, `:1887`, `:2403`, `:2435`, `:2440`, `:2605`, `:2615`): the component and the comments. The assertions about relative humidity 1 stay as they are; they now test Huang.
- Regenerate: `docs/modelling-tour/_data/rce_moist_equilibrium.npz` and `rce_moist_2xco2_equilibrium.npz`. The dry state has no condensation and is not regenerated.

- [ ] **Step 1: Swap the tests first** (component and comments only). Run `pytest tests/test_modelling_tour.py -q -k "page9 or page12 or saturation or relative_humidity"`. Expected: the relative-humidity threshold tests FAIL, because `soundings` still uses Bolton and the component now uses Huang. This is the RED step.
- [ ] **Step 2: Change** `saturation_specific_humidity` and rerun the same selection. Expected: the threshold tests PASS. Tests that compare against the shipped equilibria may still fail; that is expected until Step 4.
- [ ] **Step 3: Swap** the tour helpers, pages and scripts as listed.
- [ ] **Step 4: Regenerate** in the background, logging to the ledger directory: `python scripts/generate_tour_equilibria.py --moist`, then `--moist-2xco2`. This takes hours at the 5-minute step; check the log's convergence gate line (`MOIST_GATE`) for each.
- [ ] **Step 5: Re-measure:** run `tour_page9_measurements.py`, `tour_page12_measurements.py` and `tour_rce_measurements.py` with their defaults. Replace every number pages 9 and 12 quote from them with the new value. If a sentence's claim no longer holds (for example a comparison that changes sign), rewrite the sentence, and ledger it as a `Ruling:`.
- [ ] **Step 6: Run** `pytest tests/test_modelling_tour.py -q` (all of it, including the residual test against the shipped equilibria) and `quarto render docs/modelling-tour/09-moisture-and-buoyancy.qmd docs/modelling-tour/12-moist-rce.qmd` from `docs/`. Expected: PASS and exit 0.
- [ ] **Step 7: Commit** in two commits: `refactor(tour): condense with HuangCondensation; relative humidity is Huang's`, then `data(tour): moist equilibria and page numbers regenerated with HuangCondensation` (the `.npz` files and the re-measured text).

### Finish

- [ ] No use remains outside the allowed list in Global Constraints. Run `git grep -n GridScaleCondensation -- ':!docs/superpowers'`. Expected: only the allowed files, plus `amip_runs.py`'s `bolton` choice.
- [ ] Full suite: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests -q --ignore=tests/test_hd209458b_reproduction.py > .superpowers/sdd/2026-12-20-huang-condensation-everywhere/suite.txt 2>&1`. Known environmental failures that are not yours:
  - cork_table_builder and linepyline validation (`numba_stats` is missing);
  - pure-wheel build (PyPA `build` is missing).
- [ ] flake8 on changed Python files. Then the ledger report: commits, `Ruling:` lines, and the old and new values of every re-measured tour number.
