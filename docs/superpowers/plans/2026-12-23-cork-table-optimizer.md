# CORK Table Optimizer Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Status:** waiting for Joy's approval. Nothing here is implemented except the feasibility scripts.

**Goal:** `python -m scripts.spectral optimize recipe.toml` takes a CORK recipe with any number of gases and reports the Pareto front of table layouts in accuracy against compute, with download size, each point as a recipe that `build` accepts.

**Architecture:** Bands exchange no radiation, so a layout's flux error is exactly the sum of its bands' errors. We compute the error of every candidate band (every interval between candidate edges, at every g-point count) once, from cached per-gas absorption, then search sums of those rows. Grid interpolation error is handled afterwards, by removing nodes from a built table.

**Tech Stack:** Python, numpy, the shared line-by-line engine (`scripts/spectral/data`), climt's CORK kernels, matplotlib, pytest.

**Spec:** the Design section below. It replaces `docs/superpowers/specs/2026-06-16-cork-table-optimizer-design.md` and its plan, and the section "The optimizer" of `docs/superpowers/specs/2026-12-10-cork-consolidated-design.md`.

---

# Design

## The idea

Write F_b for the net flux of band b on every interface. The error of a layout against line-by-line is

  error(layout) = Σ_b [F_b(correlated-k) − F_b(line-by-line)],

one vector over columns, gas states and interfaces. This is an identity: nothing couples the bands. Errors in heating rate and in forcing are differences of these fluxes, so they add up too. What does not add is the *size* of the error, because errors in different bands cancel.

- **Payoff.** 60 candidate cells give 1,830 candidate bands. That one table replaces every later evaluation, and the search takes seconds.
- **Null.** The prototype re-evaluated the whole layout for every merge and swap, and got stuck in local optima.

## What was measured

Scripts: `scripts/experiments/spectral/optimizer_feasibility*.py`. Logs: `debug_data/spectral/optimizer/` (local only, not in the repository; the layouts of `search.log` are also in `scripts/experiments/spectral/interval_table_check.py`). "Score" is the prototype's own (`kfit_screen.score`, W m⁻², lower is better), on its two columns with H₂O + CO₂.

| Question | Result | Kind |
|---|---|---|
| Do band errors add? | Sums reproduce the prototype's three final scores to 0.01 | identity, checked |
| Does a search on the sums find the optimum? | 10 bands × 4 g: checking all 2.04 million layouts gives 8.48; a beam of width 10 gives 8.48; the prototype gave 8.78 | tested |
| Can cancellation be ignored (plain dynamic programming on Σ\|error_b\|)? | No: 11.17 | tested |
| Do finer candidate edges help? | 52 cells instead of 26: at 48 g-points, 6.87 → 4.96 (4 g), 5.88 → 4.64 (split 2+1) | tested, in-sample |
| Do results on two columns carry over? | Partly. Error on two unseen columns is 1.0 to 1.9 times the error on the searched ones | tested |
| Does scaling a gas's cached absorption replace new line-by-line work? | Doubling CO₂: within 0.001 W m⁻². Doubling H₂O: within 0.09 in OLR and 0.18 at the surface, where the doubling itself is up to 23 and 46 | tested |

A preliminary front, with H₂O + CO₂ + O₃ + CH₄ and no N₂O. Searched on moist RCE and MLS, judged on a 300 K tropical and a cold dry column that the search never saw. Error is in units of the tolerance defined below (1 = at the tolerance), averaged over four groups, with heating not yet split at 100 hPa. Forcing is the worst group everywhere (1.1 to 2.7), so no layout here is within tolerance in every group:

| total g-points | one g for all bands | error, unseen | g chosen per band | error, unseen |
|---|---|---|---|---|
| 24 | 12 bands × 2 | 1.50 | 10 bands | 1.15 |
| 32 | 16 × 2 | 1.17 | 12 | 0.97 |
| 40 | 10 × (3+1) | 1.19 | 12 | 0.84 |
| 48 | 16 × 3 | 0.97 | 15 | 0.69 |
| 56 | 14 × 4 | 0.94 | 16 | 0.69 |

Swapping the searched and unseen pairs gives a smaller gain from choosing g per band: 1.28 → 1.04, 1.29 → 0.92, 1.00 → 0.97, 1.03 → 1.00 and 0.79 → 0.86. So the gain is real at small tables and unproven above about 40 g-points. Four columns cannot settle it.

## June's rules, re-tested at the exact layer state

- **"g-points are not a knob": false below about 6, true above.** With 26 bands, going from 2 to 4 g moves OLR from +1.8 / +1.0 W m⁻² (RCE / MLS) to +0.3 / −0.3. From 8 to 16 g it moves by 0.1.
- **"Too opaque means narrower bands": not reliable.** A 13-band layout has a larger Σ|OLR error by band| (4.7) than an 8-band one (2.6) at 8 g. Where the edges lie matters more than how many there are.
- **"Never split the window": not reproduced.** At 8 g, splitting 800–1250 cm⁻¹ into 3 or 5 bands changes OLR by 0.2 W m⁻² or less. Surface flux moves more (up to 0.7), in either direction.
- **Decoupled H₂O continuum: kept.** It is a recipe setting, not something to search.

None of these becomes a rule in the code. The interval table contains the answer for each case.

## Gases

A gas has one of three roles:

| Role | Meaning | Run time | Table size |
|---|---|---|---|
| **axis** | sorted together with the other axis gases at every node of its amount | none per g-point beyond the lookup (not measured) | × number of nodes (7–15) |
| **additive** | its own k(band, g, T, p), times its runtime amount, mixed with the main optical depth by random overlap | + 0.05 (Python path) or 0.20 + 0.027 g (numba, many columns) g-points per g-point, in the bands that store it | + bands × g × T × p; about 1/80 of the main array of the 40-g-point recipe |
| **background** | at a fixed amount, inside the main array | none | none |

**How a gas gets its role.**
1. A gas in `cork.composition` is background. The recipe's author decides that, because AGENTS.md treats gas amounts as state quantities. The optimizer never bakes in a gas by itself.
2. Every other gas is a runtime gas. The table format supports only the axis sets {}, {H₂O} and {H₂O, CO₂}. The optimizer runs once per axis set the recipe's gases allow, with the remaining runtime gases additive. If water vapour varies at runtime and the recipe includes its MT_CKD continuum, water must be an axis, so {} is left out: the self continuum grows as the square of the amount, and an additive gas, with one k per kg, cannot follow that. That is at most two runs with such water and one without water, however many gases there are; only water without its continuum allows all three.
3. `[optimize] axis_sets` can restrict them.

**Overlap within a band.** CORK's runtime mixes each additive gas into the band's main optical depth (continuum included) by random overlap, re-sorted and averaged back onto the g-points (`climt/_components/cork/optics/minor_gases.py`). The interval errors call that same function, once per quadrature, one gas at a time. The order of the gases matters, so there is one: that of the recipe's `[lines.GAS]` tables, in the errors, in the written recipe and so in the table.

Measured with 14 bands × 3 g and five gases (moist RCE / mid-latitude summer), correlated-k minus line-by-line at the exact state, net flux at the top:

| | W m⁻² |
|---|---|
| random overlap (the runtime) | +0.88 / +0.14 |
| added at the same g (this plan's first version) | +3.91 / +2.94 |

- Rejected: averaging the gas over each g-point of the H₂O + CO₂ ordering. It makes OLR 6 to 15 W m⁻² too low, because the average turns the gas's lines into a grey absorber.
- Rejected: storing the increment sort(main + gas) − sort(main) at one reference humidity. It replaces the CH₄ error by −0.6 to −1.4.

**What the runtime can hold.** It takes only O₃, CH₄ and N₂O as separate gases, in a table with or without an H₂O axis. Layouts that need another one (CO₂ without an axis) are still scored, but get no recipe, and `front.md` says why.

**Growth with the number of gases n.** Line-by-line work and cache size grow as n. Interval work grows as n (one sort per gas) times the number of gas states (1 + one or two per runtime gas). The search does not depend on n.

**Where an additive gas is stored.** Three additive gases stored in every band add 10 to 14 % to the run time on the Python path, and 66 % (2 g) to 127 % (8 g) with numba and many columns, where each gas sorts g × g sums at every point. So a gas is left out of a band when dropping it changes no flux in any column or state by more than 0.02 W m⁻².

## Compute

Measured with `CorkLongwaveRadiation` on 30 levels, 10 table shapes from 10 to 136 g-points:

| Path | ms per call | Fit error |
|---|---|---|
| Python loops (what Pyodide runs), 1 column | 1.58 + 0.079 · bands + 0.298 · g-points | 2 % |
| numba, 128 columns, 1 thread | 1.17 + 0.059 · bands + 0.610 · g-points | 1 % |
| numba, 1 column | 1.02 + 0.010 · bands + 0.0054 · g-points | <1 % |

Each additive gas in a band of g g-points adds (one and three gases, 10 and 20 bands, 2 to 8 g; `scripts/experiments/spectral/optimizer_gas_cost.py`, tables with and without the gases timed in turn, smallest of 100 to 200 repeats on a shared machine):

| Path | ms per gas and band | Error, gases alone | Error of the whole formula: 0, 1, 3 gases |
|---|---|---|---|
| Python path, 1 column | 0.0138 g | 38 % (of 0.4 to 6.5 ms) | 4.7, 5.3, 5.1 % |
| numba, 128 columns, 1 thread | 0.121 g + 0.0167 g² | 8 % (of 3 to 123 ms) | 4.6, 4.6, 6.3 % |

The last column is `cost.milliseconds` (both tables' terms together) against the measured calls of this second set, largest error; `optimizer_gas_cost.py --log` prints it from a saved output. The 2 % and 1 % of the first table hold only for the tables that fit was made on.

With numba a constant per g-point misses the gases' own time by up to 30 %, which is 15 % of the call.

Grid size does not change run time (an 8 times smaller grid: within 1 %). In a single column under numba, fixed overhead dominates, and layout hardly matters.

**Use a proxy.** The search uses total g-points, an integer. The front's compute axis is

  cost = Σ_b [ g_b · (1 + 0.046 · additive gases stored in b) + 0.27 ],

in g-points of the Python path, because the browser is where cost matters. The report adds predicted milliseconds, and wall time measured on the points that are built.

**A finding outside this plan:** with numba and many columns, ln-k interpolation in T and ln p doubles the call (25 against 13 ms). Storing ln k would remove most of the logarithms. Untested.

## Accuracy

**Benchmarks (Joy, 23 Dec 2026).** On every planet, error means CORK minus line-by-line, on the same columns and with the same gases. On Earth there is a second benchmark: RRTMG.

Each error is divided by its tolerance, the floors of the consolidated design, which are the same on every planet:

- flux up at the top, and flux down at the surface: 1 W m⁻²;
- forcing of each runtime gas, at the top and the surface: 0.1 W m⁻², or 3 % of the line-by-line forcing if that is larger (removing ozone changes OLR by 3–7 W m⁻²);
- heating rate, below and above 100 hPa separately: 0.1 K/day. On other planets the split is at the coldest level;
- net flux under each overcast cloud, at the top and the surface: 1 W m⁻² (`cloudy_flux_W_m2`). Only if the recipe has clouds.

A recipe can replace them.

**RRTMG on Earth.** RRTMG is run clear-sky on the same columns, gas amounts and gas states, and its difference from line-by-line goes through the same groups. A scheme without fluxes for the clouds is compared over the other groups. It appears on the front as a horizontal line, except when the recipe has clouds and the scheme has no fluxes for them: its mean is then over other groups than the curves', so the figure leaves it out. Each layout is marked by whether it is closer to line-by-line than RRTMG is, group by group. The report also gives CORK minus RRTMG directly. The search never uses RRTMG, and the tolerances do not depend on it: this replaces the consolidated bar max(2 × RRTMG's own error, floor). RRTMG minus line-by-line is not purely RRTMG's fitting error. It also contains its older line data and continuum and its own diffusivity angle, so the report calls it a difference.

- **The number on the front** is the mean, over the groups (top, surface, forcing, heating below, heating above and, with clouds in the recipe, clouds), of the RMS ratio over columns. The report lists each group and marks a point "within tolerance" only if all of them are at most 1.
- **The searched objective** adds 0.25 × the sum over bands of the same ratio for each band alone (flux, forcing, heating and, with clouds in the recipe, the flux under them). This charges for cancellation between bands. Without it, layouts did worse on unseen columns in 5 of 10 cases, better in 3 and the same in 2: weak evidence, kept because it also makes per-band diagnostics meaningful.
- **Two objectives, not more.** Size is reported, not optimized: at fixed grid and roles it is proportional to total g-points. It becomes independent only between axis sets, so each axis set gets its own curve.

## Profiles

A profile is a one-column climt state saved as `.npz` under climt's registry names, plus gravity and heat capacity. Any planet supplies its own the same way.

- **Earth:** 24 columns from the saved AMIP states (`debug_data/ocean_ladder/huang_4yr/states`), ordered by column water and dealt alternately to search and held-out; moist RCE, MLS and the RCEMIP 300 K sounding join the search set. Nothing is downloaded. RFMIP profiles can be added later as files.
- **Held-out columns never influence the search.** The report prints both errors, and warns when the held-out error exceeds 1.5 times the searched one.
- **Overcast clouds** are extra states of each column if the recipe lists them (`[[optimize.clouds]]`): the base gas amounts plus the cloud. The sixth group is the error of the net flux under the cloud, which is what a model uses. Cloudy minus clear was tried first and dropped: a thick cloud hides gas, and the difference then counts that gas's clear-sky error a second time. For Earth the clouds are the three overcast cases of `kfit_clouds.py`, written by `optimizer_cloud_spectra.py`.

## Candidate edges

The recipe can list them. Otherwise: start from 400 blocks holding equal shares of the source flux (Planck at the profiles' mean surface temperature, or the stellar spectrum), and merge the neighbours whose merger costs least until 60 cells are left. That this matches hand-picked edges is a conjecture. Its test, on Earth: at equal g-points, the automatic cells must score no worse than the prototype's 26.

## Layout error and grid error

- **Layout error** (which bands, which g) is evaluated at each layer's exact state. It sets run time.
- **Grid error** (T, p and amount nodes) sets size, not run time. Coarser grids are subsets of a fine grid's nodes, so one table built on a fine grid can be thinned by dropping nodes: remove the node that costs least, repeat, and report error against megabytes. No new line-by-line work.
- The thinned grid from one mid-front layout is then used for all layouts. That it carries over is a conjecture, checked on every point that is built.

## Search

Left to right over the edges, keep the 500 best partial layouts at each (edge, total g-points) instead of one; then try moving single edges and trading g-points between two bands. With g chosen per band, width 500 plus swaps is within 4 % of width 2000 on the searched objective, in 10 s. With one g for all bands it has converged. The run repeats the search at twice the width and reports the change. With g chosen per band that would need about 10 GB, so there the repeat is at half the width, a weaker check: it shows only that halving changes little (Joy, 23 Dec 2026: twice for one g, which is what recipes are written for; half for g per band).

Alternatives considered: greedy merging and swaps (3 % worse at best, much slower, no front); exhaustive search (feasible only for one g at one band count); integer programming (exact, but a new dependency for a few percent).

## g-points per band

Today a table has one g count. Letting it vary needs a small change to the builder and runtime: the array stays rectangular, a new integer variable `gpoints_in_band` says how many g-points of each band are used, and loops stop there. JAX needs fixed shapes, so it would gain nothing. The optimizer computes both fronts from the start. Only the "one g" front is written as recipes until Joy approves that change (last task).

## Shortwave

The identity holds with scattering too: each g-point of each band is solved alone. Three things differ, and the interfaces allow for them from the start: the source is the stellar flux, states include solar zenith angle and surface albedo, and Rayleigh scattering is a band value from `build_rayleigh_per_band`. Absorption comes from one function per gas, so ultraviolet cross-sections enter there.

## Run time of a full search

Measured: 24 s per column for 351 intervals, 8 quadratures, 4 gas states and 4 overlap rules, in one process. Line-by-line work: 7–9 s per gas and column of 30 layers on 2 threads.

Extrapolated for Earth longwave (27 columns, 5 gases, 7 states, 60 cells):
- absorption, once: about 20 minutes;
- intervals: about 10 minutes per axis set on 4 processes;
- search: under a minute.

The shortwave has about 15 times more wavenumbers, so 1–3 hours per axis set.

---

## Global Constraints

- Use the `climt-dev` environment with `PYTHONPATH=$PWD`. Run line-by-line work and builds one at a time under `nice` with `NUMBA_NUM_THREADS=6` or fewer; at most 4 interval processes.
- Never call linepyline's `heavy_lifting` kernels. Never run `tests/test_hd209458b_reproduction.py`.
- No gas, planet or band edge is named in `scripts/spectral/optimize/`, except the axis sets the table format supports (`SUPPORTED_AXIS_SETS`) and the MT_CKD continuum, which is H₂O's.
- State names are climt's registry names. Gas amounts are state quantities.
- Plain functions and dataclasses. No plug-in layer, base class or registry.
- The k(g) rule, the Planck integral, the Rayleigh coefficient and the two-stream each have one implementation: the builder's or climt's kernel. The optimizer calls it.
- Do not replace a shipped table. Do not edit `kfit_screen.py` or the branch `claude/earth-cork-kfit-a8856a`.
- Plain words for tasks, runs and variants, never codes.

**Order against the table session.** Tasks 1–6 need nothing from it. Task 7 writes recipe keys for additive gases, and takes their names from whatever that session has merged. Tasks 9 and 10 need its builder and runtime for additive gases.

## Review Focus

- **A gas that does not absorb in some or all of the range** (no lines, κ = 0): zero error contribution and no storage, not a division by zero or a logarithm of zero.
- **A layer with no water** (q = 10⁻⁷³ in the RCE column): finite results.
- **Candidate edges closer than the wavenumber step, or not on it:** each wavenumber belongs to exactly one cell, and the search bins as the builder does (the builder's grid differs from lo + i·dν by 10⁻¹², which moves samples across an edge).
- **A stale absorption cache** (changed cut-off, line file, profile or dν): recomputed, never reused silently.
- **A cost no layout can reach** (fewer g-points than the smallest quadrature allows, or `fixed_edges_cm1` that force more bands): left out of the front, with an error only when nothing is left.

Tests for these are in Tasks 2, 2, 3, 2 and 5.

## File structure

| File | Holds |
|---|---|
| `scripts/spectral/optimize/__init__.py` | `optimize(recipe_path, out_dir, jobs)`: runs the steps |
| `scripts/spectral/optimize/settings.py` | `OptimizeSettings`: the `[optimize]` section |
| `scripts/spectral/optimize/profiles.py` | reading profiles; gas states |
| `scripts/spectral/optimize/absorption.py` | per-gas absorption of each layer, cached |
| `scripts/spectral/optimize/intervals.py` | line-by-line reference; interval error table |
| `scripts/spectral/optimize/objective.py` | tolerances, groups, ratio, penalty |
| `scripts/spectral/optimize/search.py` | beam, swaps, Pareto filter |
| `scripts/spectral/optimize/cost.py` | compute and size |
| `scripts/spectral/optimize/cells.py` | automatic candidate edges |
| `scripts/spectral/optimize/report.py` | recipes, CSV, markdown, figure |
| `scripts/spectral/optimize/thin_grid.py` | node removal on a built table |
| `tests/spectral/optimize/` | one test file per module |

---

### Task 1: Settings, profiles and one shared k(g) rule

**Files:**
- Create: `scripts/spectral/optimize/{__init__,settings,profiles}.py`, `tests/spectral/optimize/{__init__,test_settings,test_profiles}.py`
- Modify: `scripts/spectral/recipe.py` (`TOP_KEYS` gains `"optimize"`; `check_shared` refuses it when `format = "socrates"`), `scripts/spectral/cork/k_distribution.py`, `scripts/spectral/cork/planck_fraction.py`
- Test: `tests/spectral/cork/test_k_distribution.py`

**Interfaces:**
- Produces:
  - `OptimizeSettings.from_recipe(recipe: CorkRecipe) -> OptimizeSettings`, a frozen dataclass: `profiles_search: list[Path]`, `profiles_held_out: list[Path]`, `runtime_gases: tuple[str, ...]`, `axis_sets: list[tuple[str, ...]]`, `perturbations: dict[str, tuple[float, ...]]`, `quadratures: list[tuple[int, tuple[float, int] | None]]`, `candidate_edges_cm1: np.ndarray | None`, `fixed_edges_cm1: tuple[float, ...]`, `n_cells: int`, `max_gpoints: int`, `beam_width: int`, `cancellation_weight: float`, `tolerances: dict[str, float]`, `drop_gas_below_W_m2: float`
  - `SUPPORTED_AXIS_SETS = ((), ("H2O",), ("H2O", "CO2"))` in `settings.py`
  - `Profile` dataclass (`name, p_mid, p_int, T_mid, T_surface, vmr: dict[str, np.ndarray], gravity, heat_capacity, zenith_angle: float | None, surface_albedo: float | None`), top of the atmosphere first; `load_profile(path) -> Profile`; `save_profile(path, state, gravity, heat_capacity)` from a one-column climt state
  - `gas_states(settings) -> dict[str, dict[str, float]]`: `{"base": {}, "2 x CO2": {"CO2": 2.0}, ...}`, multipliers of the profile's amounts
  - `k_at_nodes(k_sorted: np.ndarray, g_nodes: np.ndarray) -> np.ndarray` in `k_distribution.py`, (..., n) → (..., ng), used by `kappa_to_k_coeffs`
  - `planck_flux(nu_cm1, T) -> np.ndarray` in `planck_fraction.py`: π B_ν, W m⁻² per cm⁻¹, public, used by `_band_planck_fraction`

`[optimize]` defaults: `quadratures = [2, 3, 4, 5, 6, 8, [3, 0.9, 2], [4, 0.9, 3]]` (an integer is Gauss–Legendre; `[ngpt, g_s, n_low]` is `cork.g_split`), `n_cells = 60`, `max_gpoints = 160`, `beam_width = 500`, `cancellation_weight = 0.25`, `drop_gas_below_W_m2 = 0.02`, `perturbations = [2.0]` for each runtime gas, `tolerances = {flux_W_m2 = 1.0, forcing_W_m2 = 0.1, forcing_fraction = 0.03, heating_K_day = 0.1}`. Runtime gases are `[lines.*]` minus `cork.composition`.

- [ ] **Step 1: Write the failing tests**

```python
def test_roles_come_from_the_recipe(earth5_recipe):       # H2O, CO2 axes; O3, CH4, N2O runtime
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert s.runtime_gases == ("H2O", "CO2", "O3", "CH4", "N2O")
    assert s.axis_sets == [("H2O",), ("H2O", "CO2")]

def test_no_water_no_axis(titan_recipe):                  # CH4 runtime, N2 background
    s = OptimizeSettings.from_recipe(titan_recipe)
    assert s.runtime_gases == ("CH4",)
    assert s.axis_sets == [()]

def test_composition_gas_is_never_perturbed(titan_recipe_ch4_in_composition):
    assert OptimizeSettings.from_recipe(titan_recipe_ch4_in_composition).runtime_gases == ()

def test_unsupported_axis_set_names_the_supported_ones(earth5_recipe):
    earth5_recipe.raw["optimize"]["axis_sets"] = [["O3"]]
    with pytest.raises(ValueError, match="H2O, CO2"):
        OptimizeSettings.from_recipe(earth5_recipe)

def test_profile_round_trip_and_order(tmp_path, one_column_state):   # state is surface first
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    p = load_profile(tmp_path / "a.npz")
    assert np.all(np.diff(p.p_mid) > 0) and p.p_int.size == p.p_mid.size + 1
    q = one_column_state["specific_humidity"].values.ravel()[::-1]
    np.testing.assert_allclose(p.vmr["H2O"], q / (q + (1 - q) * 18.015 / 28.97))

def test_missing_gas_in_profile_is_an_error(tmp_path): ...   # match="mole_fraction_of_ozone_in_air"

def test_k_at_nodes_is_the_builder_rule():
    k = np.sort(np.random.default_rng(0).lognormal(size=(3, 500)), axis=-1)
    g, _ = g_quadrature(4)
    want = [np.interp(g, (np.arange(500) + 0.5) / 500, row) for row in k]
    np.testing.assert_allclose(k_at_nodes(k, g), want, rtol=1e-13)
```

- [ ] **Step 2: Run them, see them fail.** `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q tests/spectral/optimize tests/spectral/cork/test_k_distribution.py`. Expected: import errors.
- [ ] **Step 3: Implement.** `build` accepts a recipe with `[optimize]` and ignores the section. `kappa_to_k_coeffs` must give bit-identical output: save one table's `k_coefficients` before the edit and compare.
- [ ] **Step 4: Run `tests/spectral`; all pass.**
- [ ] **Step 5: Commit** `feat(spectral): optimizer settings and profiles; one k(g) rule`.

### Task 2: Per-gas absorption, cached

**Files:** Create `scripts/spectral/optimize/absorption.py`, `tests/spectral/optimize/test_absorption.py`.

**Interfaces:**
- Consumes: `Profile`, `cork.build.{resolve_data, line_settings, nu_grid}`, `data.lines`, `data.lbl.absorption`, `data.continua`, `cork.cia.cia_kappa_on_grid`, `data.kappa.mass_fractions`.
- Produces: `Absorption` dataclass: `nu (nnu,)`, `gas: dict[str, np.ndarray]` (nlay, nnu) float32 in m² per kg of the total gas at the profile's own amount, `background (nlay, nnu)` (composition gases and CIA), `air_mass (nlay,)` kg m⁻²; methods `h2o_continuum(multiplier: float) -> np.ndarray` (computed, not scaled, because the self part is quadratic) and `total(multipliers: dict[str, float]) -> np.ndarray`. `load_absorption(recipe, profile, cache_dir) -> Absorption`.

Approximation, stated in the module docstring with the measured size from the design table: a multiplied gas keeps its line widths and the other gases' mass fractions. The cache file name carries a sha256 over the profile arrays, dν, range, each gas's `LineSettings` with its pinned line-file sha256, the MT_CKD and CIA sha256, and `ENGINE_VERSION = 1`. Default directory: `spectral_build/optimize_cache/`.

- [ ] **Step 1: Write the failing tests** (a 3-layer profile over 600–700 cm⁻¹ with the synthetic line lists of `tests/spectral/data/test_kappa.py`; no network)

```python
def test_sum_matches_kappa_grid(profile3, recipe3):
    # base state, layer by layer, against kappa_grid on a 1 x 1 grid
    np.testing.assert_allclose(ab.total({})[i], kappa_grid(**kw_layer_i).ravel(), rtol=2e-6)

def test_continuum_is_not_scaled_linearly(ab): 
    assert ab.h2o_continuum(2.0).max() > 2.05 * ab.h2o_continuum(1.0).max()

def test_dry_layer_and_lineless_gas_are_zero_and_finite(profile_dry_top, recipe_with_lineless_gas):
    assert np.all(np.isfinite(ab.total({}))) and np.all(ab.gas["O2"] == 0)

def test_cache_reused_then_invalidated(tmp_path, monkeypatch):
    # second call computes nothing; changing the cut-off, dnu or one temperature recomputes
    assert calls == [1, 1, 2, 3, 4]
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass.**
- [ ] **Step 5: Commit** `feat(spectral): cached per-gas absorption on profiles`.

### Task 3: Interval error table

**Files:** Create `scripts/spectral/optimize/intervals.py`, `tests/spectral/optimize/test_intervals.py`.

**Interfaces:**
- Consumes: `Absorption`, `Profile`, `OptimizeSettings`, `k_at_nodes`, `planck_flux`, `climt._components.cork.lw.kernels.lw_transport`.
- Produces:
  - `net_flux(tau, source, surface_source) -> np.ndarray`: (nlay+1, m) for m independent spectral points, by calling `lw_transport` with m bands of one g-point (it is surface first; flip)
  - `cell_slices(nu, edges_cm1) -> np.ndarray` of start indices, using the builder's `nu >= lo` and `nu < hi`
  - `IntervalTable` dataclass: `edges_cm1 (n+1,)`, `error (n, n+1, nquad, ncol, nstate, nlay+1)` W m⁻² (NaN where j ≤ i), `lbl (ncol, nstate, nlay+1)`, `stored (n, n+1, nadditive)` bool, `states: list[str]`
  - `interval_errors(profiles, absorptions, settings, axis_set, edges_cm1, jobs) -> IntervalTable`, one process per column
  - `layout_error(table, layout) -> np.ndarray`, with `Layout = tuple[tuple[int, int, int], ...]` of (first cell, end cell, quadrature)

In each interval: sort the sum of axis gases and background; sort each additive gas alone; k(g) = main + Σ multiplier × gas at the same g; add the band-mean H₂O continuum when the recipe decouples it, and otherwise put it in the sorted sum. An additive gas is marked not stored, and left out of k, when dropping it moves no interface flux of any search column or state by more than `drop_gas_below_W_m2`. Sort each cell once and merge the sorted cells (`np.sort(kind="stable")` on the concatenation) instead of sorting every interval from scratch.

- [ ] **Step 1: Write the failing tests** (synthetic absorption: 4 layers, 400 wavenumbers, seeded lognormal lines)

```python
def test_layout_error_is_the_sum_of_its_bands(tab, direct):
    # direct() solves a 5-band layout in one go with lw_transport, independent of the table
    np.testing.assert_allclose(layout_error(tab, LAYOUT5), direct(LAYOUT5) - direct_lbl(), atol=1e-9)

def test_grey_band_has_no_error():        # kappa constant in nu in each layer, flat source
    assert np.nanmax(np.abs(tab.error)) < 1e-9

def test_additive_equals_axis_when_gases_absorb_in_step():    # gas B = 0.3 x gas A at every nu
    np.testing.assert_allclose(tab_additive.error, tab_axis.error, atol=1e-9)

def test_gas_absent_from_interval_is_not_stored_there(): 
    assert not tab.stored[0, 1, 0] and tab.stored[2, 3, 0]

def test_every_wavenumber_in_one_cell_and_binned_as_the_builder():
    nu = nu_grid(10.0, 3250.0, 0.1)
    s = cell_slices(nu, [10.0, 600.0, 667.0, 3250.0])
    for a, b, lo, hi in zip(s[:-1], s[1:], EDGES[:-1], EDGES[1:]):
        assert np.array_equal(np.flatnonzero((nu >= lo) & (nu < hi)), np.arange(a, b))

def test_empty_cell_is_an_error():        # edges 0.01 apart on a 0.1 grid; match="no wavenumber"
def test_same_table_on_one_and_two_processes(): ...    # bitwise equal
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass.**
- [ ] **Step 5: Check against the prototype.** With its two columns, 26 cells and H₂O + CO₂, the three layouts listed in `debug_data/spectral/optimizer/search.log` must score 8.78, 7.77 and 8.28 within 0.05 (the Planck constants differ slightly). Record the numbers in the commit message.
- [ ] **Step 6: Commit** `feat(spectral): error of every candidate band`.

### Task 4: Accuracy

**Files:** Create `scripts/spectral/optimize/objective.py`, `tests/spectral/optimize/test_objective.py`.

**Interfaces:**
- Produces: `GROUPS = ("top", "surface", "forcing", "heating below", "heating above")`; `scaled_errors(error, lbl, profiles, settings) -> tuple[np.ndarray, dict[str, slice]]`, which maps (..., ncol, nstate, nlay+1) to (..., ncol, ncomponent), linear in `error`; `group_ratios(v, slices) -> dict[str, np.ndarray]` (RMS over columns and components); `mean_ratio(v, slices) -> np.ndarray`.

Heating is averaged into at most 4 mass-weighted layer groups on each side of the split and leaves out the top layer. The split is 100 hPa, or the coldest level when the surface pressure is outside 500–1500 hPa.

- [ ] **Step 1: Write the failing tests**

```python
def test_one_watt_at_the_top_is_ratio_one():      # +1 W m-2 in upward flux at the top, all states
    assert group_ratios(v, s)["top"] == pytest.approx(1.0)
    assert group_ratios(v, s)["forcing"] == pytest.approx(0.0)

def test_forcing_tolerance_is_relative_for_large_forcings():   # lbl forcing 7 W m-2, error 0.21
    assert forcing_ratio == pytest.approx(1.0)

def test_scaled_errors_are_linear():
    np.testing.assert_allclose(f(a + b), f(a) + f(b), atol=1e-12)

def test_missing_forcing_group_is_left_out_of_the_mean():      # recipe with no runtime gas
    assert np.isfinite(mean_ratio(v, s))
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass. Step 5: Commit** `feat(spectral): layout error in units of its tolerance`.

### Task 5: Search and front

**Files:** Create `scripts/spectral/optimize/{search,cost}.py`, `tests/spectral/optimize/{test_search,test_cost}.py`.

**Interfaces:**
- Consumes: scaled errors of every interval, `v (n, n+1, nquad, ncol, ncomponent)`; `Layout`.
- Produces:
  - `beam_search(v, slices, gpoints: list[int], max_gpoints, width, cancellation_weight, required_edges=(), keep=20) -> dict[int, list[Layout]]`, by total g-points
  - `polish(layout, v, slices, gpoints, cancellation_weight, required_edges=(), one_g=False) -> Layout`
  - `search_front(v, slices, settings, per_band_g: bool) -> dict[int, list[Layout]]`; with `per_band_g=False` it runs one quadrature at a time and merges
  - `pareto(points: list[tuple[float, float]]) -> list[int]`: indices of non-dominated (cost, error), by cost
  - `compute_cost(layout, gpoints, stored) -> float` with `BAND_COST = 0.27`, `ADDITIVE_GAS_COST = 0.046`; `milliseconds(layout, gpoints, stored, path: "python" | "numba") -> float`; `table_megabytes(recipe, layout, gpoints, stored, axis_set) -> float` (float32, uncompressed)

Working algorithm: `beam4` and `polish` in `optimizer_feasibility.py`. Keep partial sums, not layouts, in the arrays.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("seed", range(5))
def test_beam_finds_the_exhaustive_optimum(seed):     # 9 cells, 3 quadratures, random signed errors
    for g, layouts in beam_search(v, s, [2, 3, 4], 24, width=2000, cancellation_weight=0.25).items():
        assert objective(layouts[0]) == pytest.approx(exhaustive[g], rel=1e-12)

def test_planted_edges_are_recovered():
    # absorption is grey inside [0, 3), [3, 7), [7, 10) and differs between them:
    # the cheapest zero-error layout is exactly those three bands
    assert [(i, j) for i, j, _ in best] == [(0, 3), (3, 7), (7, 10)]

def test_cancelling_layout_loses_to_honest_one_with_the_penalty(): ...
def test_required_edges_are_kept():                    # every layout has the edge
def test_unreachable_cost_is_absent():                 # max_gpoints=3, gpoints=[2]: only key 2
def test_nothing_reachable_is_an_error():              # required edges need 4 bands x 2 g > max 6
def test_pareto(): assert pareto([(1, 5), (2, 5), (2, 3), (3, 4), (4, 1)]) == [0, 2, 4]
def test_cost_counts_a_gas_only_where_stored(): 
    assert compute_cost(two_bands_of_4, [4], stored_in_one) == pytest.approx(8 + 2 * 0.27 + 4 * 0.046)
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass.**
- [ ] **Step 5: Check** that the 26-cell, 10-band, 4-g case gives 8.48 under the prototype's score.
- [ ] **Step 6: Commit** `feat(spectral): search for the front of layouts`.

### Task 6: Automatic candidate edges

**Files:** Create `scripts/spectral/optimize/cells.py`, `tests/spectral/optimize/test_cells.py`.

**Interfaces:** `candidate_edges(profiles, absorptions, settings, axis_set, outer=(lo, hi)) -> np.ndarray` of `n_cells + 1` edges on the wavenumber grid, containing `fixed_edges_cm1`. It uses 8 Gauss–Legendre g-points, and `interval_errors` restricted to neighbouring blocks.

- [ ] **Step 1: Write the failing tests**

```python
def test_edges_fall_on_planted_boundaries():     # grey blocks changing at 200, 450, 700
    assert {200.0, 450.0, 700.0} <= set(candidate_edges(..., n_cells=6))
def test_fixed_edges_survive(): ...
def test_fewer_blocks_than_cells_returns_the_blocks(): ...
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass.**
- [ ] **Step 5: Test the conjecture.** Earth, H₂O + CO₂, the prototype's columns and score: automatic edges with 26 cells against the prototype's 26, at 24, 36, 48 and 60 g-points. If the automatic ones are worse by more than 5 % at any of them, use the union of the automatic edges and the recipe's own `edges_cm1`, and say so in the docstring.
- [ ] **Step 6: Commit** `feat(spectral): candidate edges from the absorption itself`, with the four pairs of scores in the message.

### Task 7: Command, recipes and report

**Files:** Create `scripts/spectral/optimize/report.py`, `tests/spectral/optimize/{test_report,test_command}.py`. Modify `scripts/spectral/__main__.py`, `scripts/spectral/optimize/__init__.py`, `scripts/spectral/README.md`, `docs/radiative-transfer/table-generation.qmd`, `HISTORY.rst`.

**Interfaces:**
- `python -m scripts.spectral optimize RECIPE.toml [--out DIR] [--jobs 4]`; default `DIR` is `./spectral_build/<stem>_front/`.
- `[optimize] reference_scheme` (optional, a path; Task 1 reads it into `OptimizeSettings.reference_scheme: Path | None`): an `.npz` of another scheme's net fluxes, `net_flux (ncol, nstate, nlay+1)` with `profile` and `state` names and a `label`. The report scores it like a layout, against line-by-line. The optimizer does not know which scheme it is.
- `write_recipe(base: CorkRecipe, layout, edges_cm1, quadrature, axis_set, stored, path) -> None`: the base recipe without `[optimize]`, with new `bands.edges_cm1`, `cork.ngpt`, `cork.g_split`, the axes and the additive gases (key names from the table session's merged recipe format).
- `DIR` holds `front.csv`, `front.md`, `front.png`, `interval_table_<axis set>.npz` and `recipes/<name>_<cost>.toml`.

`front.csv` columns: axis set, one g or per band, bands, total g-points, cost, predicted ms (Python, numba), MB, error on searched columns, error on held-out columns, the six group ratios (held-out; blank for a group the columns do not have), within tolerance, edges, g per band, gases stored per band, recipe path. At most 12 recipes per axis set, evenly spaced in log cost along the front.

The figure: error (log) against cost, one colour per axis set; filled markers for searched columns, open for held-out; a line at 1; on Earth a second line at RRTMG's own ratio; megabytes written beside each recipe point. Follow the `dataviz` skill.

- [ ] **Step 1: Write the failing tests**

```python
def test_every_recipe_loads_and_drops_the_optimize_section(front_dir): 
    for p in (front_dir / "recipes").glob("*.toml"):
        r = load(str(p)); assert "optimize" not in r.raw
        assert r.ngpt * r.n_band == row(p)["total g-points"]
def test_front_is_non_dominated(front_dir): ...
def test_held_out_columns_do_not_change_the_layouts(tmp_path): ...   # two runs, different held-out sets
def test_reference_scheme_equal_to_lbl_scores_zero(tmp_path): ...
def test_reference_scheme_does_not_change_the_front(tmp_path): ...
def test_reference_scheme_missing_a_profile_is_an_error(tmp_path): ...   # match=the profile's name
def test_warning_when_held_out_is_much_worse(): ...                   # match="more search profiles"
def test_command_on_the_synthetic_recipe_with_a_three_gas_and_a_one_gas_mixture(tmp_path): ...
```

- [ ] **Step 2: Run, fail. Step 3: Implement.** If the table session's additive-gas keys are not merged, raise `NotImplementedError` naming the gas when writing such a recipe, and still write `front.csv`.
- [ ] **Step 4: Run `tests/spectral`; all pass. Step 5: Commit** `feat(spectral): optimize command`.

### Added 23 Dec 2026: separate gases, mixed and written as CORK does (done)

CORK combines O₃, CH₄ and N₂O with the main gases by random overlap. The error table, the recipes and the cost model follow it (section "Gases").

### Added 23 Dec 2026: overcast clouds in the score

**Why.** Overcast clouds change which layout is best, and a clear-sky score cannot see it. CORK gives a cloud one
band-mean optical depth at every g-point; the error depends on how the band's gas and cloud absorption vary together.

**Files:** modify `scripts/spectral/optimize/{settings,profiles,intervals,cells,objective,run,report,recipes}.py` as
needed, their tests, `scripts/spectral/README.md`, `docs/radiative-transfer/table-generation.qmd`, `HISTORY.rst`, and
the plan's "Accuracy" section.

**Requirements**
1. `[[optimize.clouds]]` entries: `name`, and `layers = [{spectrum = "file.npz", p_top_Pa, p_bottom_Pa,
   water_path_kg_m2}, ...]`. Overcast only: no fraction key. Default: none, and then every result is bit-identical to
   before. The optimizer names no cloud, phase or data source; the spectrum file holds wavenumber and mass absorption
   coefficient (m2 kg-1), plus whatever the band average needs. A cloud that covers no layer of a column is an error
   naming both.
2. Each cloud adds one state: the base gas amounts plus the cloud. The water path is spread over the layers between
   the two pressures by mass, as in `scripts/experiments/spectral/kfit_clouds.py`.
   Line-by-line: the spectral optical depth is added at each wavenumber. Correlated-k: the band mean is added to every
   g-point after the gases are mixed, as the runtime does.
3. The band mean is the one CorkCloudOptics would hold: reuse `band_average` of `scripts/cork_cloud_optics/build_table.py`
   (its weighting included); no second implementation. If it must move to be importable, move it and leave
   `build_table.py` calling it, with its tables unchanged.
4. Score: a sixth group `clouds`: for each cloud, the error of the cloudy net flux at the top and at the surface, over a
   new tolerance `cloudy_flux_W_m2`, default 1.0, settable in `[optimize.tolerances]` like the others. (Amended 23 Dec
   2026. It was cloudy minus clear, which counts the clear-sky error of the hidden gas a second time.)
   The clear-sky groups keep their definition; clouds never enter the forcing group.
5. Everything downstream follows: cancellation charge, candidate edges, held-out scores, front.csv (a column for the
   group), front.md, figure. A cloud state does not decide which gases are stored in a band.
6. A reference scheme lists its states by name. A scheme without the cloud states is still accepted: its cloud group
   is blank and its mean is over the groups it has, compared with layouts over the same groups. Say so in front.md.
7. `scripts/experiments/spectral/optimizer_cloud_spectra.py` writes the spectra and the three overcast cases of
   `kfit_clouds.py` (low liquid, thin cirrus, deep overcast) from SOCRATES 25.11's data, reusing its readers. Do not
   edit `kfit_screen.py`. Files go to `spectral_build/`, not into git.
8. Report the added time and memory per real column with three clouds.

**Tests (first, see them fail):** no clouds gives bit-identical errors and scores; a cloud grey in wavenumber over a
grey gas has zero error; a cloudy interval error equals a direct two-stream calculation; additivity over bands holds;
the tolerance scales the group linearly; a scheme without cloud states; a cloud outside the column. On one real column,
the cloudy-flux and cloud-effect errors of one layout agree with `kfit_clouds.py screen` (explain any difference, such as gases).

### Added 23 Dec 2026: separate gases in tables without a water axis

**Why.** Titan's CH4 varies at runtime and its table has no H2O axis. The runtime and builder refuse that today.

**Requirements**
1. `cork.minor_gases` works in a recipe without `h2o_vmr_grid`, in the builder and in the numpy, numba and JAX paths of
   `CorkLongwaveRadiation`, for tables with a pre-mixed background. The background gas may absorb nothing (its k is
   zero or CIA only): the result is then finite and equals the separate gas alone.
2. The gases stay O3, CH4 and N2O unless Titan needs another; the list has one home.
3. The mass of a separate gas uses the planet's dry-air molar mass, not Earth's, wherever the component can know it.
   Check `minor_gases.mass_ratio` (it uses MOLAR_MASS_DRY_AIR) and how CORK treats H2O and CO2 off Earth; follow that
   way. Earth results stay bit-identical.
4. The optimizer writes recipes for such layouts (it refuses them now) and predicts their flux.
5. A recipe or table with H2O axes behaves exactly as before.

**Tests first:** built table through the component against the optimizer's prediction on grid nodes, no H2O in the state;
numpy = numba = JAX to 1e-12; the state does not ask for humidity it does not use; a non-Earth molar mass; the old
refusals that remain (which, and why). Full suite at the end (`--ignore=tests/test_hd209458b_reproduction.py`).

### Task 8: Grid thinning

**Files:** Create `scripts/spectral/optimize/thin_grid.py`, `tests/spectral/optimize/test_thin_grid.py`. Modify `scripts/spectral/__main__.py`.

**Interfaces:**
- `python -m scripts.spectral thin-grid TABLE.nc RECIPE.toml [--out DIR]`
- `table_error(table: dict, profiles, absorptions, settings) -> np.ndarray`: net-flux error through climt's `compute_ck_optical_depth` and `planck_sources_kernel`, in the shape `scaled_errors` takes
- `thin(table: dict, ...) -> list[ThinStep]`, with `ThinStep(axis, node, error, megabytes, grids)`. End nodes are never removed.

- [ ] **Step 1: Write the failing tests**

```python
def test_a_node_on_a_power_law_is_removed_first():   # ln k linear in ln p except one bent node
    assert steps[0].axis == "p_grid_Pa" and steps[0].node != BENT
def test_thinned_table_equals_the_table_built_on_that_grid(tmp_path): ...   # k identical
def test_end_nodes_stay(): ...
```

- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run, pass. Step 5: Commit** `feat(spectral): thin a table's grid by its own error`.

### Task 9: Validation on Earth longwave, then Titan

**Files:** Create `scripts/experiments/spectral/optimizer_profiles.py`, `scripts/experiments/spectral/optimizer_rrtmg_reference.py`, `scripts/experiments/spectral/optimizer_recipes/{earth_lw,titan_lw}.toml`, `debug_data/spectral/optimizer/report.md`.

- [ ] **Step 1: Write the 27 Earth profiles** from the AMIP states as the design says. CH₄ and N₂O take the values those states carry.
- [ ] **Step 2: Fetch the missing lines.** N₂O over 0–3350 cm⁻¹ and O₃ below 525 cm⁻¹ are not in the cache. The table session may have fetched them; if not, ask Joy before downloading from HITRANonline.
- [ ] **Step 3: Write RRTMG's fluxes** on the 27 columns and all gas states with `optimizer_rrtmg_reference.py`: `climt.RRTMGLongwave`, clear sky, O₂, CFCs and CCl₄ set to zero, surface emissivity 1, interface temperatures as the line-by-line reference uses them. Name the file in the Earth recipe's `reference_scheme`.
- [ ] **Step 4: Run the Earth front:** H₂O, CO₂, O₃, CH₄, N₂O; both axis sets that hold water. Record the time of each stage against the estimates.
- [ ] **Step 5: Compare on one plot** with the layouts found by hand (`earth_lw_small36`, `earth_lw_small40`, `earth_lw_small56` and `earth_high_res_lw` in `scripts/experiments/spectral/kfit_recipes/`, and the three in `search.log`). Evaluate each with the five gases by calling `interval_errors` on its own edges. Pass: at each one's cost, the front's held-out error is no larger. If a hand layout wins, find out why before going on.
- [ ] **Step 6: Build three points** (about 24, 40 and 100 g-points) with the ordinary `build` command. Through `CorkLongwaveRadiation`, compare flux, forcing and heating with the prediction. Pass: flux within 0.3 W m⁻² of the layout prediction. Measure ms per call against the cost model. Pass: within 10 %.
- [ ] **Step 7: Clouds.** Run the table session's low liquid, thin cirrus and deep overcast cases on those three layouts, and report the extra error.
- [ ] **Step 8: Settle g per band.** With 12 held-out columns, report the held-out error of both fronts at 24, 32, 40, 48 and 56 g-points.
- [ ] **Step 9: Run Titan:** N₂ background with N₂–N₂ and N₂–CH₄ CIA, CH₄ as an additive runtime gas (the CIA stays at the recipe's CH₄ amount; say so). Profiles: the two Titan columns in `debug_data/spectral/task10`, both shifted by ±5 K; hold out one shifted pair. No water and no CO₂, so any leftover Earth assumption fails here. The benchmark is line-by-line only. Compare with the shipped 4-band × 2-g layout.
- [ ] **Step 10: Write `report.md`** (mechanism first, few numbers, tested or conjecture on each claim), commit, and **stop: report to Joy.** Joy picks the points. No shipped table changes.

### Task 10: Shortwave

Starts when the table session has shortwave cross-sections and a finer solar spectrum on the shared engine.

**Files:** Modify `intervals.py`, `profiles.py`, `absorption.py`, `settings.py`; add `tests/spectral/optimize/test_shortwave.py`.

**Interfaces:** `net_flux_sw(tau, ssa, asymmetry, solar_flux, zenith_angle, surface_albedo) -> np.ndarray`, through `climt._components.cork.sw.kernels.sw_two_stream`; `interval_errors` dispatches on `recipe.kind`. `[optimize] zenith_angles_degree = [0, 60, 80]` makes one state set per angle. The `top` group is absorbed flux at the top; tolerances are unchanged.

- [ ] **Step 1: Write the failing tests:** additivity with Rayleigh scattering (`atol=1e-9` against a direct solve of a 4-band layout); a grey, non-scattering column gives direct-beam attenuation exp(−τ/μ) to `rtol=1e-6`; planted edges recovered under a sloping solar spectrum.
- [ ] **Step 2: Run, fail. Step 3: Implement**, one column in memory at a time (820–50000 cm⁻¹ at 0.1 is about 60 MB per gas and column).
- [ ] **Step 4: Run, pass. Step 5: Earth shortwave front**, compared with the shipped 3-band table and with RRTMG's 14 band edges. Commit, and **stop: report to Joy.**

### Task 11: g-points per band in tables (only if Joy approves after Task 9)

**Files:** Modify `scripts/spectral/cork/{recipe,k_distribution,netcdf_writer,build}.py`, `climt/_components/cork/optics/correlated_k.py`, `climt/_components/cork/{lw,sw}/{component,kernels}.py`, `climt/_components/cork/lw/kernels_jax.py`; add `tests/test_cork_gpoints_in_band.py`.

**Interfaces:** `cork.ngpt` and `cork.g_split` accept one entry per band. Optional table variable `gpoints_in_band (nband,)`; unused g-points hold k = 0 and weight 0. The numba and Python loops run to `gpoints_in_band[b]`; JAX relies on the zero weights.

- [ ] **Step 1: Write the failing tests:** tables without the variable give bit-identical fluxes; a table with 8 g in every band and `gpoints_in_band = 8` equals the plain table bit for bit; a mixed table equals the sum of single-band tables to `rtol=1e-12`; numba, Python and JAX agree to `1e-12`; the Python path's time follows Σ g, not bands × largest g, within 15 %.
- [ ] **Step 2: Run, fail. Step 3: Implement. Step 4: Run the full suite** (`--ignore=tests/test_hd209458b_reproduction.py`), and compare failures with the base branch.
- [ ] **Step 5: Commit** `feat(cork): a table can use fewer g-points in some bands`; rerun Task 9 Step 6 for one mixed point.

---

## Decisions for Joy

1. **Approve the design,** in particular one accuracy number (the mean of five error-to-tolerance ratios) with the groups listed beside it.
2. **Benchmarks: decided 23 Dec 2026.** Line-by-line on every planet, and RRTMG as well on Earth. Tolerances accepted 23 Dec 2026; they stay settable in `[optimize.tolerances]` for a more comprehensive search later.
3. **Overcast clouds and Titan: decided 23 Dec 2026.** Three overcast cases enter the score. CORK is extended so that separate gases work without a water axis.
4. **g-points per band** stays a separate, later decision (Task 11), taken on 12 held-out columns.

## Not in this plan

- Runtime axes for gases other than H₂O and CO₂, and a humidity axis for an additive gas.
- Separate gases other than O₃, CH₄ and N₂O (needs the runtime and the builder).
- Storing ln k in tables; a vectorised numpy path for the browser.
- Fitting k to layer transmission instead of reading the sorted k (the prototype's `t` rule gained about 1 score unit at 10 bands, but depends on the layer's path).
- Replacing shipped tables.
