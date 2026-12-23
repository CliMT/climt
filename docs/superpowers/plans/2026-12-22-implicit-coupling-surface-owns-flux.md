# Implicit surface–atmosphere coupling, with the surface owning the flux: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Supersedes** `2026-12-21-implicit-surface-atmosphere-coupling.md` (the boundary layer owned the flux and the surface handed back a correction). Joy rejected that design on 2026-12-22: the boundary layer had to know the surface's evaporation efficiency β and compute q_sat(T_s) itself, which is surface physics, and the review found the consequence (β = 1 on the first call put water into a bone-dry column and contaminated the measured effect). This plan keeps what that branch built that is still right and replaces the rest.

**Goal:**
- The surface computes the turbulent fluxes, implicitly in its skin **and** in the air's response.
- The boundary layer knows nothing of the surface but the fluxes. It reports one number per column, R, the lowest layer's implicit response to a surface flux.
- The air takes exactly the flux the surface applied, so energy and water close by construction, with nothing carried between components but the fluxes and R.

**The algorithm, explained for users:** `docs/user-guide/surface_coupling.qmd` on `feature/implicit-surface-coupling` (written 2026-12-22, renders). Read it first; this plan does not repeat the derivation. In short:

- In the boundary layer's implicit solve with a prescribed upward flux at the bottom, the lowest layer ends at T₁ⁿ⁺¹ = T₁* + R·H/c_p and q₁ⁿ⁺¹ = q₁* + R·E, with R = γ·g·Δt/Δp₀. Here γ = (M⁻¹)₀₀ is the lowest diagonal element of the inverse of the boundary layer's tridiagonal matrix M, the fraction of heat put into the lowest layer during the step that is still there at its end, 0 < γ ≤ 1. Temperature and humidity share M, so they share R.
- Put into the bulk formula, R is a resistance in series with the aerodynamic resistance r_a = 1/(ρ C_h U): H = c_p (T_s − T₁*)/(r_a + R), E = (q_sat(T_s) − q₁*)/(r_a + r_s + R). Written with climt's β = r_a/(r_a + r_s): E = β ρC_hU (q_sat − q₁*)/(1 + β ρC_hU R).
- The surface linearises these in T_s in its own implicit solve: ∂H/∂T_s = c_p/(r_a + R), ∂(L_v E)/∂T_s = L_v (dq_sat/dT)/(r_a + r_s + R). It reports the flux it applied at its new skin temperature, and the boundary layer applies exactly that, as a prescribed flux, at its next call.
- R = 0 is today's coupling: the surface implicit in its own skin, the air held fixed. That is the reduction test, and also what the registry default gives on the first step.

**Tech Stack:** Python, NumPy, numba, JAX (StableBoundaryLayer has a JAX path), sympl, pytest.

**Spec:** this plan plus the docs page above, agreed in conversation on 2026-12-22. References: Polcher et al. (1998, Global and Planetary Change 19, 261–276); Best et al. (2004, J. Hydrometeorol. 5, 1271–1278). Equation numbers are not cited anywhere until someone has checked them against the papers.

## Where things stand (2026-12-22)

- `refactor/land-surface-components` (plan (a), `2026-12-21-land-properties-and-surface-fluxes.md`): done, whole-branch reviewed, review fixes `2638e153..f3e5b8f3` re-reviewed clean. Ledger: `.worktrees/land-surface-components/.superpowers/sdd/2026-12-21-land-properties-and-surface-fluxes/progress.md`. Not yet merged to develop.
- `feature/implicit-surface-coupling` (worktree `.worktrees/implicit-surface-coupling`) contains plan (a) (merged in at `72feada9`) and the old plan's Tasks 1–8 plus three fix-wave commits. The old ledger, with every ruling and the two reviews, is `.worktrees/implicit-surface-coupling/.superpowers/sdd/2026-12-21-implicit-surface-atmosphere-coupling/` (`progress.md`, `final-review.md`). Its rulings on Task 7 (ConstantDrag lists, not exposed) and on β (opt-in surface-humidity mixing) carry over.
- Unreviewed docs edits from the stopped fix agent were saved, not committed: `.../2026-12-21-implicit-surface-atmosphere-coupling/stopped-fix-agent-uncommitted.patch` (user-guide mode tables, coupling page). Reuse what still applies in Task 5; don't apply it wholesale.

What the existing commits become under this plan:

| Commit(s) | What | Fate |
|---|---|---|
| `42d2a478` | sensible/latent derivative split | keep (CoupledSurface passes both to "state" surfaces) |
| `1c1385ef` | `surface_evaporation_efficiency` β, Bucket/SecondBEST report it | keep; no atmosphere component reads β |
| `5b417dc1` | `_diffuse_profile_with_response` + JAX twin | remove in Task 1 (a copy of the matrix assembly; R needs only one more call of `_diffuse_profile`) |
| `af0e654c`, `1885fe3d` | `surface_fluxes="coupled"` in both boundary layers | remove in Task 1 |
| `eddbbe1f`, `d969d565` | surfaces take given flux + derivatives, report corrections | keep SeaIce, LandIce, ThicknessDistributionSeaIce; remove SecondBEST `surface_fluxes="state"` and LandIceSurface `implicit_fluxes="state"` (Task 1; decision 4) |
| `50f4c7e0`, `190ce7a9`, `75ec3b20` | `bulk_coefficient` removed; ConstantDrag lists, not exposed | keep |
| `9daf4aa1`, `2e7f2b47`, `feffa7e1` | column tests, TRAPPIST experiment, old coupling page | rewrite in Tasks 4–5 (the page is already rewritten) |
| `e006b193` | CoupledSurface.prime fills β | revert in Task 1 (no reader of β left) |
| `a8d6202e` | `CoupledSurface(surface_humidity=...)`, β mixing opt-in | keep |
| `8640a33e` | parent collision checks for the ConstantDrag consumers; coupled-mode docs notes | keep the collision checks; rewrite the coupled-mode notes in Task 5 |

## Global Constraints

- Read `AGENTS.md` (the current copy in the main checkout). In particular "What crosses a component boundary" (added 2026-12-22): only declared output, tendency or diagnostic fields cross; no component reads or recomputes another's parameters. The reviewers check every new input against it.
- **Defaults do not change.** Everything new is opt-in; every existing cache passes to round-off; don't regenerate caches.
- **One implementation per formula.** R comes from the boundary layer's existing `_diffuse_profile` (and `diffuse_profile_jax`); the series-resistance fluxes come from `bulk_fluxes` / `bulk_flux_derivatives` in `climt/_core/surface_fluxes.py`, which gain one optional argument. No component writes its own copy.
- **The boundary layer never reads surface humidity, β, q_sat or a correction.** A test greps for it.
- StableBoundaryLayer keeps its JAX path, with a numba/JAX parity test for R.
- Constants read at construction.
- Column experiments: the real components and `CoupledSurface` on a 1 × 1 grid; Steppers step themselves after AdamsBashforth.
- `SimplePhysics` and momentum are out of scope (the stress stays explicit in the surface and implicit in the air).
- Full suite: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`, only at the end, after both branches are merged. Never run `test_hd209458b_reproduction.py`.

## Decisions taken here (review these first)

1. **The surface owns the turbulent heat and water fluxes; the boundary layer runs with them as a prescribed flux** (`surface_fluxes="external"`, which both boundary layers already have) and reports R. The old goal "the boundary layer is the one place the fluxes are computed" is reversed.
2. **The name of R.** Proposed: `air_response_resistance_to_surface_flux`, m² s kg⁻¹, `surface` domain, default 0.0. Not a CF name; Joy to confirm or rename.
3. **Opt-in keywords.** Boundary layers: `report_air_response=True` (valid only with `surface_fluxes="external"`; otherwise `ValueError`). Surfaces that compute their own fluxes take R from the state when constructed with `air_response=True`: SecondBEST (with `implicit_surface_flux=True`), LandIceSurface (with `implicit_fluxes=True`), and CoupledSurface (its bulk path and the new `fluxes="implicit"`). Default False everywhere: R is not an input, nothing moves.
4. **SecondBEST `surface_fluxes="state"` and LandIceSurface `implicit_fluxes="state"` are removed.** Both compute their own fluxes better than CoupledSurface could, and SecondBEST owns β. With `air_response=True` their own implicit solve includes the air.
5. **`Surface(..., fluxes="implicit")`**, a new CoupledSurface mode for surfaces that solve with a given flux (SeaIce, LandIce and ThicknessDistributionSeaIce with `implicit_surface_flux=True`). CoupledSurface computes F at the old T_s and ∂F/∂T_s, both with R and its drag list (ConstantDrag by default, the state's drag with `diagnostics=[]`), passes them as the surface's inputs, and returns the flux the surface applied, given + reported correction. The two correction fields stay as these surfaces' diagnostics; only CoupledSurface reads them. They are never an input of an atmosphere component.
6. **T₁* and q₁* are the current lowest-layer values, and R lags by one boundary-layer call** (the surface uses the R of the last call; the flux lands at the next). Both only affect how well the air's response is anticipated. Conservation stays exact.

   **Amendment (2026-12-22, after the final review; approved by Joy).** The first reading of this decision was wrong. The state's lowest-layer temperature is the boundary layer's output T₁ⁿ⁺¹ = T₁* + R·H/c_p, so it already contains its response to the flux it last applied; a surface that put it in H = c_p g (T_s − T₁)/(1 + gR) counted the response twice and, at a fixed point, cut the exchange by 1/(1 + gR) (gR ≈ 0.06–0.2 in the 30-minute test columns, ≈ 0.9 for a thin skin at 1 h). The "+0.006 K, −0.135 W m⁻² from R" measured on the TRAPPIST column was that bias. A time scheme must not move the fixed point: with R the scheme must give the same fixed point as R = 0. So the boundary layer reports the increments of the flux it applied, two registry fields on the surface domain with default 0.0 (neutral): `air_temperature_response_to_surface_flux` = R·H_applied/c_p (K) and `specific_humidity_response_to_surface_flux` = R·E_applied (kg kg⁻¹), with the boundary layer's own c_p and L_v. Surfaces built with `air_response=True` take T₁* = T₁ − δT₁ and q₁* = q₁ − δq₁ in `bulk_fluxes` and `bulk_flux_derivatives`. When R is absent the increments are 0; R present with an increment absent is an error. R still lags by one call, which now affects only the transient. The test that can fail is a stationary column run to its fixed point with and without R (`tests/test_implicit_coupling_column.py`).

7. **AGENTS.md wording:** done by Joy's request on 2026-12-22 ("Coupling and conservation" now describes this design, with a note that R, `fluxes="implicit"` and `air_response` don't exist until this plan merges). Remove that note in Task 5.

---

### Task 1: Remove the boundary-layer-owns-flux pieces

**Files:** both boundary layers (`simple_boundary_layer/component.py`, `stable_boundary_layer/component.py`, `kernels_jax.py`), `second_best/component.py`, `land_ice/surface.py`, `surfaces.py` (prime), `_core/surface_fluxes.py` and `_core/initialization.py` (names with no remaining reader), tests (`test_*_coupled.py`, the `"state"`-mode parts of `test_surface_corrections.py`, the response tests from `5b417dc1`), HISTORY.

- [ ] **Step 1: Write the failing test** `test_boundary_layer_reads_no_surface_physics`. The boundary layers' modules contain no `huang_q_sat`, no `surface_evaporation_efficiency`, no `_correction`; `surface_fluxes="coupled"` raises `ValueError`; SecondBEST rejects `surface_fluxes`, and LandIceSurface rejects `implicit_fluxes="state"`.
- [ ] **Step 2: Run it.** Expected: FAIL.
- [ ] **Step 3: Remove.** Remove the coupled modes, `_diffuse_profile_with_response` and its JAX twin, the SecondBEST and LandIceSurface state modes, and `e006b193`'s prime. Remove the registry entries of the two derivative names only if nothing reads them after Task 3 (CoupledSurface's `fluxes="implicit"` will produce them as inputs of the ice surfaces, so they most likely stay). Keep the correction names (decision 5).
- [ ] **Step 4: Run the boundary-layer, surface, quantity-name and cache tests.** Expected: PASS, caches unchanged.
- [ ] **Step 5: Commit** `refactor: the boundary layer no longer computes surface fluxes in a coupled mode`.

### Task 2: The boundary layer reports R

**Files:** `simple_boundary_layer/component.py`, `stable_boundary_layer/component.py` and `kernels_jax.py`, `_core/initialization.py`; test `tests/test_air_response.py`.

**Interfaces:** produces `air_response_resistance_to_surface_flux` (decision 2) with `report_air_response=True` in `"external"` mode.

- [ ] **Step 1: Write the failing tests.**
  - `test_gamma_is_the_inverse_corner`: γ equals `inv(M)[0, 0]` from a dense matrix built from the same coefficients, and 0 < γ ≤ 1. It is 1 with zero diffusivity.
  - `test_response_matches_perturbed_solve`: perturbing the state's sensible (latent) flux by δH (δE) moves the lowest-layer temperature (humidity) by R·δH/c_p (R·δE) to rtol 1e-12, for both `diffuse` options.
  - `test_reporting_changes_nothing_else`: every other output is bit-identical to `report_air_response=False`.
  - numba/JAX parity for StableBoundaryLayer.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.** γ is the lowest element of `_diffuse_profile(zeros, …, surface_exchange=0, surface_source=1)`, the same function and matrix as the main solve (JAX: `diffuse_profile_jax`). R = γ g Δt/Δp₀.
- [ ] **Step 4: Run them and the caches.** Expected: PASS, caches unchanged.
- [ ] **Step 5: Commit** `feat(bl): report the lowest layer's implicit response to a surface flux`.

### Task 3: The series resistance in the one bulk formula, and the surfaces that use it

**Files:** `_core/surface_fluxes.py` (`bulk_fluxes`, `bulk_flux_derivatives` gain `air_response=0.0`); `second_best/component.py`, `land_ice/surface.py`, `surfaces.py` (bulk path and `fluxes="implicit"`); tests `tests/test_surface_fluxes.py`, `tests/test_air_response_surfaces.py`.

- [ ] **Step 1: Write the failing tests.**
  - `test_air_response_zero_is_bit_for_bit`: `air_response=0` reproduces today's `bulk_fluxes` and `bulk_flux_derivatives` exactly.
  - `test_series_resistance`: H = c_p g (T_s − T₁)/(1 + gR) and E = βg(q_sat − q₁)/(1 + βgR), with g = ρC_hU, and these equal the solution of the two-equation system (bulk formula plus T₁ⁿ⁺¹ = T₁ + R H/c_p) solved independently.
  - The derivatives with R match a finite difference to rtol 1e-6.
  - For each of SecondBEST, LandIceSurface and CoupledSurface's bulk path: `air_response=False` is bit-for-bit today's behaviour, and with `air_response=True` the flux equals the series formula.
  - `fluxes="implicit"` with SeaIce: CoupledSurface returns given + correction, the energy applied by the ice equals the flux returned, and an ice surface without `implicit_surface_flux=True` is refused at construction.
  - A dry-soil SecondBEST with R: β → 0 gives E → 0 (no water from dry soil, whatever R).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.** Pass R through to the shared formulas; no new formula code in any component (the existing grep test for `rho * C * wind` must still pass).
- [ ] **Step 4: Run them, the surface tests and the caches.** Expected: PASS, caches unchanged.
- [ ] **Step 5: Commit** `feat: surfaces compute their fluxes with the air's implicit response`.

### Task 4: End-to-end closure, stability, restart

**Files:** `tests/test_implicit_coupling_column.py` (rewrite); `scripts/experiments/implicit_coupling_trappist_column.py` (rewrite), figures to `debug_data/`.

Set-up on a 1 × 1 grid: `StableBoundaryLayer(surface_fluxes="external", report_air_response=True)` with `CoupledSurface([Surface(SeaIce(implicit_surface_flux=True), "sea_ice", fluxes="implicit")], air_response=True)`, and the same over land with `Surface(SecondBEST(implicit_surface_flux=True, air_response=True), "land", fluxes="model")`.

- [ ] **Step 1: Write the tests.**
  - `test_column_energy_closes`: over 48 steps of 30 min, the energy the surface applied equals the energy the air received to round-off (the flux fields are the same numbers). Over land, water too.
  - `test_column_stable_thin_skin`: a 1 cm ice skin, Δt = 1 h, a 20 m lowest layer, 20 m s⁻¹ wind stay bounded (skin within 150–320 K over 10 days) with R. The script records the same set-up with R = 0 (`air_response=False`) and with an explicit skin; the test asserts only the R case.
  - `test_column_restart_exact`: 24 steps unbroken equal 12 + restart through `climt.io` + 12, bit for bit.
  - `test_dry_column_stays_dry`: bone-dry SecondBEST soil, q = 0 everywhere: `specific_humidity` stays exactly 0.
- [ ] **Step 2: Run them.** Expected: PASS; fix any failure at its source task.
- [ ] **Step 3: Measure.** On the TRAPPIST-1e dry column (THAI Ben1; the old script's set-up), run with R and with R = 0, each to TOA balance (about 1000 days; check), and report the last-50-day mean T_s (K) and sensible flux (W m⁻²) with their difference. This pair isolates the air's response. Also record the old `"bulk"` boundary-layer mode as a third reference, labelled as a different flux owner. Numbers in the commit message; plot to `debug_data/`.
- [ ] **Step 4: Commit** `test: the surface-owned implicit coupling closes energy and water in a column`.

### Task 5: Docs and history

- [ ] Fill in the "Using it" section of `docs/user-guide/surface_coupling.qmd` from the code as built: the keywords, the set-up of Task 4, Task 4's measured numbers, and remove the "in progress" callout. Keep the explanation sections, correcting them if the implementation departs from them anywhere.
- [ ] Update the mode tables of `stable_boundary_layer.qmd`, `simple_boundary_layer.qmd`, `second_best.qmd`, `sea_land_ice.qmd`, `sea_ice_itd.qmd`, `bucket_hydrology.qmd`, and the CoupledSurface docs, each linking to the coupling page. Reuse the stopped agent's patch where it still applies.
- [ ] `HISTORY.rst`: replace the old coupled-mode entries (the coupled boundary-layer modes never shipped, so don't list them as removed) with the new names and keywords. Keep the Task 7 and β entries.
- [ ] Commit `docs: implicit coupling with the surface owning the flux`.

### After the tasks

1. Whole-branch review of `feature/implicit-surface-coupling` against this plan (base `f3e5b8f3`), one fix wave, one scoped re-review.
2. Merge through pull requests to `develop` (AGENTS "Branches and pull requests"): `refactor/land-surface-components` first, then `feature/implicit-surface-coupling`. Ask Joy before pushing or opening the pull requests.
3. Then the full suite on the merged result; compare failures with `develop` (the land branch's baseline: 5 failed and 3 wheel-build errors there were pre-existing).

## Parked from the earlier reviews (not in this plan)

- SeaIce in CoupledSurface fails on a default state: `height_on_ice_interface_levels` is 1-D in the registry but SeaIce declares it on the horizontal dims (the coupling page notes the workaround).
- `DQSAT_STEP` defined in several modules; JAX `sat_params` outside the traced constants.
- Standalone SecondBEST writes β = 0 off land (documented ruling).
- The near-infrared land-albedo change in plan (a) carries an estimated, not measured, −26 W m⁻² absorbed shortwave in HISTORY.
