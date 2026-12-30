# Clouds in climt: a realistic Earth-like run with SimCloud, and a Sundqvist condensate scheme

**Date:** 2026-12-12 · **Branch:** `feature/simcloud-grundner` (worktree `.worktrees/simcloud`)
**Status:** Design, revised after review (`2026-12-12-clouds-realistic-and-sundqvist-review.md`),
awaiting approval.
**Builds on:** `docs/superpowers/plans/2026-12-12-simcloud-grundner.md` (SimCloud ported from
CliMT/climt#211 with the c_pm and mid-level ω fixes; `GrundnerCloudCover` added; commit `010e8a77`).
**Relates to:** Stage 3 of `docs/superpowers/specs/2026-12-10-cork-consolidated-design.md`
(uncommitted, main checkout). CORK cloud optics and McICA stay in that spec, not here.

## Intent

The climt paper will show a realistic present-day Earth-like configuration as one of its
highlights, so climt needs a cloud scheme whose cover and cloud radiative effect (CRE) stand up
against observations. That run uses **SimCloud with RRTMG + McICA**.

Separately, climt should be able to predict cloud water, for cloud feedback experiments
and teaching later. This branch also ships a **Sundqvist-type prognostic condensate scheme**,
with Emanuel convection's detrained condensate as a source. It is tested but not tuned or
evaluated against observations here, and it is not in the paper.

All cloud work stays on this branch.

## Goals

1. SimCloud in climt is the scheme of Liu et al. (2021, GMD 14, 2801) as coded in Isca
   (`cloud_simple.F90`, `large_scale_cloud.F90`, `marine_strat_cloud.F90`, `lcl.F90`),
   apart from the documented bug fixes, and every remaining difference is written down.
2. `examples/full_gcm_land_ocean_ice.py` (GFS, LandMask, DataOcean, BucketHydrology,
   SimpleBoundaryLayer, Emanuel, GridScaleCondensation, RRTMG) gains SimCloud clouds, with
   RRTMG McICA on, and its surface water cycle is fixed first (ocean evaporation, surface
   humidity, large-scale rain reaching the land), so the clouds are tuned on a sound climate.
3. A long run of that configuration, tuned on one knob and evaluated against CERES EBAF
   CRE and an observed total cloud cover, producing the paper's cloud figures.
4. `SundqvistCondensation`: prognostic cloud liquid and ice (GFS-advected tracers), with
   condensation from a critical relative humidity below 1, evaporation, autoconversion, and
   Sundqvist's cloud cover; it can feed RRTMG and `GrundnerCloudCover`.
5. Emanuel convection can send its retained, detrained condensate into those tracers instead
   of evaporating it, in all three kernels (Fortran, Python/numba, JAX).

## Non-goals

- Tuning or evaluating Sundqvist or Grundner against observations.
- Cloud feedback experiments (2×CO₂ and the like).
- CORK cloud optics and McICA (CORK spec, Stage 3).
- Tiedtke-style prognostic cloud fraction; PDF (Smith 1990, Bony & Emanuel 2001) schemes.
- ERA5 Grundner coefficients (the paper prints only ratios to the DYAMOND set).

## Anti-goals (failure even if it "works")

- A SimCloud that silently differs from the published scheme: the paper cites Liu et al.'s
  evaluation, so any difference must be a documented bug fix or a documented choice.
- A component that silently produces no cloud, as `GrundnerCloudCover` does today when no
  condensate exists.
- Changing Emanuel's behaviour for existing users: the detrainment source is off by default,
  and with it off the three kernels give bit-for-bit (Fortran) / tolerance-equal (numba, JAX)
  results to today's.
- A Sundqvist scheme that leaks water or energy: column total water and frozen moist
  enthalpy (Part 4 gives the exact invariant) must close to rounding.
- Cloud water handed to RRTMG with the wrong convention. RRTMG (McICA and non-McICA) takes
  **in-cloud** water paths: `mcica_subcol_gen_lw.f90` sets `clwp_stoch = clwp` in cloudy
  subcolumns and 0 in clear ones, so it applies the cloud fraction itself. A grid-box mean
  weights each layer by cf² and a CRE tuning then hides the error in `qcl_val`.

## Constraints

- Test env: `climt-dev` (has the Fortran RRTMG and Emanuel). From the worktree:
  `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests` (the editable install
  points at the main checkout).
- No scipy dependency (Pyodide build). Kernels follow climt's existing `jit_compile` / numpy
  fallback pattern, as SimCloud does.
- RRTMG input names stay as they are: `cloud_area_fraction_in_atmosphere_layer`,
  `mass_content_of_cloud_liquid_water_in_atmosphere_layer`,
  `mass_content_of_cloud_ice_in_atmosphere_layer`, `cloud_water_droplet_radius`,
  `cloud_ice_particle_size`.
- Condensate tracers are `cloud_liquid_water_mixing_ratio` and `cloud_ice_mixing_ratio`
  (already default fields and the names Grundner reads), registered with sympl's
  `register_tracer` so GFS advects them (as in Giri's `run_gfs_simcloud_3d.py`).
- Emanuel's three kernels have parity tests today; they must keep passing.

## Approaches

### For the realistic run (picked: A)

- **A. SimCloud matched to Isca, with RRTMG + McICA (picked).** Fastest route; RRTMG already
  has cloud optics; the paper can cite Liu et al.'s evaluation because the scheme is theirs.
  Cloud water is a fixed in-cloud amount (a ramp in T), so CRE is tuned on one knob.
- B. As A, but SimCloud feeding CORK. Needs CORK cloud optics and McICA (CORK spec Stage 3),
  which depend on the Stage 2 band set. Not needed: the paper's realistic run uses RRTMG.
- C. Tune Giri's port as it stands. Rejected: it is no longer the published scheme (no land
  mask, 700 hPa floor), so the paper loses the citation to Liu et al.'s evaluation.

### For prognostic condensate (picked: Sundqvist)

- **Sundqvist-type (picked).** Prognostic condensate with named sources and sinks, each a line
  of physics a student can switch off; cover from the same RH that drives condensation;
  Grundner and SimCloud stay usable as rival cover closures. Weakness: RH_c is a tuning knob.
- Tiedtke (1993). Prognostic cover as well; richest for feedbacks but twice the prognostic
  variables and many more parameters; hard to teach; leaves Grundner and SimCloud nothing to do.
- PDF scheme (Smith 1990; Bony & Emanuel 2001). Elegant, but as a purely diagnostic scheme
  condensate has no memory (no advected anvils, no cloud lifetime), and Grundner becomes
  redundant. (An equilibrium condensation rate *with* prognostic q_c, q_i keeps that memory;
  it is one candidate closure for Part 4, not a rival scheme.)

## Part 1: SimCloud matched to Isca

Known differences between the port and Isca (read from the Fortran in
`~/github/other_libs/simcloud_scripts/reference_files_ISCA/`):

| Item | Port | Isca | Action |
|---|---|---|---|
| Marine stratocumulus over land | allowed | only where `ocean(i,j)` | add land mask from `area_type` |
| Stratocumulus pressure floor | `p > 0.7 p_ref` | `p_full > 8.0e4` and `premib = 8.0e4` | use 800 hPa |
| Levels given Sc cover | the single sharpest-inversion level | `kk` and `kb = min(kk+1, k_surf)` | match Isca |
| Subsidence gate | ω > 0 (optional input) | `wg_full > omega_pos_threshold = 0` | already matches |
| `qcl_val` (in-cloud water, g/kg) | 0.18 | namelist default 0.2 | use the value Liu et al. (2021) used; record it |
| Freeze-dry, Sc q0 | own parameter (3 g/kg) | check | compare |
| q_sat | Huang (2018) | GFDL lookup table | keep Huang (documented, small) |

1. The builder reads the four Fortran files in full and extends this table to **every**
   parameter and branch (large-scale RH_c profile, freeze-dry, LCL, ELF/ECTEI/EIS method,
   liquid fraction ramp, in-cloud water floor). The completed table goes in the component
   docstring or a short doc page. Each row is "same", "bug fix (cite)", or "documented choice".
2. Land mask: SimCloud always declares `area_type` in `input_properties` (sympl strips
   undeclared keys and raises on missing declared ones, so an input cannot be optional at
   call time). Marine stratocumulus only where it is `sea` (sea ice counts as not-ocean, as
   Isca's `ocean` logical). An aquaplanet gets `sea` everywhere from `get_default_state`
   (`initialization.py` default, dtype `S100`). The bytes array becomes a boolean `is_ocean`
   before it enters the numba kernel.
3. **Cloud water for RRTMG is in-cloud.** SimCloud outputs
   `mass_content_of_cloud_{liquid_water,ice}_in_atmosphere_layer` as the in-cloud water path,
   `in_cloud_q · f_liq · Δp/g` (and `· (1 − f_liq)` for ice) where cf > 0, else 0, not the
   grid mean it outputs today (`component.py`, `grid_mean_condensate`). This is a documented
   difference from Isca, not a departure from the scheme: Isca's `calc_qcl_rad` returns
   `cf · in_cloud_qcl` because SOCRATES takes grid-mean mixing ratios; RRTMG takes in-cloud
   paths. The RRTMG docstrings for these two inputs say "in-cloud". A test checks that a
   layer's LW/SW CRE scales with cf, not cf², at fixed in-cloud water.
4. Verification: there is no Isca output to compare against. Each branch of the scheme gets a
   synthetic-column test with expected values computed by hand from the Fortran's equations
   (as the existing LCL and Γ tests do). Optional, builder's call: compile the four routines
   standalone with stubbed FMS modules and compare on random columns.
5. Drop `SimCloudCondensation` (and its tests; keep the water-conservation idea for
   Sundqvist). `HuangCondensation` stays exported.
6. Fix the stale SimCloud section of the CORK spec (main checkout): #211 at `7baaf7da` had
   already fixed Γ and the b term; only c_pm remained, and it shifts the LCL by 5–24 m, not
   10–50 m.
7. Fix the Emanuel docstring: `autoconversion_water_content_threshold` is the cloud water
   content above which condensate converts to precipitation, not an amount of water vapour.

## Part 2: the Earth-like configuration with clouds

**First, fix the surface water cycle** (existing bugs; tuning clouds on top of them would give
unphysical tuned values). Each fix gets a test.

1. Surface humidity is frozen: `set_boundary_conditions` sets `surface_specific_humidity =
   0.006` once and nothing updates it (tropical ocean q_sat ≈ 0.022, so ~4× too little
   evaporation). Add `SurfaceSpecificHumidity` (already on this branch) to `step()`.
2. `BucketHydrology` declares `area_type` but never uses it, so sea cells are throttled by a
   soil-moisture β and `land_ice` temperatures evolve, against the example's docstring.
   Fix: β = 1 on `sea` (and `land_ice`, a saturated surface), soil moisture and surface
   temperature evolve on `land` only.
3. Large-scale rain never reaches the land: `BucketHydrology` reads
   `stratiform_precipitation_rate`, which nothing in the config writes;
   `GridScaleCondensation` emits only `precipitation_amount` (kg m⁻² per step). Add a
   `stratiform_precipitation_rate` diagnostic (m s⁻¹) to `GridScaleCondensation` (and to
   `SundqvistCondensation`, Part 4).

**Then add the clouds:**

- Add `LagrangianPressureTendency` (ω for the subsidence gate) and `SimCloud` to
  `examples/full_gcm_land_ocean_ice.py`, behind a `--clouds simcloud|none` flag defaulting
  to `simcloud`; RRTMG LW and SW with `mcica=True` and
  `cloud_overlap_method="maximum_random"` (both default to `"random"` when the argument is
  None, which overestimates multi-layer cover and CRE relative to Liu et al. and Isca).
- `LagrangianPressureTendency`, `SurfaceSpecificHumidity` and `SimCloud` run **in `step()`,
  before `dycore(state, timestep)`**, next to `insolation` and `ocean`, not inside the dycore:
  wrapping them in `DiagnosticAsTendency` hits the `latitude`/`longitude` dims `["*"]` vs
  `["lat", "lon"]` conflict noted in the example, and running them in order removes the
  1–2 step lag u, v → ω → SimCloud → RRTMG.
- Fix `LagrangianPressureTendency`'s meridional derivatives: it uses a constant
  `dlat = lat[1,0] − lat[0,0]`, which is wrong on GFS's Gaussian latitudes. Use
  `np.gradient(·, lat[:, 0], axis=1)`; test against an analytic divergent flow on a Gaussian
  grid.
- Condensation stays `GridScaleCondensation` (already in the config). SimCloud's RH uses
  Huang q_sat and `GridScaleCondensation` uses climt's own; the difference is small and is
  noted, not fixed.
- Present-day trace gases: the default state has CO₂ = 330 ppm and a single ozone profile
  (no latitude or season). Set CO₂ to a present-day value matching the CERES period, and
  record the ozone choice as a known limitation of the comparison.
- The existing smoke test of this example must pass with clouds on.

## Part 3: tuning and evaluation for the paper

- Observations: CERES EBAF-TOA climatology (SW, LW and net CRE) and an observed total cloud
  cover climatology. Downloading needs Joy's go-ahead and the source (open item).
- Spin-up and averaging length: the builder proposes from the configuration's measured
  adjustment time.
- Tuning: one knob, `qcl_val`, set so the global-mean net CRE matches CERES. The RH_c profile
  is not tuned; whatever SW/LW split and regional error remains is reported, not tuned away.
  Every tuned value and its reason is recorded.
- Figures: zonal-mean SW, LW and net CRE vs CERES; maps of net CRE and total cover vs
  observations; global means in a table.
- Model total cover is computed with the same maximum-random overlap RRTMG uses. Without a
  satellite simulator (COSP), model and retrieved cover differ by ~5–15 % through optical-depth
  detection thresholds; report raw cover and cover with a τ > 0.3 threshold, and state the
  caveat in the figure caption.
- **No acceptance target; the discrepancy is reported.** The paper states the model–CERES
  differences as they come out: global-mean SW, LW and net CRE (W m⁻²) next to CERES EBAF's
  own uncertainty (~2–4 W m⁻²), zonal-mean CRE and total-cover differences, and where the
  regional pattern departs (e.g. stratocumulus decks, storm tracks). Net CRE matches by
  construction (it is the tuning target), which the text says.

## Part 4: `SundqvistCondensation`

A `Stepper` (used through `TimeDifferencingWrapper`, as `GridScaleCondensation` is) that
replaces `GridScaleCondensation` when used.

- **State:** T, q_v, `cloud_liquid_water_mixing_ratio`, `cloud_ice_mixing_ratio`, p, p_int.
- **Terms**, after Sundqvist, Berge & Kristjánsson (1989, MWR 117, 1641; Zotero `ZTT4629P`):
  1. Cover b = 1 − √((1 − U)/(1 − U₀₀)) for relative humidity U > U₀₀, else 0.
  2. Condensation, with Sundqvist's partition of the moisture supply between condensing and
     moistening the cloud-free part.
  3. Evaporation of condensate in subsaturated air.
  4. Autoconversion, P = c₀ m [1 − exp(−(m / (b m_r))²)], m the grid-mean condensate
     (so m/b is the in-cloud value).
  5. Evaporation of falling precipitation (switchable).
  6. Phase: total condensate split into liquid and ice by SimCloud's temperature ramp, each
     step; latent heat of fusion included.
- **Time-split closure (the main design risk).** Sundqvist's condensation rate is written
  in terms of the moisture convergence from other processes, which a climt `Stepper` does
  not receive. The **first task of the plan** is to read the paper (the AMS article is free
  access; the PDF is in Zotero storage at `~/Zotero/storage/Clouds/Sundqvist et al. - 1989 -
  Condensation and Cloud Parameterization Studies with a Mesoscale Numerical Weather
  Prediction Model.pdf`), write the discrete equations climt will
  use, cite each by equation number, and state how the moisture supply is obtained.
  **Joy reviews that equations note before any code.** Constraints on the choice:
  - **Decided (equations note, rev. 2):** literal SBK89. The moisture supply is measured from
    memory held in the component: its last input and its own increment, keyed on
    `state["time"]` so repeated calls at one time leave it unchanged. Next input − last input −
    own increment = what every other process did over the step. That makes it safe inside
    GFS's tendency list (`TimeDifferencingWrapper`), where it replaces `GridScaleCondensation`.
    GFS is a 3-stage semi-implicit Runge–Kutta scheme (not leapfrog, as the review assumed).
    Its spectral truncation and hyperdiffusion of the own increment are the residual
    contamination. The first call (and the first after a restart) has M = 0, with a
    supersaturation guard. None of SBK89, RK98 or Z03 is stateless (all need the other
    processes' tendencies); a stateless equilibrium form, from the top-hat reading of SBK89's
    cover law, is kept as an option and as the test reference. Details and open items:
    `2026-12-12-sundqvist-equations-note.md`.
- **Microphysics details the note must pin down:**
  - b = 0 with m > 0 (condensate advected or detrained into U ≤ U₀₀): autoconversion's
    m/b is singular. Such condensate goes to the evaporation term; b is never a divisor
    below a floor.
  - SBK89's temperature/ice factor F_T (Bergeron–Findeisen) and collection factor F_co, and
    ice sedimentation: included or deliberately omitted, with the reason. Without them,
    detrained anvil ice below 233 K may build up; a test or a run checks it does not.
  - Autoconversion and evaporation integrated analytically (exponential) or implicitly, not
    forward Euler, so m ≥ 0 at Δt = 600–1200 s.
  - Negative q_c, q_i from spectral advection (Gibbs ringing; Grundner already clamps them):
    borrowed from q_v (conserves water, needs a q_v ≥ 0 guard) rather than clipped (creates
    water). The note states the policy.
  - Saturation: mixed-phase `huang_q_sat` / `_huang_q_sat_and_slope`, consistent with the
    liquid/ice ramp. U₀₀ is a scalar by default (teaching); a profile is an option.
- Every term has a switch (on by default), for teaching.
- **Outputs:** updated T, q_v, q_c, q_i; diagnostics: `precipitation_amount` and
  `stratiform_precipitation_rate` (m s⁻¹, read by `BucketHydrology`), and cover b when
  `output_cloud_fraction=True`. `output_cloud_fraction=False` leaves cover to another
  component (Grundner), so two components never write the same field.
- **RRTMG cloud fields** come from one small diagnostic (builder names it, e.g.
  `InCloudWaterPath`) taking grid-mean q_c, q_i, the cover b (whoever wrote it) and p_int,
  and giving RRTMG's in-cloud paths `(q/b)·Δp/g` where b ≥ b_min, else 0, plus the fixed
  radii. Sundqvist does not write them itself, so Sundqvist-cover and Grundner-cover runs are
  wired the same way. Condensate in layers with b < b_min is radiatively ignored; the
  diagnostic reports that column total so it is visible.
- **Energy invariant.** With ice and snow leaving the column unmelted, the exact conserved
  quantity is ∫(c_p T + L_v q_v − L_f q_i) dp/g − L_f · (accumulated snow), or snow melts
  in the column with −L_f cooling; the note picks one and the test uses it. Sundqvist uses
  constant c_pd, L_v, L_f; Emanuel uses c_p(q) and L_v(T): the coupled test's tolerance
  accounts for that, stated as a number.
- **Tests:** column total water (vapour + condensate + accumulated precipitation) and the
  energy invariant above close to rounding; each term's limit (U < U₀₀ gives no
  condensation, b → 1 as U → 1, autoconversion off below m_r, no evaporation at saturation,
  b = 0 with m > 0 stays finite and evaporates); m ≥ 0 at Δt = 1200 s; time-step convergence
  (Δt halved changes a 1-day single-column result by a small, stated amount); numba vs
  numpy parity; a GFS smoke run with the tracers registered.
- **Tracer hygiene:** tests that call `sympl.register_tracer` reset tracers and packers in a
  fixture (`try/finally`); `tests/test_simcloud_water_conservation.py` leaks them today and
  goes with `SimCloudCondensation` (Part 1). If `SundqvistCondensation` is used with GFS and
  the condensate tracers are not registered, it raises a clear error.

## Part 5: Emanuel detrainment source

- New option `EmanuelConvection(detrain_condensate=False)`. When True, the retained
  condensate in detraining mixtures, which the kernel today adds to the environment's vapour
  (the moisture tendency adds M·(q_mix − a_wat − q), with q_mix the mixture's total water and
  a_wat the part that precipitates), goes instead to new tendencies of
  `cloud_liquid_water_mixing_ratio` and `cloud_ice_mixing_ratio` (split by the same ramp).
- **What changes in the kernel** (line numbers are `convect43c.f90`; the Python and JAX
  kernels mirror them):
  1. **Temperature: add heating, there is no cooling term to drop.** The detrained mixtures
     carry no explicit evaporative cooling in FT: the evaporation is implicit in HP (the
     parcel's liquid-water static energy, l. 658) and in the mixing fractions solved from
     H(j) − HP(i) (l. 726). Retained condensate is therefore *warmer* than today's mixture:
     FT(i) += (L_v(i)·FQL(i) + (L_v(i) + L_f)·FQI(i)) / CPN(i). (Emanuel 4.3c has no ice
     phase; freezing the ice part at detrainment releases L_f.)
  2. **The enthalpy fixer must conserve the same quantity.** ENTS (l. 1109–1124) removes
     the column mean of CPN·FT + L_v·FQ; left as is it would take the L_f·FQI back out.
     With the option on: ENTS = Σ(CPN·FT + L_v·FQ − L_f·FQI)·Δp / Σ Δp.
  3. **Retained condensate per mixture** (QENT − AWAT is vapour + retained condensate, not
     condensate alone):
     - k < i (ascending, loop 480): ELIJ(k,i) − AWAT = min(ELIJ(k,i), (1 − EP(i))·CLW(i));
     - k > i (descending, loop 490, and loop 415 for level 1): ELIJ(k,i);
     - k = i (undiluted detrainment, NENT(i) = 0): (1 − EP(i))·CLW(i), **not** ELIJ(i,i),
       which the kernel sets to CLW(i) (l. 764–774, 827–838) although EP(i)·CLW(i) already
       fell as precipitation (WDTRAIN, l. 863) and left QENT(i,i).
     The amount moves from FQ to FQL + FQI.
  4. **The INB / INB−1 FRAC redistribution** (l. 1083–1104) is applied to FQL and FQI too.
     FQ's L_v(INB)/L_v(INB−1) factor already breaks water conservation slightly at INB in
     the original scheme; the water test's tolerance allows for it, stated as a number.
- Energy check on the design: retained condensate that Sundqvist later evaporates in
  subsaturated air gives back today's cooling, so the option shifts where and when the
  cooling happens, not the column energy.
- API: `detrain_condensate=False` on `EmanuelConvection` and `EmanuelConvectionPython`;
  when True each instance copies `tendency_properties` before adding the two new fields
  (the class dict is never mutated). In `kernel_jax.py` it is a static JIT argument.
- Convective *transport* of existing q_c, q_i (Emanuel's NTRA tracer path, today
  `_ntracers = 0`) is not part of this option: Part 5 adds only the detrainment source.
  This is stated in the docstring.
- Implemented in `fortran/_lib/emanuel/convect43c.f90`, `climt/_components/emanuel/pure_python_v3.py`
  and `climt/_components/emanuel/kernel_jax.py`, as a new output array.
- **Tests:** with the option off, all existing Emanuel tests and parity tests pass unchanged;
  with it on, column total water (vapour + condensate tendency + precipitation) and
  ∫(CPN·FT + L_v·FQ − L_f·FQI) dp match the option-off case (whose invariant is
  ∫(CPN·FT + L_v·FQ) dp); a column with NENT(i) = 0 at some level checks the k = i case;
  Fortran, numba and JAX agree on the new output.

## Part 6: Grundner

- Stays as is, documented to be used with `SundqvistCondensation` (or user-supplied condensate).
- Warns once when q_c + q_i is zero over the whole input for more than the first call, so a
  cold start (zero condensate at t = 0, before Emanuel or Sundqvist has run) does not warn.
  The message says no component appears to be producing condensate.

## Order

Parts 1 → 2 → 3 are the paper's path and come first. Parts 4 → 5 → 6 follow and do not
block the paper. One branch, one PR, unless the PR grows too large to review; then Parts 1–3
go first as their own PR (builder's call, said in the plan).

## Left to the builder

- File layout, names of internal functions, test file names.
- Whether to compile Isca's routines for comparison (Part 1, item 4).
- Spin-up length, averaging length, grid (T42-class by default, as Giri's run).
- Default values of U₀₀, c₀, m_r and the precipitation-evaporation coefficient: Sundqvist et
  al.'s values, documented.

## Open items for Joy

1. Observational datasets and their source (CERES EBAF-TOA; for cover, CERES-MODIS, ISCCP-H or
   CALIPSO-GOCCP), and the go-ahead to download (deferred).
2. The Sundqvist equations note (Part 4), before any Sundqvist code is written.
