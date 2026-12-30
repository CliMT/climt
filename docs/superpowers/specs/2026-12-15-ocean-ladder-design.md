# The ocean ladder: AMIP, slab, fixed-transport slab and Codron from one frozen atmosphere

Design, 15 December 2026. Branch `feature/ocean-ladder` (from `feature/codron-ocean` at 5098d6a8).
Positioning note for the paper: `~/Dropbox/IISER_Stuff/Research/MyPapers/climt_paper/NOTE_ocean_ladder_positioning_2026-12-15.md`.

## 1. Intent

This is for the climt/sympl model-description paper (GMD), for submission around 15 January 2027. It shows the ocean being stepped through a hierarchy while the rest of the model stays fixed:
- **AMIP:** observed SST.
- **Slab:** free SST, no transport.
- **Fixed-transport slab:** free SST, carrying the Codron run's mean transport as a fixed forcing.
- **Codron:** free SST, with transport set by the model's own winds.

Each step must be a **one-line change to the model's component list** (the line that builds `ocean`), and every run comes from one commit with one frozen atmosphere. The only thing that differs between runs is what the ocean does.

The science of slab against Codron was published by Bhatnagar et al. (2026, GMD 19, 3285) inside the Generic-PCM. The paper's claims are about the framework:
- the ocean is a component that runs under any climt atmosphere, attached by a general coupling wrapper;
- AMIP is a rung below theirs, with the identical atmosphere;
- the same ocean class runs unchanged on a grey-radiation aquaplanet and on realistic Earth;
- the ocean's JAX kernels allow an offline calibration demo for the paper's differentiability section.

The first Earth and aquaplanet Codron runs were deleted on 15 Dec, at Joy's request, so that everything is redone systematically from the code described here.

## 2. Goals, non-goals, anti-goals

**Goals**
1. A frozen atmosphere, with gases, solar constant and clouds set once and tuned once (§4.1, §4.2).
2. A general coupling wrapper in climt, so that in the Earth driver the four oceans differ only in the line that builds `ocean` (§4.3).
3. Four Earth runs and two grey aquaplanet runs from one tagged commit (§4.4).
4. The analyses behind the paper's figures (§4.5).
5. An offline calibration of Codron's transport parameters against the AMIP run, as a demo of the JAX kernels (§4.6).
6. A JAX version of SimCloud, with parity against the NumPy version and gradients with respect to its parameters (§4.3). It goes into the paper as a third differentiable physics component, next to Emanuel and the Codron ocean.

**Non-goals**
- Sea ice and land snow, in any run. This was decided on 15 Dec so the comparison is like for like. Both ocean layers are held at the freezing point, and the heat that takes is reported.
- Sundqvist and Grundner clouds. Without land snow, the latent heat of freezing they release would leak on land.
- Predicting coupled drift from AMIP (a separate tuning paper).
- A coupled run with calibrated Codron parameters, and calibration against observed ocean heat transport (the tuning paper).
- Changing Codron's Case 7b parameters for the ladder runs.

**Anti-goals** (count as failure even if the runs complete)
- Ocean-specific code left in the Earth driver beyond the `ocean` constructor line and its command-line choice. The paper's "one line" claim must be true of the shipped example.
- Tuning anything against a coupled run. The SimCloud tune uses AMIP only, and the calibration demo uses AMIP only.
- Tuning in a radiation scheme other than the one the runs use. A value tuned with CORK clouds belongs to a CORK atmosphere.
- Runs from different commits, or a run whose configuration differs from the others in anything but the ocean.
- Claiming the coupled model is differentiable end to end. The GFS core is NumPy; only the ocean kernels are JAX.

## 3. Constraints

- **Conda envs:**
  - Runs and tests use `climt-dev` (it has the Fortran extensions), with `PYTHONPATH=$PWD` in worktrees.
  - Never run `tests/test_hd209458b_reproduction.py`.
- **Machine:** one laptop with 5 performance cores. Runs take turns. The deleted Earth run measured about 19 s per model day at 96×48 with 5 threads.
- **Frozen runs** come from a detached worktree under `~/github/climt-runs/` at a local tag. Notes and launchers go in `debug_data/ocean_ladder/` (git-ignored), and so does `RUNS.md`.
- **Experiment and analysis scripts** go in `scripts/experiments/`, with figures in `debug_data/ocean_ladder/figures/`. The Earth driver stays an example, `examples/simcloud_test/amip_runs.py`. Joy wants the cleaned Codron driver kept in `examples/`.
- **No push and no PyPI**; commit per task on `feature/ocean-ladder`.
- `CodronOcean`'s existing behaviour with default arguments must not change. Its NumPy-reference and JAX parity tests must keep passing.
- "The cleaned Codron driver in `examples/`" (Joy's wish for the old `amip_codron.py`) is `amip_runs.py --ocean codron` itself. The aquaplanet driver stays in `scripts/experiments/`.

## 4. Design

### 4.1 The frozen atmosphere

This is the existing AMIP configuration of `amip_runs.py` (`--clouds simcloud`, the default), with these settings fixed for every Earth run:

| Item | Value | Note |
|---|---|---|
| Grid, step | 96×48, 10 min; RRTMG hourly; ocean coupling hourly | Codron's latitude spacing (the Codron Earth runs used it). Giri's AMIP default is 128×64, so his figures must be remade from the new AMIP run. |
| Topography | `--topography spectral` (Hoskins filter) | |
| Condensation, convection | `GridScaleCondensation` (bolton), `EmanuelConvection` | No ice phase. |
| Clouds | `SimCloud`, with `qcl_val` from §4.2 | |
| Radiation | RRTMG LW/SW, McICA | |
| Surface | `BucketHydrology`, `SurfaceSpecificHumidity`, `SimpleBoundaryLayer(surface_fluxes='external', diffuse='temperature')`, `LandIceColumns` (develop 6ef509cf), fixed albedos sea 0.07 / land 0.20 / land ice 0.60 | No snow. |
| Dynamics | GFS, 5 damped levels, 2-day damping | |
| Solar constant | **1361 W m⁻²** (my call; the driver now uses 1367) | Matches the CERES-era value. |
| Greenhouse gases | **1991–2020 means** of the NOAA GML global annual means: CO₂, CH₄, N₂O, CFC-11, CFC-12, HCFC-22 (`cfc22`), CCl₄; written into the state's `mole_fraction_of_*_in_air` | Matches the SST period. Sanity check: CO₂ ≈ 380–385 ppm, CH₄ ≈ 1.79 ppm, N₂O ≈ 320 ppb. The values and their source go in a constant table in the driver. |
| Ozone, aerosols, O₂ | climt defaults, recorded as known limitations | |

The atmosphere is frozen once §4.2 has run. From then on the only command-line difference between Earth runs is `--ocean` (and its data file for `slab-fixed`).

### 4.2 Tuning SimCloud in the paper's own configuration

The tuning uses an offline Newton step on saved states (decided by Joy, 15 Dec, option A). It replaces the sweep in `scripts/experiments/tune_simcloud_earth.py`. The script is rewritten or replaced; the builder decides which.
- **Model:** built from `amip_runs.py` in the frozen §4.1 configuration, not from `examples/full_gcm_land_ocean_ice.py`, which is a different model.
- **Target:** CERES EBAF net cloud radiative effect (CRE), as an annual mean over **ice-free ocean 45°S–45°N**. That means model sea cells with |lat| ≤ 45°, with CERES put on the model grid by area-weighted averaging. Using ice-free ocean keeps the missing sea ice and snow out of the target (decided 15 Dec).
- **Data:** the CERES climatology the old script reads (2010–2024, `Ocean_module/ceres/app/assets/data`). The mismatch with 1991–2020 SST is noted, not corrected.
- **Why offline works:** `qcl_val` only scales the condensate SimCloud passes to RRTMG. In-cloud condensate is qcl_val · min(1, (T − 220 K)/60 K) above a tiny floor. Cloud fraction does not depend on it, and nothing else uses that condensate. So with the atmosphere held fixed, recomputing SimCloud + RRTMG on saved states gives CRE as a function of `qcl_val` directly.
- **Steps:**
  1. Run AMIP for 13 months at a first guess qcl₀ (SimCloud's default). Save the inputs SimCloud and RRTMG need, at sampled times over months 2–13, for the target cells. The sampling must cover the diurnal cycle evenly (for example 6-hourly, shifted by an hour each day). The builder picks the sampling and the storage format.
  2. **Sampling check:** offline CRE at qcl₀ must reproduce the run's own masked annual CRE within 0.5 W m⁻².
  3. Recompute offline at qcl₀(1 ± 0.1) for the slope S = ∂CRE/∂qcl. Both calls must use identical McICA random numbers. Test: two offline calls at the same `qcl_val` give identical fluxes.
  4. Newton step: qcl₁ = qcl₀ + (CRE_CERES − CRE(qcl₀)) / S.
  5. **Check run:** 13 months at qcl₁. If its masked CRE is within 1 W m⁻² of CERES, freeze. Otherwise take a second Newton step on the check run's own saved states.
- **By-product:** the offline step predicts the change in CRE with the atmosphere frozen, and the check run measures the actual change. The difference is the atmosphere's adjustment to its own clouds. It is reported; with prescribed SST it is expected to be small, but that is a guess the check tests.
- **Cost:** two 13-month runs (about 2 h each at 5 threads) plus offline radiation.
- **Output:** the tuned `qcl_val` goes into the driver's constant table, then the atmosphere is tagged. E1 then reports its own years 2–11 masked CRE against CERES. The global evaluation, including the polar residual the missing surface causes, is reported and not tuned.
- **What the paper says:** with one parameter the slope comes from finite differences, not from gradients. The differentiable version of this calibration (several SimCloud parameters at once, through JAX SimCloud and JAX radiation on the same saved states) is the follow-on in §7.

### 4.3 Software

**`CodronOcean` (additive options; defaults unchanged):**
- `minimum_temperature=None`. When it is a number, both layers are clipped from below after each step. The heat added is reported as `ocean_freezing_floor_heat_flux` (W m⁻², per cell), and the energy budget counts it. All ladder runs set 271.35 K, including the aquaplanet, for uniformity.
- `prescribed_heat_convergence=False`. When True, the input `prescribed_ocean_heat_convergence` (W m⁻²) is added to the mixed layer's heat budget. This is the fixed-transport slab, run with all four transport switches off.
- A new diagnostic, `ocean_mixed_layer_heat_convergence` (W m⁻²): the mixed layer's heat change from everything except the surface flux and the floor. That is transports, diffusion and the convective exchange with the deep layer, so that ρ c h₁ ΔT₁/Δt = F + that diagnostic + floor₁. The fixed-transport slab's forcing is the monthly climatology of this diagnostic from the Codron run.
- **JAX kernels:** split `OceanParameters` into switches (on/off flags, substep length), which stay compile-time constants, and numbers (ε, κ_GM, D, depths, …), which become traced inputs. Then `jax.grad` with respect to the numbers works. Parity with numba is unchanged.

**The coupling wrapper** (name is the builder's call; `CoupledSurface` below):
- **Construction:** `CoupledSurface(component, interval=timedelta(hours=1), area_type="sea")` wraps a surface `Stepper`. For a component with `couples_columns`, the wrapper builds its `build_column_model` internally.
- **Call:** the same as `DataOcean`'s, `state.update(ocean(state))`, at the same place in the step loop. That is what makes the swap one line.
  - On each call it adds the atmosphere's surface forcing to a running mean. This reuses the logic of `SurfaceForcingAccumulator`: net heat flux from the surface radiative and turbulent fluxes, plus the wind stress.
  - Each time `interval` has elapsed in `state["time"]`, it steps the wrapped component with the mean forcing over that interval.
  - It returns the component's outputs and diagnostics on `area_type` cells, with every other cell copied from the input state. Between ocean steps it returns the last values.
- **Where it is called (my call, after the builder check):** the driver calls the `ocean` line at the end of each step, after `state["time"]` advances. For `DataOcean` this gives the same SST as calling it at the start of the next step. For the wrapper it means the step just taken is accumulated first and the ocean is stepped on a coupling boundary before any checkpoint, so a checkpoint never holds a half-full flux sum. The initial SST is set once at start-up, as now.
- **State:** the ocean's prognostics live in the atmosphere state (`surface_temperature`, `deep_ocean_temperature`), so a checkpoint taken on a coupling boundary restarts the ocean exactly. Checkpoints already fall on month starts, which are on the hour.
- **Prescribed fields:** for `prescribed_heat_convergence`, the wrapper (or a small data component it holds) supplies the monthly climatology from a file. It interpolates in time with the same mean-preserving mid-month method `DataOcean` uses for SST.
- **First call:** the first call of a run has no surface fluxes yet; the wrapper must handle that without stepping on garbage.

**JAX SimCloud:**
- A JAX kernel for `SimCloud` (for example `climt/_components/simcloud/kernels_jax.py`), selected the way `CodronOcean` and CORK select theirs: a JAX array in the state selects it.
- Its numeric parameters (`qcl_val`, the critical-humidity profile settings, the stratocumulus settings) are traced inputs, not compile-time constants.
- **Tests:** parity with the NumPy kernel to round-off in float64, on random states and on a saved AMIP state, including stratocumulus columns. `jax.grad` of a scalar of the output (for example the column water path) with respect to each numeric parameter, checked against finite differences.
- The ladder runs keep the NumPy SimCloud; this kernel is for the paper and for the follow-on in §7.

**Drivers:**
- **Earth:** `examples/simcloud_test/amip_runs.py` gains `--ocean {data,slab,slab-fixed,codron}` (default `data`) and `--heat-convergence FILE` for `slab-fixed`. Everything the deleted `amip_codron.py` did moves into the wrapper and the `CodronOcean` options: initial deep-layer temperature, freezing floor, flux averaging, copy-back to sea cells. The reference copy of that driver is untracked in `~/github/climt-runs/codron-earth/examples/simcloud_test/`.
  - **Initial state (my call, after the builder check):** initial conditions are data, not part of the model. So E2–E4 start from a file written by a prep script, `scripts/experiments/ocean_ladder_start_state.py`. It takes E1's checkpoint at the start of year 2 and adds T₂ = (2/3)·annual-mean observed SST + (1/3)·271.35 K, with the annual mean taken from the SST file. The driver gains a general `--start-from FILE` (not ocean-specific). It refuses an ocean run whose start state has no `deep_ocean_temperature`.
  - **Output:** the list must be final before tagging, because adding a field later means rerunning E1. It adds daily sea-level pressure (hypsometric reduction from the lowest level, method the builder's call), 500 hPa geopotential height, ω at 500 hPa, winds at the lowest level and at 850 hPa (for remaking Giri's NCEP comparisons), the daily-mean wind stress, which the calibration demo needs, and, for ocean runs, `surface_net_downward_heat_flux`, `deep_ocean_temperature`, `ocean_mixed_layer_heat_convergence`, the convergence terms and the floor heat.
- **Aquaplanet:** `scripts/experiments/codron_aquaplanet.py` uses the same wrapper in place of its own accumulator loop. Its atmosphere stays as it was: grey LW, constant SW with α = 0.28, `SimpleBoundaryLayer(surface_fluxes="bulk")`, 360-day years. Only the ocean coupling code changes.

### 4.4 Runs

Every run comes from one local tag (for example `ocean-ladder-v1`), in a frozen worktree.

| Run | `ocean` line | Length | Averaged | Start |
|---|---|---|---|---|
| E1 AMIP | `DataOcean(sst)` | 11 yr | years 2–11 | fresh `amip_runs` state |
| E2 slab | `CoupledSurface(CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False, minimum_temperature=271.35))`, plus the heat sink (below) | 15 yr | 6–15 | E1 state at the start of year 2 |
| E3 Codron | `CoupledSurface(CodronOcean(minimum_temperature=271.35))` (Case 7b defaults), plus the heat sink (below) | 30 yr, then the pass test below; extended in 10-yr chunks to at most 60 yr | last 10 yr | E1 state at the start of year 2, deep layer from the steady-state solve (below) |
| E4 fixed-transport slab | as E2, plus `prescribed_heat_convergence=True` and the E3 climatology file | 15 yr | 6–15 | E1 state at the start of year 2; runs after E3 passes |
| E5 AMIP-q-flux slab (added 19 Dec, issue O18) | as E4, with the AMIP-diagnosed monthly q-flux file | 15 yr | 6–15 | E1 state at the start of year 2; runs after E1 |
| A1 aquaplanet slab | as E2 (transport off) | 15 yr (360-day years) | 6–15 | aquaplanet initial state |
| A2 aquaplanet Codron | as E3 | 30 yr | 21–30 | aquaplanet initial state |

- **Heat sink in E2 and E3 (Joy, 26 Dec):** the frozen atmosphere heats the observed ocean by about 24 W m⁻² over ice-free sea (22 over all sea), so E2 and E3 would settle at a climate many kelvin too warm. Both therefore lose a constant heat flux over the ice-free sea, equal to E1's mean net surface flux there over years 2–11. This is a flux correction, and every result says so.
  - `scripts/experiments/ocean_ladder_heat_sink.py --run E1 --years 2 11 --out heat_sink.nc` writes it; `--heat-convergence heat_sink.nc` applies it to `--ocean slab` and `--ocean codron`.
  - Ice-free sea is where E1's coldest climatological month is at least 0.5 K above 271.35 K. Elsewhere the freezing floor would only put the heat back.
  - E4 and E5 don't take the file. E3's `ocean_mixed_layer_heat_convergence` already includes the sink, and E5's q-flux is diagnosed from E1's flux.
  - With the sink, the global top-of-atmosphere net settles near the sink's global mean (about 16 W m⁻²), not near 0.
- **E3 spin-up (decided by Joy, 15 Dec: pass test plus a steady-state start):**
  - **Pass test:** over the last 10 years, the ocean's heat uptake (net surface flux, plus the heat sink, plus the floor heat, over sea, as a global mean) is below 0.5 W m⁻² in magnitude, and the trend of global-mean T₂ is below 0.01 K/yr. If it fails at 30 years, E3 continues in 10-year chunks and is retested, up to 60 years. If it still fails at 60, the runs stop and the drift is reported. The first condition was on the top-of-atmosphere net until 26 Dec. The sink offsets that by about 16 W m⁻², and the atmosphere's own budget doesn't close to 0.5 W m⁻² (0.83 in the AMIP year April 2005 to March 2006), so the ocean's budget is the one to test.
  - **Deep-layer start:** E3's T₂ starts at the deep layer's own steady state, from the §4.6 solve. That uses Case 7b parameters, observed monthly SST, and the monthly wind stress from E1's first year. Where the solution is below 271.35 K it is clipped to 271.35 K. Where it exceeds the annual-mean observed SST (an unstable column) it is set to that SST. The prep script writes this into E3's start file. If the solve fails to converge, E3 starts from the (2/3, 1/3) rule instead, and RUNS.md says so.
- **E4's file:** the monthly climatology of E3's `ocean_mixed_layer_heat_convergence` over E3's averaging window. The global mean is **kept** (my call), so E4's mixed-layer budget equals E3's term for term. If E3 is still taking up heat into its deep layer, that mean, less the heat sink, is the uptake, not transport. It is reported next to the transport so that the E4–E3 comparison isn't misread.
- **E5's file (Joy, 19 Dec):** the standard diagnosed q-flux, Q_m = ρ c Hs · (T_obs(end of month m) − T_obs(start of month m)) / (length of month m) − F̄_m, with F̄_m E1's monthly net surface flux over sea (years 2–11, rebuilt from its SW, LW, sensible and latent parts) and T_obs the SST curve E1 saw (DataOcean's mid-month reconstruction). Observed SST is then a steady state of E5 by construction. The global mean is kept, as for E4 (confirmed by Joy, 19 Dec): the mean, E1's net surface imbalance over sea, is reported as implied ocean heat uptake, not transport. It is a closed form, so it is a composability rung, not a differentiability demo; §4.6 stays the demo. Script: `scripts/experiments/ocean_ladder_amip_qflux.py`.
- **Cost:** at 5 threads, about 21 + 29 + 58 + 29 + 15 + 30 h, roughly 7.5 days if the runs go one after another, plus the §4.2 sweep (about 10 h). Each extra 10-year chunk of E3 adds about 19 h, so the worst case (60 years) adds 2.4 days. To be ready by mid-January, the runs must start by about 25 December.

### 4.5 Analyses (scripts in `scripts/experiments/`)

1. **Energy closure per run:**
   - global top-of-atmosphere net, surface net, ocean heat-content change and floor heat;
   - for every ocean run, the residual between surface flux plus floor and ocean heat change, which must be at round-off level.
2. **Drift:** annual global means of T_s, T₂ and top-of-atmosphere net for E2–E5, A1 and A2.
3. **SST:** bias against the observed SST for E2–E5, as zonal means and maps. E1 has zero bias by construction. E5's bias measures what the q-flux diagnosis leaves out (daily SST anomalies feeding back on the fluxes); conjecture: within 0.5 K in the zonal mean equatorward of 60°.
4. **Ocean heat transport against latitude:**
   - E3, from its convergence;
   - E4, from its prescribed forcing;
   - E5, from its prescribed forcing (E1's implied transport by construction, a check);
   - E1's implied transport, from the poleward integral of F̄ − ⟨F̄⟩ over the sea;
   - E2, which has none;
   - atmosphere transport from top-of-atmosphere minus surface, and the total.

   Together these show Bjerknes compensation.
5. **Precipitation:** zonal mean for all runs.
6. **Test against Bhatnagar et al. (2026):** A2 should have a double precipitation band across the equator and A1 a single one. If not, the paper must explain the difference between our port or atmosphere and theirs.
7. **Fixed slab against Codron:** E4's mean SST is predicted to match E3's (conjecture: within 0.5 K in the zonal mean). Larger differences mean the transport's response to the winds matters even for the mean climate.
8. **AMIP against observations:** global and zonal top-of-atmosphere net, SW, LW and cloud radiative effect against CERES. Sea-level pressure, 500 hPa height and winds against NCEP are remade from E1 (Giri's figures).
9. **The paper's listing:** the diff between two runs' `ocean` lines, taken from the shipped driver.

### 4.6 Demo: offline calibration of Codron against the AMIP run

This is for the paper's differentiability section, next to the JAX Emanuel convection. It uses E1 only, with no coupled runs. Script: `scripts/experiments/codron_offline_calibration.py`.

- **Target.** For each month m, use E1's monthly climatology (years 2–11) of the net surface flux F_m and wind stress τ_m, with the observed monthly SST T_obs,m. The transport must carry away what the atmosphere puts in, apart from the global mean, which transport cannot remove:

  annual mean of C₁(θ; T_obs,m, T₂, τ_m) − ⟨·⟩ = −(F̄ − ⟨F̄⟩)

  ⟨·⟩ is the area mean over the **ice-free cells used in the misfit** (my call, after the builder check). Both sides have their own domain mean removed, so only the *pattern* within the ice-free ocean is fitted. Without sea ice, the seasonally frozen cells lose unrealistic amounts of heat, and an all-sea mean would make the fit export heat into them. The net export from the ice-free domain is reported as an unconstrained by-product.

  C₁ is the mixed-layer convergence from Codron's Ekman/Sverdrup, eddy (GM) and diffusion tendencies. It is evaluated monthly and then averaged, because the Ekman term multiplies stress by a temperature gradient.
- **Deep layer.** T₂ (one annual field) is solved from its own steady state: the annual-mean deep-layer convergence is zero in every sea cell. Gradients pass through the solve by implicit differentiation (`jax.lax.custom_root` or equivalent).
  - Convective adjustment and the floor are left out of the offline convergence. Afterwards the script reports the cells where the solved T₂ exceeds T_obs, meaning the column would be unstable.
  - If the steady-state solve won't converge, the fallback is T₂ from E3's climatology, said plainly in the paper.
- **Fit.** The parameters are θ = (ε, κ_GM, D), fitted in log space and started from Case 7b. The misfit is area-weighted over ice-free sea cells, meaning observed SST stays at least 0.5 K above freezing in every month. The optimiser is `jax.scipy.optimize` BFGS or Gauss–Newton.
- **Report:**
  - the fitted θ against Case 7b, and the misfit at each;
  - eigenvalues and eigenvectors of the Gauss–Newton Hessian JᵀJ at the optimum, i.e. which parameter combinations the AMIP flux constrains (the result to show);
  - fitted and target implied transport against latitude.
- **What the paper must say:**
  - the target carries the atmosphere's own surface-flux errors, so fitted parameters may absorb them;
  - the comparison with observed ocean heat transport, and the coupled test with fitted parameters, are deferred to the tuning paper.
- **Before writing it up:** a literature check (/lit) on whether dynamical slab oceans have been calibrated against AMIP-implied transport before.

## 5. Order

1. **Code (§4.3), the JAX parameter split and the §4.6 steady-state solve, with tests.** The solve is on the critical path, because E3's start depends on it. JAX SimCloud is not on the critical path.
   - wrapper unit tests (averaging, stepping at the interval, other cells untouched, energy closure in a short coupled run, bit-for-bit restart at a coupling boundary);
   - `CodronOcean` option tests (floor heat, prescribed convergence: ΔT₁ = (F + q)Δt/ρch₁, the new diagnostic closing the layer-1 budget);
   - a JAX gradient test against finite differences for ε, κ_GM and D;
   - 1-day 32×16 smoke tests for all four `--ocean` choices and both aquaplanet arms;
   - the full suite in `climt-dev`.
2. **Freeze the gases and solar constant, then run the §4.2 offline Newton tuning.** Record `qcl_val`, commit and tag.
3. **Runs:**
   - E1 first.
   - Once E1's first year is done (about 2 h), the steady-state solve and the prep script write the start files.
   - Then E2, E3, A1 and A2, taking turns on the cores.
   - E4 once E3 passes.
4. **Analyses (§4.5).** The calibration demo (§4.6) can start once E1 is done.

## 6. Decided by Joy, my calls, left to the builder

**Decided by Joy (15 Dec):**
- option 2 (one-line switch) plus option 3 (same component at every rung); tuning to predict drift is a separate paper;
- freeze the atmosphere and fix the gases (option b), rerunning everything from one commit;
- no sea ice and no land snow anywhere;
- tune `qcl_val` over ice-free ocean (option ii), in the paper's own configuration, in the order freeze, tune, couple;
- add the slab run and the fixed-transport slab;
- add the offline calibration as a demo;
- E3 spin-up: a pass test with 10-year extensions up to 60 years, starting from the deep layer's steady state;
- SimCloud tuning by an offline Newton step on saved states, keeping RRTMG for the ladder; build JAX SimCloud now; the differentiable multi-parameter cloud calibration is a follow-on (option A);
- delete the old Codron Earth and aquaplanet runs and redo them.

**My calls (open to correction):**
- solar constant 1361;
- 96×48;
- ocean runs start from E1 after one year;
- the freezing floor also in the aquaplanet;
- E4's forcing from a new layer-1 diagnostic rather than the existing per-term convergences;
- run lengths;
- the 0.5 K ice-free margin;
- the calibration parameters (ε, κ_GM, D), and convective adjustment left out offline.

**Left to the builder:**
- the wrapper's name and internals;
- the interpolation code for the convergence file;
- figure styling (follow the teaching-notebook style, log-pressure axes);
- how the runs share the cores.

## 7. Effects on other work

- **Follow-on: differentiable cloud calibration (its own design, after the ladder's code).** It needs JAX SimCloud (built here), a JAX cloud-optics component turning condensate and effective radius into CORK's per-band optics (longwave optical depth; shortwave optical depth, single-scattering albedo, asymmetry), and a JAX CORK shortwave (only the longwave has one). It would calibrate several SimCloud parameters at once on §4.2's saved states. It goes in the paper if ready, otherwise in the revision. It is a demo: the ladder runs use RRTMG, and the CORK backlog already lists the Earth shortwave and McICA clouds.

- **Sea-ice plan** (`feature/sea-ice-itd`):
  - Task 6's own `coupling_interval` should use this wrapper once it exists.
  - Its coupled test (V6) needs a new start state from E3; the deleted run's checkpoint is gone.
- **The paper:** Giri's AMIP figures are remade from E1. The listing in Sect. "Putting it together" uses the shipped driver's `ocean` line.

## 8. Approaches considered

| Decision | Options weighed | Chosen, and why |
|---|---|---|
| What the hierarchy demo shows | (1) predict coupled drift from AMIP's top-of-atmosphere balance; (2) a one-line ocean swap; (3) the same component on aquaplanet and Earth; a cloud-scheme ladder | (2) + (3). Switching cloud schemes is easy in any model. (1) is a separate tuning paper. |
| Which atmosphere | (a) reuse the deleted control's (330 ppm CO₂, no other gases, old `qcl_val`); (b) freeze a corrected one and rerun everything | (b). AMIP is compared with observations, and the missing gases are several W m⁻². |
| Surface under the tuning target | (i) prescribe observed sea ice and snow in the tuning run; (ii) tune over ice-free ocean only | (ii). It needs no new components and keeps the surface out of the target. |
| How to tune `qcl_val` | a parallel sweep; an offline Newton step on saved states; end-to-end gradients (blocked: RRTMG and GFS not differentiable, and a year-mean of a chaotic run has no usable gradient, Lea et al. 2000); (B) move the ladder to CORK with clouds | Offline Newton with RRTMG, plus JAX SimCloud now and differentiable cloud calibration as a follow-on (A). (B) needs cloud optics, a JAX CORK shortwave and an Earth check before the runs, and would miss mid-January. |
| Ocean rungs | AMIP → Codron; add a no-transport slab; add a slab with Codron's mean transport fixed | All four. Slab → Codron isolates the transport; the fixed-transport slab separates the mean transport from its response to the winds. |
| Codron spin-up | (a) fixed 30 yr; (b) pass test with 10-yr extensions to 60 yr; (c) start the deep layer at its steady state | (b) + (c). |
