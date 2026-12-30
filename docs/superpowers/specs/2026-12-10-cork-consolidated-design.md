# CORK consolidated design: a valid alternative to RRTMG

**Date:** 2026-12-10
**Status:** Design. Awaiting builder check and approval before writing-plans.
**Supersedes:** `2026-06-01-cork-ozone-lw`, `2026-06-03/04-cork-co2-adjustable-hifi-earth-lw`,
`2026-06-16-cork-table-optimizer`, and Tasks 10–11 of `2026-04-20-cork-radiation-phase4`
(specs and plans). Each gets a one-line header pointing here.
**Freeze:** this is the last CORK work before the climt paper release (v0.32.0 proposed).
No CORK work outside this plan until the freeze.

## Goal

CORK becomes a valid alternative to RRTMG, which means four things, each with a test:

1. **Drop-in swap.** `CorkLongwaveRadiation` / `CorkShortwaveRadiation` read RRTMG's
   input names for gases and clouds. Replacing RRTMG by CORK in a model needs no other
   change to the state.
2. **Accurate in one column, clear-sky and all-sky.** Against line-by-line (LBL), CORK's
   error is no worse than about 2× RRTMG's own error on the same profiles (the bar, Stage 1).
3. **Close to RRTMG's climate** in an aquaplanet GCM (climt GFS core; ideally also
   against Giri's T42 full-physics run).
4. **No slower than RRTMG** per radiation call on the same grid (numba path).

## Build order: measure first

The bar is measured before any table is built, so that every later step is accepted or
rejected against a number, not against a judgement of "close enough".

| Stage | Builds | Gate to leave the stage |
|---|---|---|
| 1. Reference harness | LBL truth + RRTMG's distance from it, on a fixed profile set | The bar table exists, cached, reproducible in CI |
| 2. Clear-sky tables | LW O₃; new Earth SW table (more bands, O₃, CO₂, O₂); both built by the optimizer | CORK clear-sky within the bar, LW and SW |
| 3. Clouds | SimCloud in climt; cloud optics from water paths; McICA in LW and SW | All-sky within the bar on references B, C, A |
| 4. GCM + speed | Aquaplanet CORK vs RRTMG; timing | Climate and speed criteria below |

Stage 2 cannot start before Stage 1, because the optimizer's accept test *is* the bar.
Stage 3 depends on Stage 2 only through the band set: cloud optics are re-binned to
whatever bands the optimizer chose, so the cloud-optics builder runs in the same pipeline
as the gas table and is regenerated with it.

## Where things stand (checked against the repo on 2026-12-10)

- **Done, no further work:** the 14-band LW table with the decoupled log-X H₂O continuum
  and the runtime CO₂ axis (10–10000 ppm) is the shipped default `earth_low_res_lw`
  (14 bands × 8 g-points, verified in the file). The grey-limit test exists
  (`tests/test_grey_limit.py`). The 2026-12-09 audit listed these as open; it was wrong.
- **LW open:** no O₃ anywhere in CORK; the table builder has no cross-section path.
- **SW open:** Earth SW table is 3 bands (3250–30000 cm⁻¹) × 2 g-points, H₂O + Rayleigh
  only, CO₂ fixed at 376 ppm, no O₃, no O₂. Solver: RRTMGP two-stream
  (Meador–Weaver + adding), which stays.
- **Clouds open:** CORK accepts only user-supplied per-band τ, ω, g. No cloud optics,
  no overlap, no McICA.
- **Optimizer:** spec and plan only, no code.
- **Phase-4 Task 10 (RFMIP subset):** not done. **Task 11 (g-point convergence):**
  dropped. Its premise, that more g-points converge to LBL, contradicts the settled
  result that the error is set by band inhomogeneity, not g-point count.

## Stage 1: reference harness and the bar

### Profiles

- **RFMIP-IRF present-day subset.** RFMIP ships 100 sites with LBLRTM reference fluxes
  (Pincus et al. 2016, 2020). Take about 12 sites spanning tropical, mid-latitude,
  polar, wet and dry, plus the 2×CO₂ and 4×CO₂ perturbation experiments at those sites
  for forcing. The RFMIP files are downloaded when Stage 1 starts. Using published LBLRTM fluxes as a second truth checks our own
  linepyline truth.
- **climt's two fixed columns** (`forward_profile.npz`, moist and dry), so that the
  numbers continue the band-refinement campaign's record.

### Truth

- **LW:** linepyline radiative transfer per profile (HITRAN 2024 lines + MT_CKD 4.3),
  at D = 1.66, the diffusivity both CORK and RRTMG use. Fluxes on every interface, so
  heating rates come out directly (this closes the optimizer spec's deferred
  heating-rate gate).
- **SW:** monochromatic, home-made. Gas absorption per wavenumber from linepyline (H₂O,
  CO₂, O₂ lines; H₂O continuum), O₃ UV/visible cross-sections, Rayleigh, then CORK's own
  two-stream solver run at each wavenumber and integrated against the solar spectrum.
  Because the solver is the same in the truth and in CORK, CORK's measured SW error is the
  k-distribution error alone; RRTMG's measured error contains its own solver's
  difference as well. The spec accepts this asymmetry and reports it next to the SW bar.
  On the RFMIP sites the published LBLRTM SW fluxes give a check that does not share
  the solver.
- **Solar spectrum and TSI** set to RRTMG's for every comparison, so a spectrum
  difference is not counted as an error.

### Metrics and the bar

For each profile: TOA upward LW and SW, surface downward LW and SW, heating-rate RMSE
in the troposphere and in the stratosphere separately (K/day), and instantaneous
2×CO₂ and 4×CO₂ forcing at TOA and tropopause.

For each metric m, the target is

  |CORK − LBL|ₘ ≤ max(2 · |RRTMG − LBL|ₘ, floorₘ),

averaged as RMS over the profile set and also checked at the worst profile. The floor
stops a metric on which RRTMG happens to be near-exact from making the target
impossible. Floors (approved 2026-12-10): 1 W/m² for fluxes, 0.1 W/m² for forcing,
0.1 K/day for heating rates.

### Deliverable

`scripts/cork_reference/`: build truth in the linepyline env, run RRTMG and CORK in
the climt env, write a cached `bar.npz` and a markdown bar table. A CI test reads the
cached truth and checks that the current shipped tables still meet the bar, so CI
never needs linepyline.

## Stage 2: clear-sky tables

### LW ozone

As in the superseded ozone spec (option 1): O₃ is a second, additive gas with its own
`k_O3(T, p)`, scaled by the runtime O₃ amount, `τ = τ_air + k_O3 · m_O3`. Input
`mole_fraction_of_ozone_in_air`, the same name and units as RRTMG. Tables without O₃
behave exactly as today. The 9.6 µm band already sits between the 980 and 1080 cm⁻¹
edges of the current 14-band set.

### New Earth SW table

- **Absorbers:** H₂O (lines + continuum, runtime axis as in LW), CO₂ (runtime axis,
  same nodes as LW so a forcing experiment changes both consistently), O₃ (additive gas,
  UV/visible cross-sections: Hartley, Huggins, Chappuis), O₂ (premixed background),
  Rayleigh.
- **Bands:** chosen by the optimizer, starting from RRTMG-SW's 14 bands
  (820–50000 cm⁻¹) as the seed. CORK SW today starts at 3250 cm⁻¹; the new table
  must cover the near-IR down to where RRTMG starts.
- **Cross-section path in the table builder:** new, shared by LW O₃ and SW O₃. Source
  of the O₃ cross-sections: **both** HITRAN cross-sections and Serdyuchenko et al.
  (2014) are built into the truth. The SW O₃ heating rate and surface UV flux are
  compared between the two. If they differ by less than the bar, keep Serdyuchenko
  (temperature-dependent, covers Hartley–Chappuis). If they differ by more, the
  difference is reported as an uncertainty in the truth, and the bar for those metrics
  is widened by it.

### The optimizer

As specced on 2026-06-16 (band edges and count are the knobs, ngpt is not, the window
band is not split, continuum decoupling is the moist lever), with three changes:

1. The accept test is the Stage-1 bar over the whole profile set, LW and SW, fluxes
   and heating rates, instead of a single 5 W/m² OLR threshold.
2. SW support: the same loop, with the band residual taken from the SW truth.
3. O₃ is in both truth and table from the start, so the bands are chosen with O₃
   present.

### Gate

All Stage-1 metrics within the bar, clear-sky, LW and SW, on the shipped tables.

## Stage 3: clouds

### SimCloud in climt

Bring in Giri's `simcloud_core` + `SimCloud` (diagnostic) from
`~/github/other_libs/simcloud_scripts/component.py`, credited to Giri and to
Liu et al. (2021). `SimCloudCondensation` comes along as an optional Stepper. Its
outputs are renamed to RRTMG's cloud inputs: `cloud_area_fraction_in_atmosphere_layer`,
`mass_content_of_cloud_liquid_water_in_atmosphere_layer`,
`mass_content_of_cloud_ice_in_atmosphere_layer`, `cloud_water_droplet_radius`,
`cloud_ice_particle_size`. So SimCloud feeds RRTMG and CORK alike, which the GCM
comparison needs.

Two bugs in `simcloud_core`, both checked on 2026-12-12 and both fixed on import:

- **LCL constants.** Romps (2017), as coded in ISCA's `lcl.F90`, uses c_vv = 1418 in
  the b term and c_pv = c_vv + R_v = 1879 in the moist heat capacity. The Python has
  1879 in b and R_v/ε = R_v²/R_d ≈ 740 in c_pm. Together they raise the LCL by 10–50 m
  (about 5–7%).
- **Moist lapse rate in z_inv.** Park & Shin (2019, Sect. 2.1, Eq. 4) define Γ₇₀₀ and
  Γ_DL as the moist-adiabatic gradient of θ, ∂θ/∂z, which increases with T. ISCA's
  (g/c_p)·(1 − R) is that quantity. The Python uses (g/c_p)·R, the moist lapse rate of
  T, which decreases with T. At 700 hPa they agree near 280 K and differ by about 40%
  at 270 K and 290 K. Fix: use ISCA's form.

### Cloud optics

Per-band τ, ω, g from liquid and ice water paths and particle sizes, using **the same
parameterizations RRTMG uses** (Hu & Stamnes liquid; Fu ice, per climt's RRTMG
settings), re-integrated to CORK's bands by the table builder at high spectral
resolution. The same physics as RRTMG means reference A tests only the gas optics,
solver and McICA, not a choice of cloud optics. Stored as a cloud-optics file next to
each gas table and regenerated with it. The existing user-supplied τ/ω/g inputs stay
and override the computed optics when given.

### McICA

A subcolumn generator with the overlap climt's RRTMG uses (maximum-random), one
subcolumn per g-point, as in RRTMG. Random numbers come from a counter-based generator
keyed on (column, time step), so runs are reproducible and the later JAX port needs no
change of design. The same generator serves LW and SW.

### All-sky references, in order

- **B, home-made all-sky truth.** Stage-1 truth plus cloud optics per wavenumber, run
  through CORK's two-stream at each wavenumber, averaged over the exact independent
  column approximation (ICA). The target is the Stage-1 bar formula, with RRTMG run on the
  same clouds as the comparison.
- **C, McICA converges.** The mean of N McICA calls tends to the exact ICA flux, with
  error falling as 1/√N. This tests the generator and the sampling, separate from the
  optics.
- **A, CORK vs RRTMG** with the same SimCloud clouds and RRTMG's cloud optics on a set of
  cloudy columns. Reported, no separate threshold: B already holds both to the bar.

## Stage 4: GCM comparison and speed

- **Aquaplanet:** `examples/gmd_aquaplanet.py` stack (GFS core, Emanuel, SimplePhysics)
  plus SimCloud, run with RRTMG and with CORK. Compare zonal-mean T, OLR, absorbed SW,
  LW and SW cloud radiative effect, and precipitation. Acceptance criteria (open item 4)
  (approved 2026-12-10): the CORK–RRTMG difference is no larger than twice the spread
  between two RRTMG runs that differ only in initial noise.
- **Giri's T42 full-physics run:** a bonus comparison, not a gate. It will be done.
- **Speed:** wall-clock per LW and SW call on the aquaplanet grid, CORK vs RRTMG, numba
  on. CORK ≤ RRTMG. More SW bands and McICA raise the cost, so timing is measured at the
  end of Stage 2 and again at the end of Stage 3, not only at the end.

## Drop-in interface

| Quantity | Name (shared with RRTMG) | New in CORK |
|---|---|---|
| H₂O | `specific_humidity` | no |
| CO₂ | `mole_fraction_of_carbon_dioxide_in_air` | SW only |
| O₃ | `mole_fraction_of_ozone_in_air` | LW and SW |
| Cloud fraction | `cloud_area_fraction_in_atmosphere_layer` | yes |
| Liquid / ice water | `mass_content_of_cloud_{liquid_water,ice}_in_atmosphere_layer` | yes |
| Particle sizes | `cloud_water_droplet_radius`, `cloud_ice_particle_size` | yes |

Gases RRTMG takes but CORK bakes into the premixed background (CH₄, N₂O, CFCs) are
accepted and ignored, with a one-time warning if they differ from the baked values.
Without the warning, a forcing experiment on those gases would change nothing and
nothing would say so.

## Testing

- Unit: cross-section path, O₃ interpolation, cloud-optics re-binning, subcolumn
  generator (fractions and overlap statistics), SimCloud core against the handoff's
  reference outputs (with the two bug decisions applied).
- Regression: tables without O₃, without clouds, and the user-τ cloud path give today's
  fluxes exactly.
- Bar: the CI test on cached truth (Stage 1), extended to all-sky reference B.
- JAX parity tests for the LW kernels stay green; new SW/cloud code is numba-only in
  this plan.

## Out of scope

- JAX column build and JAX aquaplanet: they follow this plan (see the backlog).
- Porting RRTMG's SW solver (reftra/vrtqdr): decided against.
- Non-Earth tables (Mars, Venus, Titan, TRAPPIST-1e) are left as they are.
- Line-side log-X interpolation for H₂O lines.

## SOCRATES Phase 3 outcomes (2026-12-14)

SOCRATES Phase 3 (plan `docs/superpowers/plans/2026-12-14-socrates-phase3-cork-band-edges.md`, results in `debug_data/socrates_phase3/REPORT.md`) changed the shipped CORK tables and code:

- SW solar source: no longer divided by ngpt (b8d8dbac); titan_sw rescaled.
- Tables: new Mars tables, and Hab1/Hab2 rebuilt, on recipe R (422bd27a).
- H₂O axis: k is interpolated geometrically, k = exp((1−f)·ln k₀ + f·ln k₁), falling back to linear where a node has k = 0 (b907c934). H₂O grids are finer: Hab1 13 nodes, Mars 9 (77406860), Earth LW 10 (2a7c3c4a); the tour was regenerated on the Earth table.
- g-points: g8 is the shipped default for LW and SW on all three planets (a17cf087). g4 was measured and rejected; numbers in the plan, Task 8.
- Band by band against SOCRATES (acc9336b): SOCRATES's CO₂–CO₂ continuum, which CORK lacks, explains Hab2's continuum bands. The CO₂ line cut-off and the minor CO₂ isotopologues remain open and go to stage 3 of the unified spectral builder.
- `get_default_state` sizes band dimensions from the components passed, so RRTMG after CORK no longer fails (23e90401).

## Decisions (2026-12-10)

- Bar floors approved as proposed.
- O₃ UV/visible: build both data sets and compare (Stage 2).
- Giri's code moves into climt with credit; agreed.
- Aquaplanet rule approved; Giri's T42 run is a bonus comparison.
- RFMIP data fetched when Stage 1 starts.
- SimCloud: both bugs fixed when the code comes into climt (checked 2026-12-12).

## Open items for the user

None.
