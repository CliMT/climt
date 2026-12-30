# Three-planet aquaplanet suite: column and GCM from one set of components

Status: draft for Joy's approval, 19 Dec 2026.

## Intent

The climt paper is organised around properties of the model (climt-paper-tasks
#59): portability, performance and extensibility to other planets, with
differentiability and composability proposed. This suite is the showcase for
extensibility. Fidelity for Earth climate research is shown elsewhere, by the
AMIP runs of the ocean ladder.

The figure shows, for each of Earth, Titan and TRAPPIST-1e, a single-column
run beside a GCM run, built from the same components. Its message: the physics
is written once per planet, and moving between a column and a GCM is a change
of grid and stepper, not a rewrite. The suite lives in `examples/`, where users
can run it and adapt it to their own planet.

## Goals

- One driver, `examples/aquaplanet.py --planet {earth,titan,trappist1e}
  --mode {column,gcm}`, that builds the same physics for both modes.
- Per planet, only these differ: the atmospheric profile
  (`load_atmospheric_properties`), the SOCRATES spectral files, the insolation
  geometry, the slab's liquid, and the initial state.
- Every gas amount comes from `get_default_state`, which reads it from the
  active profile (Joy, 19 Dec). No script sets a gas by hand. A profile states
  its composition in a `[composition]` section of dry-air mole fractions; gases
  it does not list keep climt's defaults (Earth's; zero for SOCRATES's optional
  trace gases).
  The component list and the driver code are the same for all three.
- The column and the GCM of a planet start from the same initial profile and
  run for the same simulated length, so their differences come from the
  dynamics alone.
- A figure script that draws, per planet, the column's temperature and
  condensible profiles over the GCM's global mean, and the GCM's zonal-mean
  zonal wind.
- The lines that differ between the two modes are short enough to quote in
  the paper.

## Non-goals

- A realistic or converged climate for each planet. Titan's lower troposphere
  takes centuries to equilibrate; its panel shows a spin-up of stated length.
- Validation against observations or other models. TRAPPIST-1e follows the
  THAI Hab1 protocol, so a comparison with THAI is possible, but it is not
  part of this suite.
- Haze on Titan, sea ice, seasons, topography, tuning SimCloud per planet.

## Anti-goals

- Per-planet branches in the driver beyond the planet table. If a planet needs
  its own component, the claim of the figure fails; record why instead of
  hiding it in code.
- A hand-rolled column driver. The column is the real components on a 1 × 1
  grid with `CoupledSurface`, as in the existing column examples.

## Constraints found

1. **Branches.** The slab (`CodronOcean` with its transports off, stepped by
   `CoupledSurface`) exists only on the ocean-ladder → sea-ice-itd stack. The
   condensible generalisation that Titan needs (Emanuel, `GridScaleCondensation`,
   `SurfaceSpecificHumidity` and others following methane) and the fixes from
   this session (q_s capped at 1 where e_s ≥ p; SOCRATES trace gases at zero
   in `get_default_state`) are on `fix/emanuel-condensible-threshold`. Neither is
   on develop. The suite branch must contain both.
2. **The slab and methane.** `CodronOcean` takes `sea_water_density`,
   `sea_water_heat_capacity` and `minimum_temperature`, so a liquid-methane slab
   needs no new code, but this has never been run. `bulk_fluxes` takes its latent
   heat from `latent_heat_of_condensation`, and `CoupledSurface` its surface
   humidity from `SurfaceSpecificHumidity`; both must be checked to follow the
   active condensible after the merge.
3. **Time step.** GFS has a rest-state instability (a separate investigation is
   running): at T24 a 30-minute step blows up a resting Titan atmosphere; 15 minutes
   holds for at least 60 days. The TRAPPIST-1e column example found that the
   Emanuel stack needs 5 minutes. The suite uses one step per planet, the same in
   both modes.
4. **Spectral files.** The Titan files (`sp_lw_10_dsa_titan`, `sp_sw_14_dsa_titan_sun`)
   come from SOCRATES 25.11's `examples/titan` and are not in climt's download
   manifest, so a user cannot fetch them yet. The TRAPPIST-1e files
   (`sp_lw_17_trappist1e`, `sp_sw_42_trappist1e`) are in the manifest. Earth uses
   the packaged GA9 files. Titan's files have no cloud blocks.
5. **Titan's dry air.** The Titan profile's dry air contains 5% CH4 (27.4 g/mol).
   In a moist run methane is the tracer, so it would be counted twice; the GCM
   script currently overrides dry air to N2 with 0.1% H2 (27.99 g/mol) and sets
   N2 and H2 by hand. Both move into `titan.toml`.
6. **Cost.** At T24 the Titan GCM takes ~4.7 s per Earth day at a 15-minute step.
   A 5-minute step triples that.

## Approaches

- **A. A slab on all three planets, the same components everywhere (chosen by
  Joy).** Both modes step the slab through `CoupledSurface`. TRAPPIST-1e matches
  THAI Hab1. Each column finds its own surface temperature, which takes longer.
- **B. The best surface per planet:** fixed SSTs for Earth (APE), a slab for
  TRAPPIST-1e, a fixed surface for Titan. More comparable with published runs, but
  the component lists differ, which weakens the claim, and TRAPPIST-1e has no
  observed surface temperature to prescribe in its column.

## The design

### Components (the same for every planet)

- Radiation: `SocratesShortwave` and `SocratesLongwave`, each in an
  `UpdateFrequencyWrapper` (1 hour).
- Convection: `EmanuelConvectionPython`, which follows the active condensible.
  The Fortran `EmanuelConvection` has water built in.
- Large-scale condensation: `HuangCondensation`, with mixed-phase saturation (Joy, 20 Dec: Huang everywhere; `GridScaleCondensation` is liquid-only).
- Clouds: `SimCloud`, which follows the active condensible, giving cloud
  fraction and condensate to SOCRATES (Joy, 19 Dec). On Titan it makes methane
  clouds that the radiation cannot see: the DSA Titan spectral files have no
  cloud optics, so SOCRATES runs `clear_only` there. SimCloud's `qcl_val` stays
  at its Earth default on all three planets, untuned.
- Boundary layer: `StableBoundaryLayer()` (Louis 1979, Shijil Amin's scheme;
  Joy, 20 Dec), which computes the surface fluxes itself. The simple boundary
  layer decouples from the surface in very cold, stable air.
- Surface: `CoupledSurface([Surface(CodronOcean(...transports off...), where="ocean",
  fluxes="state")])`, with the planet's liquid density and heat capacity, and a
  freezing floor (`minimum_temperature`) at the freezing temperature of the
  planet's condensate: 271.35 K for sea water, Titan's CH4–N2 freezing point
  (80 K, never reached at ~90 K) for methane (Joy, 19 Dec). No sea ice. The heat
  the floor adds is reported (`ocean_freezing_floor_heat_flux`) and plotted, so
  the energy it injects, largest on TRAPPIST-1e's night side, is visible.
- GCM only: `GFSDynamicalCore` at T24 (80 × 40, 25 levels).

### Per planet

| | Earth | Titan | TRAPPIST-1e |
|---|---|---|---|
| profile | `earth` | `titan` (dry air N2 + H2) | `trappist1e` |
| spectral files | GA9 (packaged) | SOCRATES 25.11 DSA Titan | THAI 17/42 bands |
| gases (from the profile via `get_default_state`) | climt defaults (CO2 330 ppm) | `titan.toml`: N2 0.999, H2 0.001; radiation CH4 from the tracer each step | `trappist1e.toml`: N2 0.9996, CO2 400 ppm, O2 0 (THAI Hab1) |
| insolation | diurnal-mean equinox, S = 1361 W m⁻² | diurnal-mean equinox, S = 14.9 W m⁻² | fixed substellar point, THAI Hab1 instellation |
| slab liquid | sea water | liquid CH4 (ρ ≈ 450 kg m⁻³, c ≈ 3400 J kg⁻¹ K⁻¹) | sea water |
| clouds in radiation | SimCloud's, max-random overlap | none (`clear_only`: no cloud optics in the files) | SimCloud's, max-random overlap |
| freezing floor | 271.35 K | 80 K (inactive) | 271.35 K |

The column's insolation is the planet's global mean, S/4 for all three
(for TRAPPIST-1e the whole planet, night side included), with the same
zenith-angle convention as the existing column examples.

### Driver

`make_physics(planet)` returns the component list; `make_state(planet, grid)`
returns the initial state on any grid. The GCM hands the list to
`GFSDynamicalCore`; the column steps it with an `AdamsBashforth` for the tendency
components, then the boundary layer, then `CoupledSurface`, as in
`trappist1e_column_moist.py`. Output: daily zonal means (GCM) and daily profiles
(column) to netCDF in `--out`.

### Figure

`examples/aquaplanet_figure.py` reads the six files and draws three rows (one per
planet): the column's temperature and condensible profiles against log pressure
over the GCM's global mean, and the GCM's zonal-mean zonal wind.

## Calls made in writing this up (Claude's, for Joy to check)

- **Branch:** a new `feature/aquaplanet-suite`, from `feature/sea-ice-itd` with
  `fix/emanuel-condensible-threshold` merged in. Nothing is pushed.
- **Time step:** one per planet, the same in both modes; the builder starts at
  30 minutes and drops to 5 if Emanuel blows up, as the TRAPPIST-1e column did.
  (The 15-minute limit in constraint 3 was gfs_dynamical_core v0.3.1 stepping
  gravity waves explicitly; v0.3.2 restores the semi-implicit default.)
- **Titan's dry air:** `titan.toml` becomes N2 + 0.1% H2 (27.99 g/mol,
  R_d = 297.1 J/kg/K): methane is the profile's condensible, so it is no longer
  counted in dry air. The dry column example (CORK, methane premixed in the
  tables) sees R_d change from 303.4 to 297.1.
- **Earth CO2:** climt's default, 330 ppm (from `get_default_state`).
- **Gas defaults and reset:** gas amounts are quantities, not physical
  constants (Monteiro et al. 2018, Fig. 5: physical constants go through
  sympl's constants API, algorithmic parameters to the constructor, and model
  quantities to climt's registry). A profile's `[composition]` therefore
  never reaches sympl: the loader pushes it onto a climt-side overlay of
  `default_values`, and `reset_atmospheric_properties` pops it. A
  `[composition]` key that is not a registered quantity is an error at load,
  so a second name for a gas already in the registry (such as
  `mole_fraction_of_h2_in_air` beside `mole_fraction_of_hydrogen_in_air`)
  cannot creep in.

## Left to the builder

- The THAI Hab1 numbers (instellation, slab depth, albedos, rotation period)
  from Fauchez et al. (2020), and the TRAPPIST-1e substellar zenith angle.
- Run lengths, chosen so all six runs together fit in about a day on this machine.
- Whether `CodronOcean` and `bulk_fluxes` follow methane after the merge, and
  the fix if they do not (the generalisation pattern of fafdfc95).
- Adding the Titan spectral files to the release manifest (with W10).
