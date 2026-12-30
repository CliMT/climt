# `CoupledSurface` for every surface type: design

Date: 2026-12-16. Branch `feature/ocean-ladder` (Task 6b of `docs/superpowers/plans/2026-12-15-ocean-ladder.md`).
Decisions marked **(Joy)** were made by Joy in the design conversation; **(my call)** marks the
designer's proposals, which Joy can overturn.

## 1. Intent

One object, `CoupledSurface`, owns every surface model of a run: whatever is under the
atmosphere in each cell (ocean of any kind, land of any kind, land ice, and later sea ice over the
ocean). The driver calls it once per atmosphere step, and the atmosphere never steps a surface
model itself. **(Joy)**

Why:
- **SecondBEST.** It computes its own sensible and latent fluxes, drag coefficients and albedos.
  So flux calculation has to belong to the surface model, not to a component inside the
  atmosphere, as `BucketHydrology` does today for every cell.
- **Any configuration (Joy).** The same object must handle an aquaplanet, a slab ocean with land
  of any kind, and an ocean with slab regions, land and sea ice. No surface may have its own path
  through the driver.
- **Different rates.** Each surface model steps at its own interval (ocean hourly, land and land
  ice every atmosphere step, soil moisture possibly faster).
- **The ladder.** It must land before Task 9 tunes `qcl_val`, because it changes the
  atmosphere's surface coupling (§7).

## 2. Goals, non-goals, anti-goals

Goals:
- G1. Any set of surface models, each owning a set of cells, stepped at its own interval,
  merged into one return. The configurations in §6 are all built by constructor arguments alone.
- G2. Exact energy and water exchange at the interface every atmosphere step: the turbulent
  fluxes the boundary layer applies over a step are the same numbers the surface models are
  forced with over that step.
- G3. A surface model that computes its own fluxes (`BucketHydrology`, SecondBEST) supplies them
  on its cells. Every other model gets one shared bulk formula.
- G4. Sea ice over the ocean in the same cells (the thickness-distribution component of
  `feature/sea-ice-itd`) fits without changing `CoupledSurface` (§5.6). It is tested here
  with stubs.
- G5. The one-surface form of Tasks 3–6 (`CoupledSurface(component, interval, area_type,
  prescribed)`) keeps its behaviour bit for bit, and so does the grey aquaplanet driver.
- G6. A checkpoint taken when `state_on_boundary()` is true restarts every surface model exactly.

Non-goals:
- Changes to `SimpleBoundaryLayer` for SecondBEST, such as its drag coefficients for momentum,
  or roughness. **(Joy: "we'll see if we need modifications to SBL")** Momentum stays with
  the boundary layer's own drag, and so does the wind stress the ocean gets.
- Fractional surface types within a cell (land and sea in one cell). Each cell has one owner at
  the top. Sea ice handles open water inside itself (sea-ice spec §5.4).
- Implicit coupling of surface temperature and boundary layer (a joint solve).
- The sea-ice component itself, and SecondBEST in the Earth driver.

Anti-goals (failures even if it runs):
- A cell owned by no surface model, or by two at the top, without an error.
- A surface model stepped on fluxes other than those the atmosphere applies (the lag of §3).
- Ocean-specific or land-specific code in the driver beyond the lines that build each surface.
- A change to the ladder rungs that is not the same for all of them.

## 3. How it works today

- `BucketHydrology` runs inside the GFS dycore (`TimeDifferencingWrapper`,
  `amip_runs.py:821`). It does two jobs:
  - it computes sensible heat, latent heat and evaporation for **every** cell (sea and land
    ice included);
  - it steps soil moisture and surface temperature on `land` cells only.
- `SimpleBoundaryLayer(surface_fluxes='external')` applies `surface_upward_{sensible,latent}_
  heat_flux` from the state.
- GFS gives every component in its list the same start-of-step state and does not pass
  diagnostics from one component to the next (`sympl` `ImplicitTendencyComponentComposite`).
  So in step n the boundary layer applies the fluxes the bucket computed in step n−1, while the
  bucket steps the land with its step-n fluxes. Energy balances only summed over many steps.
- `LandIceColumns` (driver class, `amip_runs.py:691`) steps `LandIce` on `land_ice` columns
  after the dycore, every step. It reads the previous step's fluxes, keeps its column
  temperatures in the state, and writes surface temperature, albedos and ground heat flux by
  mutating the state.
- The ocean (`CoupledSurface`, Task 3) runs after the time advance. It accumulates the
  state's net downward heat flux and stress and steps hourly.
- `SurfaceSpecificHumidity` (Huang saturation) runs inside the dycore as a diagnostic.
- The grey aquaplanet uses `SimpleBoundaryLayer(surface_fluxes='bulk')`, which computes and
  applies the fluxes implicitly itself, and has only sea.
- The constants differ:
  - Bucket's latent heat is 2.26e6 J kg⁻¹, while the boundary layer converts latent heat flux
    to moisture flux with climt's `latent_heat_of_condensation`;
  - `climt/_core/surface_fluxes.py:bulk_fluxes` hard-codes cp = 1004 and L = 2.5e6, and its
    `evaporation_rate` is not a mass flux.
- Existing surface components differ in kind:
  - `BucketHydrology`, `SecondBEST`, `LandIce`, `SeaIce`, `IceSheet` and `CodronOcean` are
    `Stepper`s;
  - `DataOcean` is a `DiagnosticComponent`;
  - `SlabSurface` is a `TendencyComponent`.
  
  Bucket and SecondBEST compute their own turbulent fluxes; `LandIce`, `SeaIce` and
  `SlabSurface` take them as inputs; `CodronOcean` takes the net heat flux. `CodronOcean`'s
  domain is `area_type == "sea"`; `LandIce`'s is `land_ice` or `land`.

## 4. Approaches

- **A. `CoupledSurface` inside the GFS list**, as one tendency component that sends each cell to
  its model. Each model computes its own fluxes, and GFS advances the surface fields by forward
  Euler.
  - For: it plugs into any host that takes tendency components.
  - Against: the lag of §3 stays, so there is no per-step closure. Slower models become zero
    tendencies with a jump. The surface cannot see this step's radiation, precipitation or
    boundary-layer state.
- **B. `CoupledSurface` after the dycore, for every surface (chosen, Joy).** After each
  dycore step it computes the fluxes from the new atmosphere and the current surface. It forces
  each model with them, at that model's own interval, and returns the merged result. The
  boundary layer applies those fluxes on the next step, over the same Δt, so G2 holds exactly.
  Different rates and restarts work as they already do for the ocean, and `build_column_model`
  takes steppers, so column runs work too.

## 5. Design

### 5.1 Construction

```python
surface = CoupledSurface([
    Surface(ocean,                     where="sea",      interval=timedelta(hours=1)),
    Surface(BucketHydrology(...),      where="land"),
    Surface(LandIceSurface(...),       where="land_ice"),
])
```

`Surface(model, where, interval=None, fluxes="bulk", prescribed=None, over=None, name=None, state_names=None)`
- `model`: a `Stepper`, a `DiagnosticComponent` (its diagnostics replace the state's values, as
  for `DataOcean`) or a `TendencyComponent` (forward Euler over `interval`). **(my call)**
- `where`: the cells it owns. One of:
  - an `area_type` value;
  - a tuple of `area_type` values;
  - a boolean array on the state's horizontal grid;
  - a callable `state -> boolean array`, evaluated once on the first call.
- `interval`: `None` means every call. Otherwise a `timedelta` that divides one day, as now.
  The atmosphere step must divide it.
- `fluxes`: where its turbulent fluxes come from (§5.3).
- `prescribed`: `{input name: MonthlyClimatology}`, as now.
- `over`: the `name` of another `Surface` this one lies on top of (§5.6).
- `name`: defaults to `where` when that is a string. Names must be unique, so two surfaces on
  the same cells (configuration 7) must be named. **(my call)**
- `state_names`: `{model field name: state field name}`, a renaming of the model's fields to
  and from the state. It defaults to no renaming, and to
  `{"surface_temperature": "sea_surface_temperature"}` for a surface with another `over` it
  (§5.6). **(my call)**

Checks on the first call:
- every cell has exactly one top owner, where top means not named in another surface's `over`;
- `where` masks are static.

Both raise `ValueError` naming the cells.

The one-surface form `CoupledSurface(component, interval, area_type, prescribed)` stays and
keeps its current behaviour exactly (G5). That includes reading the turbulent fluxes from the
state, its first-call rule, and cells outside `area_type` copied from the state. **(my call)**
New behaviour comes only through the list form.

### 5.2 One call

The driver order is unchanged: instellation, dycore, `state["time"] += dt`, then
`state.update(surface(state))`. Each call does the following:
1. Computes `surface_specific_humidity` from the current surface temperature (Huang, as
   `SurfaceSpecificHumidity`). It moves out of the dycore in the Earth driver.
2. Computes the turbulent fluxes for every top surface on its cells (§5.3), from the
   atmosphere just computed: lowest-level wind, temperature, humidity and density, plus
   precipitation from the step just taken.
3. Adds to each surface's running sum its forcing on its cells:
   - net downward heat flux, radiative from the state plus the turbulent fluxes from step 2;
   - stress from the state;
   - precipitation rates, and evaporation where the model needs it.
   
   Models that compute their own fluxes are stepped on the atmospheric inputs themselves. For
   them, the sum holds the atmospheric fields their inputs need: time means over the interval,
   or the last value for an interval of one call (§9).
4. Steps every surface whose interval ends at this time, bottom surfaces after the ones over
   them (§5.6).
5. Returns, merged by owner:
   - `surface_temperature` and the four RRTMG albedos, where a model produces them;
   - the turbulent fluxes of step 2, which the boundary layer applies on the next step;
   - every model's prognostic outputs and diagnostics.
   
   Each field is written on its owner's cells. Other cells come from the state, or are 0 for
   new fields. Nothing returned aliases the state.

The fluxes of step 2 use the surface temperature from before step 4. The surface model and the
boundary layer therefore use the same numbers for the same Δt: G2 holds by construction, and
is tested.

`prime(state)` adds nothing and steps nothing. The driver calls it once before the loop of
every run. **(my call: an explicit call, not the one-surface form's "all radiative fluxes are 0"
rule)**
- If the state already holds every flux the wrapper returns (a restart, or `--start-from` a
  checkpoint written with this coupling), `prime` returns them unchanged. In a continuous run
  those fluxes were computed from the surface temperature *before* the boundary step, so
  recomputing them from the restored, post-step temperature would change the first atmosphere
  step after every restart.
- Otherwise (a fresh run), it evaluates the `DiagnosticComponent` surfaces (`DataOcean`'s first
  SST, which the driver does by hand today), then computes and returns steps 1, 2 and 5.
- `prime(state, recompute=True)` forces step 2, for a start file whose fluxes came from another
  coupling.

### 5.3 Fluxes per surface

`fluxes=`:
- `"bulk"` (default): the shared bulk formula with β = 1:
  - sensible heat ρ cp C |U| (Ts − T₁);
  - evaporation as a mass flux ρ C |U| (qs − q₁);
  - latent heat L times that mass flux, with C = 0.0011.
  
  It uses climt's constants: `latent_heat_of_condensation`, the one the boundary layer
  converts with, and `heat_capacity_of_dry_air_at_constant_pressure`. On sea cells, with the
  same constants, it must be bit-identical to `BucketHydrology`'s formula. `bulk_fluxes` is
  fixed to be that formula: mass-flux evaporation, constants from climt. Its existing callers
  (`DataOcean(compute_fluxes=True)`) are checked. **(my call)**
- `"model"`: the model's own diagnostics `surface_upward_{sensible,latent}_heat_flux` (and
  `evaporation_rate`). This is for `BucketHydrology` and SecondBEST.
- `"state"`: read from the state, as the one-surface form does. This is for an atmosphere that
  computes its own fluxes (boundary layer `'bulk'`).

The latent heat must be the same in the surface and the boundary layer, or water is not
conserved across the interface. In the Earth driver `BucketHydrology` gets
`specific_latent_heat_of_water` equal to the boundary layer's constant. **(my call; this
changes the land's evaporation slightly, before the freeze)**

### 5.4 The cells each model sees

Each model is called on the full horizontal grid. In the copy of `area_type` it sees, its own
cells keep their value and every other cell is `"none"`. **(my call)**

So `CodronOcean` on `where=sea & basin` treats the basin edge as a coast. A slab on the rest of
the sea is a separate `Surface`. Two oceans in one run are just two entries (§6, case 4).
Forcing is 0 off the model's cells, and non-finite forcing on its cells raises, as now. Models
that write every column they are given (`LandIce`) are harmless, because only owned cells are
kept.

`LandIceColumns` moves from the driver into climt as `LandIceSurface`, a `Stepper`:
- it runs `LandIce` on its owned columns, packed;
- its column temperatures live in the state, under the same names as now;
- it returns surface temperature, albedos and `land_ice_ground_heat_flux`, and mutates
  nothing.

Its physics and constants come from the driver unchanged. They are constructor arguments with
the driver's values (100 m, 2000 levels, albedo 0.6, base 250 K).

### 5.5 Rates, restart, closure

- Each surface has its own running sum and its own boundary. `state_on_boundary()` is true when
  every sum is empty. Checkpoints already fall on month starts, which are boundaries for every
  interval that divides a day.
- All prognostics live in the state, so a fresh wrapper on a restored state continues exactly.
  `prime` returns the saved fluxes (§5.2), and the builder checks that checkpoints hold them.
- `last_closure` becomes a dict by surface name. The entry is the area-mean residual of the
  model's heat budget over its last step, for models that expose their heat capacity (as now
  for `CodronOcean`), and None for the others.
- A new check, `interface_residual`, compares two area sums over each interval: the heat the
  surfaces were forced with, and the fluxes the wrapper returned for the atmosphere. It is 0 by
  construction and logged.

### 5.6 A surface over another (sea ice over the ocean)

`Surface(ice, where="sea", over="ocean")`. The ice covers every cell of the ocean and handles
open water itself (sea-ice spec §5.4); with no ice, it passes the flux straight through.

- The upper surface gets the atmosphere's forcing and fluxes as in §5.2. It is the top owner
  for the merge (surface temperature, albedos, fluxes).
- On its cells, the lower surface is forced by what the upper surface passes down, not by the
  atmosphere. The upper model reports it under fixed names:
  - `heat_flux_into_surface_below` (W m⁻², downward);
  - `eastward_stress_on_surface_below`, `northward_stress_on_surface_below` (N m⁻²);
  - `freshwater_flux_into_surface_below` (m s⁻¹, for later salinity).
  
  These are accumulated over the lower surface's interval like atmospheric forcing. A model
  without the stress outputs passes the atmosphere's stress down.
- The upper surface writes `surface_temperature` on the shared cells, because it is the top
  owner. So the lower surface's own `surface_temperature` goes to and from the state under
  another name, through `state_names`: by default `sea_surface_temperature`, the name the
  sea-ice spec (§5.5 there) gives the ocean's SST. Checkpoints hold it under that name, so the
  ocean restarts from its own SST, not the ice skin. Other lower-surface fields whose names the
  upper surface also writes are renamed the same way; the wrapper raises on a clash nobody
  renamed.
- The lower surface's outputs are in the state after each of its steps, under those names. The
  upper model reads them (`sea_surface_temperature`, `deep_ocean_temperature`) like any input.
- Frazil and other corrections to the lower surface: if the upper model has
  `adjust_below(lower_outputs) -> (lower_corrections, own_updates)`, the wrapper calls it right
  after the lower surface steps. It applies both results before returning. That is the
  sea-ice spec's frazil projection (§5.5 there).
- Within one call, upper surfaces step before the surfaces under them.
- Closure: `interface_residual` covers both interfaces, atmosphere to upper and upper to lower.

This replaces the sea-ice spec's plan (§5.5) that the driver copies fields between ice and
ocean. That spec needs a one-line amendment when this lands.

### 5.7 Atmosphere side (Earth driver)

- `BucketHydrology` and `SurfaceSpecificHumidity` leave the dycore list.
- `SimpleBoundaryLayer(surface_fluxes='external', diffuse='temperature')` is unchanged and
  applies the returned fluxes.
- `LandIceColumns` is deleted from the driver.
- `advance_one_step` becomes instellation, dycore, time advance, `state.update(surface(state))`.
- `build_ocean` is unchanged; `build_surface(ocean)` wraps it with land and land ice.

## 6. Configurations it must support (each is a test)

| # | Configuration | Construction |
|---|---|---|
| 1 | Aquaplanet, legacy (boundary layer `'bulk'`) | `CoupledSurface(CodronOcean(...))`: unchanged, bit for bit |
| 2 | Aquaplanet, surface fluxes | `[Surface(slab, where="sea", interval=1 h)]` with boundary layer `'external'` |
| 3 | AMIP Earth (E1) | `[Surface(DataOcean(compute_fluxes=False), "sea"), Surface(BucketHydrology(...), "land", fluxes="model"), Surface(LandIceSurface(), "land_ice")]` |
| 4 | Slab or Codron Earth (E2–E4) | as 3 with the ocean line from `build_ocean` |
| 5 | Codron in one basin, slab elsewhere, land | two sea entries with `where=` masks, plus land and land ice |
| 6 | Slab ocean, SecondBEST land | `Surface(SecondBEST(...), "land", fluxes="model")` |
| 7 | Ocean with sea ice over it, land | `Surface(ice_stub, where="sea", over="sea")` (stub until the ITD component lands) |

## 7. Effects on the ocean ladder

- The Earth atmosphere changes for every rung alike:
  - the lag goes;
  - land is stepped after the dycore rather than inside it;
  - Bucket's latent heat matches the boundary layer's.
  
  The rungs stay comparable, and Task 9 tunes on the new coupling. No ladder run has been made
  yet.
- Tasks 4–6 outputs (start files, smoke runs) were made with the old coupling. Start files
  are data and stay valid. The smoke and restart checks of Task 4 are rerun.
- The grey aquaplanet (Task 5) is unchanged (configuration 1).

## 8. Tests (done when all pass)

- Each configuration of §6 builds and runs a short integration on a 32×16 state with land, land
  ice and sea. Configuration 1 is bit-identical to the current wrapper.
- G2: over 12 calls, the area sum of each surface's forcing equals the area sum of the fluxes
  returned on its cells (rtol 1e-12), for an interval of 1 call and of 6 calls.
- Bulk formula: the default flux scheme equals `BucketHydrology`'s on sea cells, bit for bit,
  with matching constants.
- Ownership errors: an uncovered cell and a doubly owned cell each raise.
- Masks: Codron on a basin mask sees `"none"` elsewhere. Its transports conserve heat within
  the basin, and the slab's cells are untouched by it.
- Restart, through an atmosphere step and not only through the wrapper: a stub atmosphere step
  that applies the returned fluxes to a lowest-level temperature and humidity. 12 steps
  continuous must equal 6 steps, a checkpoint, a new wrapper with `prime`, and 6 more, bit for
  bit, in every state field. This is checked for configurations 2, 3, 5 and 7 (stub).
- A fresh run's `prime` sets `DataOcean`'s SST and computes the fluxes; a restart's `prime`
  returns the saved fluxes untouched.
- Stacking with a stub ice that writes its own `surface_temperature`, passes down 0.5 of the
  flux, and adds a fixed frazil correction:
  - the ocean's SST stays in `sea_surface_temperature`, untouched by the ice's skin temperature,
    and the ocean steps from it;
  - the ocean is forced with exactly the passed-down sum;
  - `adjust_below` is applied once per ocean step;
  - the closure over both interfaces is 0.
- `LandIceSurface` reproduces `LandIceColumns` bit for bit, when both are given the same fluxes.
- Earth driver smoke tests of Task 4 pass again for `--ocean data|slab|codron|slab-fixed`.

## 9. Left to the builder

- Module layout. `Surface` may live in `coupled_surface.py` or next to it.
- How the per-surface sums are stored: reuse `SurfaceForcingAccumulator` for the heat and stress
  part.
- Which atmospheric inputs a `fluxes="model"` surface with an interval longer than one call
  receives: time means, or the values at the end of the interval. Pick one, document it, and
  test that the fluxes it reports are what the atmosphere gets. Only one-call intervals are
  used for such models in §6.
- The names of the stacking outputs, if the sea-ice branch already has better ones: align with
  `feature/sea-ice-itd`.
- Whether `TendencyComponent` support is worth adding now (`SlabSurface`); if it is dropped,
  say so in the docstring.

Settled by the designer after the builder check **(my calls)**:
- `evaporation_rate` in the merged output is in m s⁻¹ of liquid water, as `BucketHydrology`
  reports it.
- `LandIceSurface` keeps `land_ice_thickness` in the state (`LandIceColumns` holds it only in
  memory), so checkpoints carry it.
