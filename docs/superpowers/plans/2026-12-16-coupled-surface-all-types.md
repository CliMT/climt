# `CoupledSurface` for every surface type: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One `CoupledSurface`, called after the dycore, owns every surface model of a run (any ocean, any land, land ice, and a surface stacked over another), computes the turbulent fluxes the boundary layer applies on the next step, and steps each model at its own interval on exactly those fluxes.

**Architecture:** A new list form `CoupledSurface([Surface(...), ...])` sits beside the unchanged one-surface form (`CoupledSurface(component, interval, area_type, prescribed)`), which stays bit for bit. The flux formula moves into `climt/_core/surface_fluxes.py:bulk_fluxes`, and `BucketHydrology` calls it. The driver's `LandIceColumns` becomes the climt component `LandIceSurface`. The Earth driver then drops `BucketHydrology` and `SurfaceSpecificHumidity` from the dycore and calls one `surface` object.

**Tech Stack:** Python, NumPy, sympl, climt, gfs_dynamical_core, pytest.

**Spec:** `docs/superpowers/specs/2026-12-16-coupled-surface-all-types-design.md` (b882bad5, same branch). Read it before any task; §-numbers below refer to it. This is Task 6b of `docs/superpowers/plans/2026-12-15-ocean-ladder.md`; read that plan's Global Constraints too.

## Global Constraints

- Branch `feature/ocean-ladder` in `.worktrees/ocean-ladder`. Tests in conda env `climt-dev` with `PYTHONPATH=$PWD`. Never run `tests/test_hd209458b_reproduction.py`.
- **The one-surface form is untouched (G5):** every test in `tests/test_coupled_surface.py` passes unchanged, and `scripts/experiments/codron_aquaplanet.py` is not modified.
- **`BucketHydrology` output is bit-identical** to before Task 1: `tests/test_bucket_hydrology.py`, `tests/test_bucket_fluxes.py`, `tests/test_bucket_two_layer.py` and the cached `TestBucketHydrology*` outputs in `tests/test_components.py` pass unchanged.
- **`CodronOcean` is not modified.**
- Shared bulk formula constants: C = 0.0011; cp = climt `heat_capacity_of_dry_air_at_constant_pressure`; L defaults to climt `latent_heat_of_condensation` (the constant `SimpleBoundaryLayer` converts with).
- In the list form, cells a model does not own appear to it with `area_type == "none"` (§5.4).
- Model kinds the list form accepts: `sympl.Stepper` and `sympl.DiagnosticComponent`. `TendencyComponent` is refused with `TypeError` (a §9 builder call: YAGNI; say so in the docstring).
- How the list form runs a model: through `build_column_model(..., timestep=interval)` if the component has `couples_columns = True` (as `CodronOcean`), otherwise by calling the sympl component directly (`model(view, interval)` for a `Stepper`, `model(view)` for a `DiagnosticComponent`).
- One commit per task, never pushed, ending with the session's `Co-Authored-By` line.

## Review Focus

1. **Restart through the atmosphere.** A run checkpointed on a boundary and resumed with a fresh wrapper plus `prime` must give the atmosphere the same fluxes on its next step as the continuous run. `prime` returns the saved fluxes and does not recompute them. Task 4 owns this, with a stub atmosphere test.
2. **Non-finite values on cells a model does not own.** These include NaN `deep_ocean_temperature` on land, land-ice column fields, and huge land values in climatologies. None of them may reach owned-cell forcing, the merged fluxes or `interface_residual`. Task 3 owns this.
3. **A surface that owns no cells,** such as `Surface(BucketHydrology(), "land")` on an aquaplanet state. It is allowed: it is never stepped, it returns nothing new, and it raises nothing. Task 3 owns this.
4. **`prime` on a fresh state without radiative fluxes** (they appear only after the first dycore step). `prime` must still return turbulent fluxes and DataOcean's first SST. Task 3 owns this.
5. **An atmosphere step that skips a surface's boundary, or a time that did not advance.** This raises `ValueError` for that surface, naming it, as the one-surface form does. Task 4 owns this.

## File structure

| File | Responsibility | Task |
|---|---|---|
| `climt/_core/surface_fluxes.py` | `bulk_fluxes`, `lowest_level_wind_speed`, `lowest_level_air_density` | 1 |
| `climt/_components/bucket_hydrology/component.py` | calls `bulk_fluxes` (no behaviour change) | 1 |
| `climt/_components/data_ocean/component.py` | adapts to `bulk_fluxes`' new keys | 1 |
| `climt/_components/land_ice/surface.py` | `LandIceSurface` | 2 |
| `climt/_components/surfaces.py` | `Surface`, the list-form engine `_MultiSurface` | 3–5 |
| `climt/_components/coupled_surface.py` | `CoupledSurface.__new__` dispatches a list to `_MultiSurface`; one-surface code unchanged | 3 |
| `climt/__init__.py`, `climt/_components/__init__.py` | export `Surface`, `LandIceSurface` | 2, 3 |
| `examples/simcloud_test/amip_runs.py`, `README.md` | `build_surface`, no bucket in the dycore, no `LandIceColumns` | 6 |
| `tests/test_surface_fluxes.py`, `tests/test_land_ice_surface.py`, `tests/test_surfaces.py` (+ `tests/data/land_ice_columns_reference.npz`) | tests | 1–5 |
| user guide section "Coupling a surface model", `HISTORY.rst` | docs | 6 |

---

### Task 1: One bulk formula, used by `BucketHydrology`

**Files:** Modify `climt/_core/surface_fluxes.py`, `climt/_components/bucket_hydrology/component.py`, `climt/_components/data_ocean/component.py`. Test `tests/test_surface_fluxes.py`.

**Interfaces — Produces:**
- `lowest_level_wind_speed(northward_wind, eastward_wind) -> ndarray`: `np.sqrt(np.power(northward, 2) + np.power(eastward, 2))` of the lowest level arrays given. This is the same expression and order as `BucketHydrology` today.
- `lowest_level_air_density(air_pressure, air_temperature) -> ndarray`: `p / (Rd * T)` with climt's `gas_constant_of_dry_air`.
- `bulk_fluxes(wind_speed, surface_temperature, air_temperature, surface_specific_humidity, air_specific_humidity, air_density, bulk_coefficient=0.0011, latent_heat=None, beta=1.0) -> dict` with keys:
  - `sensible_heat_flux` (W m⁻²);
  - `latent_heat_flux` (W m⁻²);
  - `evaporative_mass_flux` (kg m⁻² s⁻¹);
  - `evaporation_rate` (m s⁻¹ of liquid water, the mass flux divided by `density_of_liquid_water`).
  
  `latent_heat=None` means climt's `latent_heat_of_condensation`. The operations are in `BucketHydrology`'s order:
  - potential mass flux `air_density * C * U * (qs - q)`;
  - mass flux `beta * potential`;
  - latent heat `L * mass`;
  - sensible heat `air_density * cp * C * U * (Ts - T)`.

- [ ] **Step 1: Write the failing tests** in `tests/test_surface_fluxes.py`:
```python
def test_bulk_fluxes_equal_bucket_on_sea_bit_for_bit():
    # 32x16 default state for BucketHydrology(), area_type sea everywhere, random lowest-level
    # wind/T/q, Ts, qs (seeded). b = BucketHydrology()(state, DT) diagnostics.
    # out = bulk_fluxes(lowest_level_wind_speed(v0, u0), Ts, T0, qs, q0,
    #                   lowest_level_air_density(p0, T0), latent_heat=2260000.0)
    assert np.array_equal(out["sensible_heat_flux"], b_sensible)
    assert np.array_equal(out["latent_heat_flux"], b_latent)
    assert np.array_equal(out["evaporation_rate"], b_evaporation)
def test_latent_heat_and_evaporation_consistent():
    # L * evaporation_rate * rho_water == latent_heat_flux, rtol 1e-15, L = climt default
def test_default_constants_are_climt_constants():
    # latent_heat=None uses get_constant("latent_heat_of_condensation"); sensible uses climt cp
```
Update `test_bulk_sensible_heat_matches_reference` and the other existing tests to the new constants and keys. They currently encode cp = 1004 and `evaporation_rate` = C U Δq.
- [ ] **Step 2: Run** `pytest tests/test_surface_fluxes.py -v`. Expected: the new tests FAIL (import error or values).
- [ ] **Step 3: Implement** the three functions. Make `BucketHydrology.array_call` compute its wind, density and fluxes through them, passing `latent_heat=self._l`, `bulk_coefficient=self._c` and its `beta_factor`. Change `DataOcean`'s `compute_fluxes` path to the new signature. Its sensible flux now uses climt's cp, so update `tests/test_data_ocean.py` expectations only where they encode cp = 1004.
- [ ] **Step 4: Run** `pytest tests/test_surface_fluxes.py tests/test_bucket_hydrology.py tests/test_bucket_fluxes.py tests/test_bucket_two_layer.py tests/test_data_ocean.py "tests/test_components.py" -k "surface_fluxes or bucket or Bucket or data_ocean or DataOcean" -v`. Expected: all pass, and the Bucket tests and caches are unchanged.
- [ ] **Step 5: Commit** `refactor(surface-fluxes): one bulk formula shared by BucketHydrology and surface coupling`.

### Task 2: `LandIceSurface`

**Files:** Create `climt/_components/land_ice/surface.py`, `tests/test_land_ice_surface.py`, `tests/data/land_ice_columns_reference.npz`. Modify the `__init__` exports.

**Interfaces — Produces:** `LandIceSurface(thickness=100.0, levels=2000, albedo=0.6, base_temperature=250.0, area_types=("land_ice",))`, a `sympl.Stepper`.
- The physics is `LandIceColumns` from `examples/simcloud_test/amip_runs.py:691-757`, moved unchanged. It runs `LandIce` on the packed columns whose `area_type` is in `area_types`; that set is fixed on the first call.
- Inputs:
  - the four radiative fluxes;
  - `surface_upward_{sensible,latent}_heat_flux`;
  - `area_type`, `surface_temperature`;
  - `land_ice_column_temperature` (dims `land_ice_levels, land_ice_columns`);
  - `land_ice_thickness` (dims `land_ice_columns`).
- Outputs: `surface_temperature`, `land_ice_column_temperature`, `land_ice_thickness`.
- Diagnostics: the four `RRTMG_ALBEDOS` names and `land_ice_ground_heat_flux`. Values on other columns are returned as given.
- `LandIceSurface.initial_fields(state) -> dict`: the starting column temperature, thickness and `surface_temperature` on owned cells at `base_temperature`. This is what `LandIceColumns.__init__` does now when the fields are missing; the driver uses it on a fresh run.
- It mutates nothing it is given.

- [ ] **Step 1: Make the reference file.** With the driver as it is, take a seeded 32×16 state with land, land ice and sea and seeded fluxes. Step `LandIceColumns` 6 times at 10 min, changing the fluxes each step from a fixed seed. Save the inputs and outputs per step to `tests/data/land_ice_columns_reference.npz`. Put the generator as a function `_make_reference()` in the test file, guarded by `if __name__ == "__main__"`, so it can be rerun.
- [ ] **Step 2: Write the failing tests:**
```python
def test_matches_land_ice_columns_reference():      # same 6 steps through LandIceSurface: every output np.array_equal
def test_other_columns_returned_as_given():         # sea/land surface_temperature and albedos untouched, new objects
def test_does_not_mutate_inputs():                  # deep copies of the inputs equal the inputs after a call
def test_initial_fields_match_land_ice_columns():   # base 250 K on land-ice cells, thickness 100 m
```
- [ ] **Step 3: Run** them. Expected: FAIL (`ImportError`).
- [ ] **Step 4: Implement**, then run `pytest tests/test_land_ice_surface.py tests/test_land_ice.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(land-ice): LandIceSurface, the Earth driver's land-ice columns as a component`.

### Task 3: List form for surfaces stepped every call

**Files:** Create `climt/_components/surfaces.py`, `tests/test_surfaces.py`. Modify `climt/_components/coupled_surface.py` (dispatch only) and the exports.

**Interfaces:**
- Consumes: `bulk_fluxes`, `lowest_level_wind_speed`, `lowest_level_air_density` (Task 1); `LandIceSurface` (Task 2); `SurfaceSpecificHumidity`.
- Produces:
  - `Surface(model, where, interval=None, fluxes="bulk", prescribed=None, over=None, name=None, state_names=None)`, a plain record that validates its arguments:
    - `where`: a str, a tuple of str, a boolean array, or a callable `state -> bool array`;
    - `fluxes`: one of `"bulk"`, `"model"`, `"state"`.
  - `CoupledSurface(list_of_Surface)` returns a `_MultiSurface` with:
    - `__call__(state) -> dict`;
    - `prime(state, recompute=False) -> dict`;
    - `state_on_boundary() -> bool`;
    - `last_closure: dict[str, float | None]`;
    - `interface_residual: float | None` (W m⁻², area mean).
  - Returned field names:
    - `surface_temperature`, `surface_specific_humidity`;
    - the two turbulent fluxes and `evaporation_rate`;
    - the four RRTMG albedos if any model writes them;
    - every model output and diagnostic, renamed by `state_names`.
- Behaviour (§5.2–5.4, one-call intervals only in this task):
  1. Compute `surface_specific_humidity` from `surface_temperature` with `SurfaceSpecificHumidity`.
  2. Fluxes by surface:
     - `"bulk"`: `bulk_fluxes` on the lowest level, β = 1;
     - `"model"`: the model's own diagnostics from this call's step;
     - `"state"`: the state's values.
  3. Step each model on its view. The view is the state, plus the fluxes from step 2 and the humidity from step 1, with `area_type` set to `"none"` off its cells and `state_names` applied.
  4. Merge by owner. Off-owner cells keep the state's values, or 0 for new fields. Nothing returned aliases the state.
  
  Check on the first call that each cell has exactly one top owner, and that surface names are unique; otherwise raise `ValueError` naming the counts or the duplicate name.
- `prime`:
  - If `recompute` is False and every turbulent flux name and `surface_specific_humidity` is in the state, return those values (copies), and no model is called. This is the restart case.
  - Otherwise evaluate the `DiagnosticComponent` surfaces (no `Stepper` is stepped), then return steps 1, 2 and 4.
  - The caller says which case it is: a fresh state from `get_default_state` already holds the flux fields as zeros, so `prime` cannot tell a fresh state from a restart.

- [ ] **Step 1: Write the failing tests** in `tests/test_surfaces.py`. Reuse the helpers of `tests/test_coupled_surface.py` (`atmosphere_state`, `set_areas`, `set_forcing`, `StubSurface`); move them into `tests/surface_helpers.py` if importing across test files is awkward.
```python
def test_config2_aquaplanet_one_slab_every_call():     # [Surface(slab, "sea")]: returned fluxes == bulk_fluxes on all cells
def test_config3_amip_earth():                          # DataOcean sea, BucketHydrology land fluxes="model", LandIceSurface land_ice:
    # 3 calls run; surface_temperature on sea == DataOcean SST at the call's time; land changed; land ice changed
def test_config6_second_best_land():                     # Surface(SecondBEST(), "land", fluxes="model") with slab sea: runs 3 calls
def test_fluxes_used_equal_fluxes_returned():            # G2: a recording stub model on each area sees exactly the
    # sensible/latent the call returns on its cells (np.array_equal), computed from the pre-step surface_temperature
def test_model_fluxes_come_from_the_model():             # Bucket's returned latent on land == its diagnostic, with beta<1 cells
def test_uncovered_cell_raises(): ...                    # no Surface owns land_ice -> ValueError mentioning "land_ice" count
def test_doubly_owned_cell_raises(): ...                 # "sea" and a mask overlapping it -> ValueError
def test_model_sees_none_off_its_cells():                # recording stub: area_type in its view is "none" exactly off `where`
def test_empty_surface_is_allowed():                     # Review Focus 3: land Surface on an all-sea state; no call, no error
def test_non_finite_off_owner_does_not_leak():           # Review Focus 2: NaN deep_ocean_temperature and 1e30 on land:
    # every returned field finite on owned cells, fluxes on sea unchanged vs a clean state
def test_prime_fresh_without_radiation():                # Review Focus 4: prime(state, recompute=True) with no radiative
    # fluxes and zero turbulent fluxes in state -> nonzero fluxes and DataOcean SST returned, Bucket not stepped
def test_prime_returns_saved_fluxes():                   # fluxes in state -> returned unchanged, no model called
def test_tendency_component_refused():                   # TypeError
def test_one_surface_form_unchanged():                   # CoupledSurface(component) is still the legacy class (isinstance)
```
- [ ] **Step 2: Run** `pytest tests/test_surfaces.py -v`. Expected: FAIL (`ImportError: cannot import name 'Surface'`).
- [ ] **Step 3: Implement** `Surface` and `_MultiSurface` in `surfaces.py`. Add `CoupledSurface.__new__`: when the first argument is a list or tuple, return `_MultiSurface(...)`; otherwise go on as now. Reuse `_canonical`, `_convert`, `_mask_for` and `_grid_axes` from `coupled_surface.py` by import, without copying them.
- [ ] **Step 4: Run** `pytest tests/test_surfaces.py tests/test_coupled_surface.py -v`. Expected: all pass, with `test_coupled_surface.py` unchanged.
- [ ] **Step 5: Commit** `feat(coupled-surface): list form owning every surface type, fluxes by surface`.

### Task 4: Intervals, prescribed fields, closure and restart

**Files:** Modify `climt/_components/surfaces.py`, `tests/test_surfaces.py`.

**Interfaces — Produces:**
- `Surface(interval=timedelta)`: the surface keeps its own `SurfaceForcingAccumulator`. Each call adds the net heat flux and stress (the radiative fluxes from the state, the turbulent fluxes from this call's step 2) on its cells. On its boundary it steps with the mean, and the `prescribed` fields are taken at mid-interval, as in the one-surface form. Between boundaries it returns its last values.
  - `fluxes="model"` with an interval longer than one call raises `ValueError` ("not supported; give it interval=None"). This is a §9 builder call: no configuration needs it.
- `state_on_boundary()`: every accumulator is empty.
- `last_closure[name]`: the one-surface form's `_closure` formula for that surface, or None.
- `interface_residual`: area-weighted mean over all cells and over the last completed interval of each surface, of (forcing summed into the surfaces) − (fluxes returned to the atmosphere). It is logged by the driver.

- [ ] **Step 1: Write the failing tests:**
```python
def test_config4_codron_hourly_with_land():             # Codron sea interval 1 h, Bucket and LandIceSurface every call, DT 10 min:
    # Codron stepped once per 6 calls; land every call; state_on_boundary() True only after calls 6, 12
def test_hourly_surface_forced_with_mean_of_returned():  # G2 over an interval: the mean flux Codron is stepped with ==
    # the mean of the sea fluxes returned over its 6 calls (rtol 1e-12); interface_residual < 1e-12 W m-2
def test_config5_basin_mask_codron_and_slab():          # Codron where=sea & (lon < 180), slab where=sea & (lon >= 180):
    # Codron's transports conserve heat within its basin (sum area * convergence == 0, atol 1e-9 relative);
    # slab cells unchanged by Codron (compare against slab alone)
def test_prescribed_reaches_component():                # slab-fixed with constant 25 W m-2 file, as the one-surface test
def test_last_closure_by_surface():                     # dict; Codron entry |closure| < 1e-9; Bucket entry None
def test_skipped_boundary_raises_naming_surface():      # Review Focus 5: DT 25 min against a 1 h interval -> ValueError naming "sea"
def test_time_not_advanced_raises():                    # Review Focus 5
def test_restart_through_stub_atmosphere():             # Review Focus 1. stub_atmosphere_step(state, fluxes) moves
    # lowest-level T and q by the returned fluxes over DT. Configurations 2, 3, 5: 12 steps continuous ==
    # 6 steps, checkpoint dict copy, new wrapper + prime(restored), 6 steps — np.array_equal on every state field
```
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest tests/test_surfaces.py tests/test_coupled_surface.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(coupled-surface): per-surface intervals, closure, interface residual, exact restart`.

### Task 5: A surface over another

**Files:** Modify `climt/_components/surfaces.py`, `tests/test_surfaces.py`.

**Interfaces — Produces (§5.6):**
- `Surface(..., over=<name>)`: the upper surface covers the cells of the named surface. Ownership is checked on top surfaces only. The lower surface needs an explicit `name` whenever two surfaces share a `where`.
- The lower surface's forcing on shared cells comes from the upper model's diagnostics:
  - `heat_flux_into_surface_below` (W m⁻², downward);
  - `eastward_stress_on_surface_below` and `northward_stress_on_surface_below` (N m⁻²). When these are absent, the atmosphere's stress is passed down;
  - `freshwater_flux_into_surface_below` (m s⁻¹), passed through when present.
  
  These are accumulated over the lower surface's interval.
- A lower surface's `state_names` defaults to `{"surface_temperature": "sea_surface_temperature"}`. Any other field written by both upper and lower raises `ValueError` unless renamed.
- Within a call, upper surfaces step before lower ones. After a lower surface steps, `upper.model.adjust_below(lower_outputs: dict) -> (lower_corrections: dict, own_updates: dict)` is called if it exists, and both results are applied before merging.
- `interface_residual` includes the upper-to-lower interface.

- [ ] **Step 1: Write the failing tests** with `StubIce`, a `Stepper` that:
  - reads `sea_surface_temperature`;
  - writes `surface_temperature` = 260 K and albedo 0.6 on its cells;
  - reports `heat_flux_into_surface_below` = 0.5 × its net forcing;
  - defines `adjust_below`, which adds 0.1 K to the lower SST and returns a fixed thickness increment.
```python
def test_config7_ice_over_slab():                       # [Surface(slab, "sea", 1 h, name="ocean"), Surface(StubIce(), "sea", over="ocean"),
    # land, land_ice]: returned surface_temperature on sea == 260 K; sea_surface_temperature is the slab's
def test_lower_forced_by_passed_down_flux():           # slab's mean forcing == mean of 0.5 x ice net forcing over the hour (rtol 1e-12)
def test_adjust_below_applied_once_per_lower_step():   # SST correction applied exactly once per ocean step
def test_unrenamed_clash_raises():                     # a lower model writing an albedo also written by the upper -> ValueError
def test_closure_over_both_interfaces():               # interface_residual < 1e-12 W m-2
def test_restart_config7():                            # as Task 4's restart test, for configuration 7
```
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest tests/test_surfaces.py tests/test_coupled_surface.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(coupled-surface): stacked surfaces (sea ice over ocean) with pass-down forcing and adjust_below`.

### Task 6: Earth driver on the list form; docs

**Files:** Modify `examples/simcloud_test/amip_runs.py`, `examples/simcloud_test/README.md`, the user guide page with "Coupling a surface model" (`grep -rl CoupledSurface docs`), `HISTORY.rst`, and `docs/superpowers/plans/2026-12-15-ocean-ladder.md` (Task 6b status).

**Interfaces:**
- Consumes: Tasks 1–4.
- Produces:
  - `build_surface(ocean) -> CoupledSurface`, a list of three `Surface`s:
    - the `Surface` that `build_ocean(choice, sst_dataset, heat_convergence)` now returns. Each of its four lines becomes `Surface(<the same component>, "sea", interval=...)`, with `interval=None` for `DataOcean` and a new `OCEAN_COUPLING_INTERVAL = timedelta(hours=1)` otherwise, and `prescribed=` for `slab-fixed`. It is still one line per ocean. This deviates from spec §5.7 ("build_ocean is unchanged"), because the list form needs the bare component, not a one-surface wrapper;
    - `BucketHydrology(soil_moisture_max=SOIL_MOISTURE_MAX, specific_latent_heat_of_water=<climt latent_heat_of_condensation>)` on `land` with `fluxes="model"`;
    - `LandIceSurface()` on `land_ice`.
  - `advance_one_step(state, dycore, boundary, surface)`: instellation, dycore, time advance, `state.update(surface(state))`.
  - Before the loop:
    - a fresh run does `state.update(LandIceSurface.initial_fields(state))`, then `state.update(surface.prime(state, recompute=True))`;
    - a `--restart` does `state.update(surface.prime(state))`.
  - The checkpoint assertion is `surface.state_on_boundary()`.
  - The run log prints `interface_residual` and `last_closure` daily.
- Removed:
  - `DiagnosticAsTendency(SurfaceSpecificHumidity())` and `TimeDifferencingWrapper(BucketHydrology())` from the dycore list;
  - the `LandIceColumns` class;
  - the old `ocean(state)` pre-loop call.
  
  `SimpleBoundaryLayer(surface_fluxes='external', diffuse='temperature')` stays.
- `--start-from` files written before this task have no `land_ice_thickness`. `prime` and `LandIceSurface` fill it from `initial_fields` when missing, and the driver calls `prime(state, recompute=True)` for such a file. That file's fluxes came from the old coupling.

- [ ] **Step 1: Make the changes above.**
- [ ] **Step 2: Rerun the ocean-ladder Task 4 smoke tests** (`--smoke-test`, each `--ocean` choice, `--start-from`, `--heat-convergence` with a zero file), each with its own `--out-dir` under `/tmp/ocean_ladder_smoke/`. Expected: each completes 1 day. The log shows `interface_residual` ≤ 1e-9 W m⁻² and the Codron closure ≤ 1e-9 W m⁻².
- [ ] **Step 3: Rerun the Task 4 restart check** for `--ocean codron`, as the amended Review Focus 1 of the ladder plan describes. Expected: the ocean and land fields in `latest_state.nc` match a continuous run within the atmosphere's known non-exactness. Report the max differences.
- [ ] **Step 4: Diff check.** `git diff HEAD~1 -- examples/simcloud_test/amip_runs.py | grep -i -E "codron|bucket|land_ice"` shows only `build_ocean`, `build_surface` and the removed lines.
- [ ] **Step 5: Docs.**
  - Add a "Coupling every surface" subsection to the user guide, with §6's configuration table as code.
  - Add a `HISTORY.rst` entry.
  - Update the README run table.
  - In the ladder plan's Task 6b, write "Plan: docs/superpowers/plans/2026-12-16-coupled-surface-all-types.md — done <hash>".
  - Add a follow-up line: amend the sea-ice spec §5.5 on `feature/sea-ice-itd` to couple through `Surface(..., over=...)`.
- [ ] **Step 6: Commit** `feat(examples): Earth driver couples sea, land and land ice through one CoupledSurface`.

## Execution notes

- Tasks 1 and 2 are independent of each other. Tasks 3 → 4 → 5 → 6 are sequential.
- After Task 6, Task 9 of the ladder plan (freeze and tune) runs on the new coupling. No ladder run exists yet, so nothing is rerun beyond the smoke tests.
