# SecondBEST: a water budget, and JAX — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Rain wets SecondBEST's soil, evaporation dries it, and the scheme runs under `build_column_model` and `build_gcm` on JAX, so that the AMIP can use it for heatwaves.

**Architecture:** After the heat step and the final fluxes, a water step moves liquid between layers: diffusion by `climt_fv.column_diffusion`, drainage by gravity with `climt_fv.settle_column`, then limits. All of it is one NumPy/JAX source. The parts SecondBEST runs (`SoilProperties`, `SurfaceLayerDrag`, `BareSoilAlbedo`) get JAX paths where they lack one.

**Tech Stack:** climt `post-v1`, climt-fv 0.6, NumPy, JAX (64-bit), pytest.

**Spec:** SecondBEST in JAX, in both builders, with a water budget. Today soil water changes only by freezing and melting: no rain enters and evaporation removes nothing, so a dry spell cannot dry the soil.

## Global Constraints

- Work on a branch from `origin/post-v1`; the pull request targets `post-v1`, never `develop`.
- `AGENTS.md` is binding: numerics from climt-fv, one name per quantity, one source per formula, conservation tests, documented leaks.
- `import climt` must not import JAX.
- No column ever has liquid water below 0, or liquid + ice above the porosity.
- Water closes in every column and step: (P − E − runoff − drainage) dt = change of Σ(liquid + ice) dz, to 1e-12 m.
- Heat closes as today: `TestSecondBESTEnergy` keeps passing, with its tolerance.

## Review Focus

- Rain on frozen, saturated soil: must run off, not vanish or overfill (Task 1).
- Evaporation from a top layer that holds ice but no liquid: the ice must shrink, and its heat of fusion must be paid (Task 2).
- `convective_precipitation_rate` is in mm/day in the registry and `stratiform_precipitation_rate` in m/s: both must reach the soil in the right units (Task 2).
- A grid with a single soil level (Task 1).
- NaN on sea cells, which must not leak onto land, on JAX as on NumPy (Task 3).

---

### Task 1: The water step

**Files:** Modify `climt/_components/second_best/kernels.py`. Test: `tests/test_second_best_water.py`.

**Interfaces — Produces:**

```python
def soil_water_step(X_w, X_i, dz, dt, rain, evaporation, porosity, retention_exponent,
                    saturated_conductivity, saturated_suction_head, drains=True)
    -> (X_w, runoff, drainage)
```

`X_w`, `X_i` in m³/m³, `(n, ncol)`, surface last. `rain`, `evaporation`, `runoff`, `drainage` in m/s of liquid, `(ncol,)`; evaporation may be negative (dew). `saturated_suction_head` ψ₀ is positive here, in m. NumPy or JAX.

With W = liquid / (porosity − ice), clipped to [0, 1], B the retention exponent, K₀ the saturated conductivity and X_v the porosity:

1. **Infiltration** is at most K₀ [1 + B ψ₀ / (dz/2) · (1 − W_top)]. The rest is runoff.
2. The top layer gains infiltration minus evaporation. A layer below zero takes what it lacks from the layer below, from the top down.
3. **Diffusion:** `column_diffusion` with D = B K₀ ψ₀ / X_v · W^(B+2), averaged onto the interfaces, and no flux at either end.
4. **Drainage:** K = K₀ W^(2B+3), which is `settle_column` with the content per unit of saturation, factor K₀ / X_v and exponent 2B + 2. What passes the bottom is drainage, or stays in the lowest layer if `drains` is False.
5. **Excess** above porosity − ice moves to the layer above, from the bottom up; from the top layer it is runoff.

A prototype of these five steps closed water to 5e-16 m for clay and sand, 4 and 20 layers, and steps of 10 minutes and 1 hour over 200 days. It ignores ice in step 4; decide how W enters there with ice present, and say so in the docstring.

- [ ] **Step 1: Write the failing tests** (clay and sand; n = 1, 4 and 20; dt = 600 and 3600 s)

```python
def test_water_closes_in_every_step():            # 30 days of showers and evaporation, abs=1e-12 m
def test_liquid_stays_between_zero_and_the_pores():
def test_rain_on_frozen_saturated_soil_runs_off():      # runoff == rain
def test_dry_soil_without_rain_does_not_change():
def test_drained_soil_only_loses_water_downward():      # no rain, no evaporation: monotone total
def test_no_drainage_when_closed():
def test_halving_the_step_changes_little():             # 30 days, column total within 2 %
def test_columns_do_not_see_each_other():
def test_jax_equals_numpy():                            # rtol=1e-12, under jit
```

- [ ] **Step 2:** Run `pytest tests/test_second_best_water.py -v`; expected: import error. **Step 3:** Implement. **Step 4:** PASS, with `tests/test_numerics_live_in_climt_fv.py`.
- [ ] **Step 5:** Commit `feat(land): a conservative step for soil water`.

### Task 2: SecondBEST uses it

**Files:** Modify `climt/_components/second_best/component.py`, `climt/_core/initialization.py`, `docs/user-guide/second_best.qmd`, `tests/test_components.py` caches of `TestSecondBEST`. Test: `tests/test_second_best_water.py`, `tests/test_conservation.py`.

**Interfaces — Produces:** `SecondBEST(..., soil_water="prognostic", drains=True)`.

- `"prognostic"` (default): new inputs `convective_precipitation_rate` and `stratiform_precipitation_rate`, both requested in `m s^-1`; new diagnostics `runoff_rate` (existing name) and `subsurface_runoff_rate` (new in the registry; water leaving the bottom), both `m s^-1`.
- `"fixed"`: today's behaviour bit for bit, with today's properties. It is also the experiment that switches off the feedback from drying soil.

The water step runs last, with the **applied** evaporation (after the implicit correction). The evaporation the air receives and the water the soil loses are therefore the same number. Limit β beforehand so that the potential evaporation times β times dt is at most the top layer's liquid above 0.01 X_v, plus its ice, plus the step's rain. Take evaporation from liquid first. What comes from ice first melts: the top layer pays its heat of fusion.

All precipitation counts as liquid, as in `BucketHydrology`; the heat of falling snow is climt issue #289. The soil's heat capacity does not depend on its water. State both in the docstring.

- [ ] **Step 1: Write the failing tests**

```python
def test_fixed_is_todays_second_best():            # assert_array_equal with the committed caches
def test_component_closes_water():                 # with the reported rates, abs=1e-12 m
def test_soil_loses_what_the_air_gains():          # E·rho_w·L_v == surface_upward_latent_heat_flux
def test_rain_units():                             # 86.4 mm/day convective == 1e-6 m/s stratiform
def test_a_dry_spell_dries_and_warms_the_soil():
    # one column, 30 days, constant sunlight: evaporation falls, surface temperature rises
    # above that of the "fixed" run
def test_evaporating_ice_pays_its_heat_of_fusion():
def test_unknown_soil_water_option_is_refused():
```

- [ ] **Step 2:** FAIL. **Step 3:** Implement. Regenerate only the `TestSecondBEST` caches, and record in the commit message how far each field moved and why. **Step 4:** PASS, with `test_second_best.py test_conservation.py test_surfaces.py test_diagnostic_lists.py test_implicit_coupling_column.py test_quantity_names.py`.
- [ ] **Step 5: Document**, including the soil grid: the default 4 levels over 2 m give a top layer 0.67 m thick, too thick for a daily cycle; 20 levels give about 0.1 m.
- [ ] **Step 6:** Commit `feat(land): SecondBEST's soil gains rain and loses evaporation`.

### Task 3: SecondBEST on JAX

**Files:** Modify `component.py`, `kernels.py` (`evaporation_efficiency`), `climt/_components/soil_properties.py`, `climt/_components/bare_soil_albedo.py`. Test: `tests/test_second_best_jax.py`.

**Interfaces — Produces:** `has_jax_kernel = True` on the three components. `area_type` and `soil_type` are strings and stay NumPy, as `BucketHydrology` treats `area_type`; everything else is traced. One source for both backends. A member of `diagnostics` without a JAX path raises `NotImplementedError` naming it, as `BucketHydrology` does.

- [ ] **Step 1: Write the failing tests**

```python
def test_jax_equals_numpy(soil_water, soil_type, frozen):      # every output, rtol=1e-11
def test_mixed_grid_passes_other_cells_through():              # NaN on sea stays on sea
def test_list_member_without_a_kernel_is_named():
def test_builds_in_a_column_model():       # CoupledSurface([Surface(SecondBEST(), "land", fluxes="model")]),
                                           # 48 steps, JAX against numba, rtol=1e-8
def test_builds_in_a_gcm():                # 31 x 16, land in half the cells, 4 steps, finite
def test_restart_is_bit_for_bit():
def test_gradient_of_temperature_to_initial_soil_water_is_finite():
```

- [ ] **Step 2:** FAIL. **Step 3:** Implement. **Step 4:** PASS, with the JAX tests of the bucket, the coupler and `test_jax_isolation.py`.
- [ ] **Step 5:** Commit `feat(land): SecondBEST runs on JAX and in both builders`.

### Task 4: The AMIP with SecondBEST

**Files:** Modify `examples/amip/run.py`, `examples/amip/settings.py`, `docs/user-guide/compiled_models_jax.qmd`. Test: `tests/test_jax_amip.py`.

**Interfaces — Produces:** `--land {bucket,second-best}` (default `bucket`, unchanged) and `--soil-levels N` (default 20). Clay everywhere, for climt has no global map of soil types. The land albedo stays the AMIP's own value: pass `diagnostics=[SoilProperties(), SurfaceLayerDrag(minimum_wind_speed=...)]`, so that the two runs differ in the soil alone. Soil water starts at half the porosity, and soil temperature at the initial surface temperature.

- [ ] **Step 1: Write the failing tests**, on the coarse grid that file already uses

```python
def test_amip_with_second_best_runs():             # 6 steps, finite, soil water within its bounds
def test_bucket_is_still_the_default():
def test_land_choice_is_recorded_in_attributes():
```

- [ ] **Steps 2–4:** FAIL, implement, PASS. No long run: the year against the bucket needs the maintainer's agreement.
- [ ] **Step 5:** Commit `feat(amip): --land second-best`.
