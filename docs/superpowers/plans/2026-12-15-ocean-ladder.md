# Ocean ladder Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run AMIP, slab, fixed-transport slab and Codron (and a grey aquaplanet slab/Codron pair) from one frozen, tuned atmosphere and one commit. In the Earth driver the oceans differ only in the line that builds `ocean`. Ship JAX SimCloud and an offline Codron calibration demo.

**Architecture:** `CodronOcean` gains additive options: a freezing floor, a prescribed mixed-layer convergence, and a mixed-layer budget diagnostic. Its JAX kernel takes its numeric parameters as traced inputs. A general `CoupledSurface` wrapper gives any surface `Stepper` the same call as `DataOcean`: it averages the atmosphere's surface forcing over its interval, steps the wrapped model, and writes back on its area type. The drivers use the wrapper. Offline tools (deep-layer steady state, SimCloud Newton tuning, Codron calibration) run on saved AMIP output, never through a coupled run.

**Tech Stack:** Python, NumPy, numba, JAX (float64), sympl, climt, gfs_dynamical_core, RRTMG (Fortran), netCDF4/xarray, pytest.

**Spec:** `docs/superpowers/specs/2026-12-15-ocean-ladder-design.md` (same branch). Read it before any task; section numbers below (§4.3 etc.) refer to it.

**Paper issues:** `JoyMonteiro/climt-paper-tasks` #42–#53 (O3–O12). Each task names its issue. When a task's commit lands, comment on the issue with the commit hash. Close the issue only when its "Done when" line is met.

## Global Constraints

- **Branch and envs:**
  - Work on `feature/ocean-ladder` in `.worktrees/ocean-ladder`.
  - Tests run in conda env `climt-dev` with `PYTHONPATH=$PWD`.
  - Never run `tests/test_hd209458b_reproduction.py`.
  - After merging develop into this worktree, rebuild the Fortran cleanly: `make clean` in `fortran/_lib/{emanuel,rrtmg_lw,rrtmg_sw}`, then `SDKROOT=$(xcrun --show-sdk-path) python setup.py build_ext --inplace`.
- **`CodronOcean` with default arguments is bit-identical to 5098d6a8.** Every existing `tests/test_codron_ocean_*.py` passes unchanged.
- **The Earth driver** (`examples/simcloud_test/amip_runs.py`) holds no ocean-specific code beyond the `ocean` constructor (chosen by `--ocean`) and the `--heat-convergence` path. Initial conditions come from `--start-from` files.
- **Frozen atmosphere (§4.1):**
  - grid 96×48, step 10 min, RRTMG hourly, ocean coupling 1 h, `--topography spectral`, `--clouds simcloud`, bolton condensation;
  - solar constant 1361 W m⁻²;
  - 1991–2020 mean gases (NOAA GML annual global means of CO₂, CH₄, N₂O; NOAA GML HATS combined global means of CFC-11, CFC-12, HCFC-22, CCl₄), recorded with their source URLs in one constant table in the driver;
  - `qcl_val` from Task 9;
  - no sea ice and no land snow;
  - freezing floor 271.35 K in every ocean run.
- **No tuning against a coupled run.** No tuning in a radiation scheme other than RRTMG.
- **Codron Case 7b parameters** (the `CodronOcean` defaults) for E3 and A2.
- **Experiment scripts** go in `scripts/experiments/`. Figures, run notes and launchers go in `debug_data/ocean_ladder/` (git-ignored). Frozen runs use a detached worktree `~/github/climt-runs/ocean-ladder` at tag `ocean-ladder-v1`.
- **Commits:** one commit per task, never pushed. Each ends with the session's `Co-Authored-By` and `Claude-Session` lines.

## Review Focus

1. **Restart (ocean side).** Restoring a checkpoint must restore the ocean exactly: the wrapper, `CodronOcean` and every field the wrapper returns, for every `--ocean` choice. Checkpoints fall on month starts, which are coupling boundaries. Owned by Task 3 (unit test) and Task 4 (driver checkpoint contents). *Amended 2026-12-16 (Joy):* a whole Earth-driver run is not bit-exact across a restart because of the atmosphere (unseeded RRTMG McICA `np.random`; dycore time-level state not checkpointed, ~1 K after 1 day). That fix is a separate task, not a gate for the runs; restarted runs are statistically, not bitwise, reproducible. The grey aquaplanet driver (Task 5) has no McICA and is still checked bit for bit.
2. **Cells other than the wrapper's area type.** Land and land-ice cells are written by `BucketHydrology` and `LandIceColumns`. The wrapper must return those cells exactly as given, including NaNs and arrays shared with the state. Owned by Task 3.
3. **First call of a fresh run.** The radiative and turbulent fluxes are not yet in the state, or are zeros from the default state. The wrapper must not step the ocean on that forcing. Owned by Task 3.
4. **Land values in ocean inputs.** The prescribed-convergence file and the atmosphere's fluxes may hold NaN or huge values over land. Nothing may leak into sea cells or into the budget diagnostics. Owned by Tasks 1 and 3.
5. **Year boundary in the climatology.** `MonthlyClimatology` interpolates between December and January with the same mean-preserving mid-month method as `DataOcean`, including across the year boundary. Owned by Task 3.

## File structure

| File | Responsibility | Task |
|---|---|---|
| `climt/_components/codron_ocean/kernels.py` | NumPy step: floor, prescribed convergence, mixed-layer diagnostic | 1 |
| `climt/_components/codron_ocean/kernels_jax.py` | JAX step with the same options; numbers traced, switches static | 1, 2 |
| `climt/_components/codron_ocean/component.py` | new constructor options, input and diagnostics | 1 |
| `climt/_components/codron_ocean/offline.py` | per-layer transport convergence for given temperatures; deep-layer steady state | 6 |
| `climt/_components/coupled_surface.py` | `CoupledSurface`, `MonthlyClimatology` | 3 |
| `climt/_components/simcloud/kernels_jax.py` | JAX SimCloud | 7 |
| `climt/__init__.py`, `climt/_components/__init__.py` | export `CoupledSurface`, `MonthlyClimatology` | 3 |
| `examples/simcloud_test/amip_runs.py` | `--ocean`, `--start-from`, `--heat-convergence`, `--save-radiation-states`, constants, output list | 4, 8 |
| `scripts/experiments/codron_aquaplanet.py` | uses `CoupledSurface` | 5 |
| `scripts/experiments/ocean_ladder_start_state.py` | start files for E2–E4 | 6 |
| `scripts/experiments/ocean_ladder_heat_convergence.py` | E4's climatology file from E3 | 10 |
| `scripts/experiments/tune_simcloud_offline.py` | offline Newton tuning of `qcl_val` | 8 |
| `scripts/experiments/ocean_ladder_analysis.py` | §4.5 analyses and figures | 11 |
| `scripts/experiments/codron_offline_calibration.py` | §4.6 demo | 12 |
| `tests/test_codron_ocean_options.py`, `tests/test_coupled_surface.py`, `tests/test_codron_ocean_offline.py`, `tests/test_simcloud_jax.py`, `tests/test_simcloud_offline_tuning.py` | tests | 1–8 |
| `docs/` user guide for `CoupledSurface`, `HISTORY.rst` | docs | 3, 7 |

---

### Task 1: `CodronOcean` options: freezing floor, prescribed convergence, mixed-layer diagnostic (issue #42, O3)

**Files:**
- Modify: `climt/_components/codron_ocean/kernels.py` (`OceanParameters`, `ocean_step`), `kernels_jax.py` (`_ocean_step`), `component.py`
- Test: `tests/test_codron_ocean_options.py`

**Interfaces:**
- Produces:
  - `CodronOcean(..., minimum_temperature=None, prescribed_heat_convergence=False)`.
  - New input, present only when `prescribed_heat_convergence=True`: `prescribed_ocean_heat_convergence` (`["lat","lon"]`, `W m^-2`).
  - New diagnostics, always present:
    - `ocean_mixed_layer_heat_convergence` (W m⁻²): ρc·h₁·(T₁ after everything except the surface flux and the floor − T₁ before)/Δt. That is transports, diffusion, convective exchange and the prescribed convergence.
    - `ocean_freezing_floor_heat_flux` (W m⁻²): ρc·(h₁·max(T_min − T₁, 0) + h₂·max(T_min − T₂, 0))/Δt after the step; 0 when `minimum_temperature=None`.
- `OceanParameters` gains `minimum_temperature: float = float("-inf")`. The component maps `None` to `-inf`.
- `ocean_step(..., forcing)`: `forcing` may contain `"prescribed_heat_convergence"`, added to the mixed layer like the surface flux. `diagnostics` gains `"mixed_layer"` and `"floor"`.
- Order inside a step: transports and diffusion substeps, then surface flux and prescribed convergence, then convective adjustment, then the floor.

- [ ] **Step 1: Write the failing tests** in `tests/test_codron_ocean_options.py`. Use the 8×16 sea grid helper from `tests/test_codron_ocean_component.py` (import or copy its fixture).

```python
def test_defaults_bit_identical():            # CodronOcean() outputs == outputs at 5098d6a8 stored by running the
    ...                                        # old kernel inline (copy of old ocean_step body) on a random state: exact equality
def test_floor_clips_and_reports_heat():
    # transport off, F = -2000 W m-2, T1 = T2 = 271.5, dt = 3600, minimum_temperature=271.35
    # after: T1 >= 271.35 and T2 >= 271.35 everywhere on sea
    # rho*c*(h1*(T1-T1_0)+h2*(T2-T2_0))/dt == F + floor_flux   (rtol 1e-12, area-free per cell)
def test_floor_none_reports_zero():           # minimum_temperature=None -> ocean_freezing_floor_heat_flux == 0
def test_prescribed_convergence_slab():
    # all four transport switches off, prescribed_heat_convergence=True, q = 30, F = -10, dt = 3600, h1 = 50
    # dT1 == (F + q) * dt / (rho*c*h1)  (rtol 1e-12); T2 unchanged
def test_mixed_layer_diagnostic_closes_layer1():
    # Case 7b, random T1, T2, tau, F on sea; minimum_temperature=None
    # rho*c*h1*(T1_new - T1_old)/dt == F + ocean_mixed_layer_heat_convergence   (atol 1e-9 W m-2)
def test_land_values_do_not_leak():
    # land cells of F, tau, q set to NaN and 1e30: sea outputs finite and equal to the run with land values 0;
    # diagnostics on land are 0
def test_jax_options_parity():                # same cases through JAX arrays: max |diff| <= 1e-10 K, 1e-8 W m-2
```

- [ ] **Step 2: Run and see them fail.** `PYTHONPATH=$PWD conda run -n climt-dev pytest tests/test_codron_ocean_options.py -q`. Expected: FAIL (unexpected keyword `minimum_temperature`).
- [ ] **Step 3: Implement** in `kernels.py`, `kernels_jax.py` and `component.py` as specified under Interfaces. The prescribed field is zeroed on non-sea cells exactly as `heat_flux` is.
- [ ] **Step 4: Run the new tests and all `tests/test_codron_ocean_*.py`.** Expected: all pass.
- [ ] **Step 5: Commit.** `feat(codron-ocean): freezing floor, prescribed convergence and mixed-layer budget diagnostic`. Then comment on #42.

### Task 2: Traced numeric parameters in the JAX ocean kernel (issue #44, O5)

**Files:**
- Modify: `climt/_components/codron_ocean/kernels_jax.py`
- Test: `tests/test_codron_ocean_jax.py` (add tests)

**Interfaces:**
- Produces:
  - `split_parameters(params: OceanParameters) -> tuple[OceanSwitches, OceanNumbers]`.
    - `OceanSwitches` (NamedTuple, hashable, static): `ekman`, `sverdrup`, `gent_mcwilliams`, `diffusion`, `convective_adjustment`, `substep_seconds`.
    - `OceanNumbers` (NamedTuple of floats or JAX scalars, traced): every other field of `OceanParameters`, including `minimum_temperature`.
  - `_ocean_step(ts0, td0, tau_x, tau_y, heat_flux, q_prescribed, grid, numbers, switches, dt)`, jitted with `static_argnames=("switches", "dt")`.
  - The public `ocean_step_jax(ts, td, forcing, grid, params, dt)` keeps its signature and splits internally.

- [ ] **Step 1: Write the failing tests.**

```python
def test_grad_wrt_numbers_matches_finite_difference():
    # loss = sum(area * ts_new**2) after one 1 h step, Case 7b, random sea state (seeded)
    # for name in ("ekman_friction", "gm_diffusivity", "horizontal_diffusivity"):
    #   g = jax.grad(loss wrt numbers.<name>); fd = central difference with relative step 1e-4
    #   assert abs(g - fd) <= 1e-5 * abs(fd)
def test_no_recompile_when_numbers_change():  # jitted _ocean_step._cache_size() unchanged after a second call with
    ...                                         # different gm_diffusivity (same switches, same dt)
```

- [ ] **Step 2: Run and see them fail.** Expected: `TypeError` or `ValueError` from a non-hashable or traced static argument.
- [ ] **Step 3: Implement** the split. Every use of a number inside jitted code reads `numbers.<field>`. Python control flow uses only `switches`.
- [ ] **Step 4: Run `tests/test_codron_ocean_jax.py` and `tests/test_codron_ocean_options.py`.** Expected: all pass, parity unchanged.
- [ ] **Step 5: Commit.** `feat(codron-ocean): traced numeric parameters in the JAX step`. Then comment on #44.

### Task 3: `CoupledSurface` and `MonthlyClimatology` (issue #42, O3)

**Files:**
- Create: `climt/_components/coupled_surface.py`
- Modify: `climt/_components/__init__.py`, `climt/__init__.py` (export both)
- Test: `tests/test_coupled_surface.py`
- Docs: a "Coupling a surface model" section in the user guide page that documents `CodronOcean` (find it under `docs/` with `grep -rl CodronOcean docs`), plus a `HISTORY.rst` entry

**Interfaces:**
- Consumes: `CodronOcean` (Task 1), `build_column_model(state, *, timestep, steppers=...)`, the logic of `SurfaceForcingAccumulator` (`climt/_components/codron_ocean/coupling.py`), and `mid_month_values`, `interp_time` (`climt/_components/data_ocean/_sst_interpolation.py`).
- Produces:
  - `MonthlyClimatology(path, variable, field_name, units)`. It reads a netCDF file with dims `(month=12, lat, lon)` on the model grid. Calling it, `__call__(time) -> np.ndarray (lat, lon)`, returns the mean-preserving mid-month interpolation at `time` (the `DataOcean` method). It raises `ValueError` if the file's lat/lon don't match the state it is first called with.
  - `CoupledSurface(component, interval=timedelta(hours=1), area_type="sea", prescribed=None)`.
    - `prescribed`: `dict[str, MonthlyClimatology]`, keyed by the wrapped component's input name.
    - `__call__(state) -> dict[str, DataArray]`: the wrapped component's outputs and diagnostics. Each has the dims and units of the matching state field, or the component's declared properties for new fields. Values on cells whose `area_type` is not `area_type` are copied from `state`; new fields are 0 there.
  - **Call protocol:** called once per atmosphere step, *after* `state["time"]` has advanced.
    - Each call adds the state's surface forcing (net downward heat flux and stress, as in `SurfaceForcingAccumulator`) to a running sum.
    - When the summed duration reaches `interval`, it steps the wrapped component, via a `build_column_model` it builds on first use with `timestep=interval`. The inputs are the mean forcing, the prescribed fields at the middle of the interval, and the state's `surface_temperature`, `deep_ocean_temperature` and `surface_air_pressure`. Then it resets the sum.
    - Between steps it returns the last outputs.
  - **First call:** if any forcing field is missing from the state, or every radiative flux is exactly 0, it adds nothing, does not step, and returns the current values.
  - **Restart:** at a coupling boundary the sum is empty, so a wrapper built fresh on a restored state continues exactly. `CoupledSurface.state_on_boundary() -> bool` reports this, and the driver asserts it before writing a checkpoint.

- [ ] **Step 1: Write the failing tests.**

```python
def test_mean_forcing_over_interval():       # 6 calls with fluxes 1..6 W m-2 (radiative), dt 10 min, interval 1 h:
    # the wrapped stub stepper sees net flux mean == 3.5 on sea; it is stepped exactly once
def test_returns_last_values_between_steps(): # calls 1-5 return the initial surface_temperature; call 6 returns the stepped one
def test_other_cells_untouched():            # land cells NaN and land_ice cells 250 K in state: returned arrays equal input on them
    ...                                       # (np.array_equal with equal_nan) and are new objects (no aliasing)
def test_first_call_without_fluxes_does_not_step():   # default state (zero fluxes): stub not stepped, values returned
def test_energy_closure_codron():            # CodronOcean(minimum_temperature=271.35) on a 32x16 sea+land state, 12 calls:
    # sum over sea of area*rho*c*(h1 dT1 + h2 dT2) == interval * sum area*(F_mean + floor)   (rtol 1e-12)
def test_restart_on_boundary_is_exact():     # run 12 calls; separately run 6, build a new wrapper, run 6 more: identical outputs
def test_monthly_climatology_mean_preserving_and_wraps():
    # monthly means of the interpolated daily series over a 365-day year equal the file's 12 values (rtol 1e-10);
    # values on 31 Dec 23:00 and 1 Jan 01:00 differ by < 1e-3 of the Dec-Jan jump (continuous across the year)
def test_monthly_climatology_rejects_wrong_grid():   # 16x8 file called with a 32x16 state -> ValueError
def test_prescribed_field_reaches_component():       # slab with prescribed_heat_convergence=True and a constant 25 W m-2 file:
    # dT1 over one interval == (F + 25)*3600/(rho*c*50)
```

- [ ] **Step 2: Run and see them fail.** Expected: `ImportError: cannot import name 'CoupledSurface'`.
- [ ] **Step 3: Implement** `coupled_surface.py`. Reuse `SurfaceForcingAccumulator` rather than copying its flux formula.
- [ ] **Step 4: Run the tests, then `tests/test_codron_ocean_*.py` and `tests/test_data_ocean.py`.** Expected: all pass.
- [ ] **Step 5: Write the docs section and the HISTORY entry.** The docs section shows the four `ocean` lines from the spec's §4.4 table.
- [ ] **Step 6: Commit.** `feat: CoupledSurface wrapper and MonthlyClimatology for coupling surface models`. Then comment on #42.

### Task 4: Earth driver: one ocean line, start files, frozen constants, final outputs (issue #43, O4)

**Files:**
- Modify: `examples/simcloud_test/amip_runs.py`, `examples/simcloud_test/README.md`
- Reference (read only, untracked): `~/github/climt-runs/codron-earth/examples/simcloud_test/amip_codron.py`

**Interfaces:**
- Consumes: `CoupledSurface`, `MonthlyClimatology` (Task 3); `CodronOcean` options (Task 1).
- Produces (command line):
  - `--ocean {data,slab,slab-fixed,codron}` (default `data`);
  - `--heat-convergence FILE` (required with `slab-fixed`);
  - `--start-from FILE`: a netCDF state written by `save_checkpoint`, one entry. The run starts from it at day 0 of a new output folder, unlike `--restart`.
- Produces (functions):
  - `build_ocean(choice, sst_dataset, heat_convergence=None)` returns the object called as `state.update(ocean(state))`. Its body is the four lines of the spec's §4.4 table and nothing else.
  - `GAS_MOLE_FRACTIONS` (dict name → value, with a `GAS_SOURCES` dict of URLs);
  - `SOLAR_CONSTANT = 1361.0`;
  - `SIMCLOUD_QCL_VAL`, a placeholder `None` until Task 9; `None` means SimCloud's default.
- Behaviour:
  - `advance_one_step` calls `instellation` first, then the dycore, `land_ice.step`, the time advance and finally `state.update(ocean(state))`.
  - Before the loop, a fresh run calls `ocean(state)` once with `DataOcean` to set the initial SST, as today.
  - Before a checkpoint is written, the driver asserts `ocean.state_on_boundary()` when the ocean is a `CoupledSurface`.
  - An ocean run whose start state has no `deep_ocean_temperature` exits with a message naming `--start-from`.
- Outputs:
  - **Daily:** add `sea_level_pressure`, `geopotential_height_500hPa`, `omega_500hPa`, `eastward_wind_lowest_level`, `northward_wind_lowest_level`, `eastward_wind_850hPa`, `northward_wind_850hPa`, `eastward_wind_stress`, `northward_wind_stress`.
  - **Daily, ocean runs only:** add `surface_net_downward_heat_flux`, `deep_ocean_temperature`, `ocean_mixed_layer_heat_convergence`, `ocean_freezing_floor_heat_flux`, and the three `ocean_heat_convergence_from_*`.
  - **Sea-level pressure:** reduce the lowest-level pressure to z = 0 hypsometrically, using the lowest-level virtual temperature with a 6.5 K km⁻¹ lapse rate. Write the method in the docstring.
  - **Run log header:** names `--ocean`, the gases, the solar constant and `qcl_val`.

- [ ] **Step 1: Make the changes above.** Take the deep-layer start rule out of the driver (it moves to Task 6's script). Delete nothing else from the driver's AMIP behaviour.
- [ ] **Step 2: Smoke tests**, from `examples/simcloud_test/`, each with its own `--out-dir` under `/tmp/ocean_ladder_smoke/`:
  - `python amip_runs.py --smoke-test --ocean data`. Expected: completes, SST equals `DataOcean`'s.
  - Make a 32×16 start file from the smoke output with Task 6's script once it exists. Until then, add `deep_ocean_temperature = surface_temperature` with a 5-line inline snippet in the test, not in the driver.
  - Run `--start-from <file>` with `--ocean slab`, `--ocean codron`, and `--ocean slab-fixed --heat-convergence <a zero file>`. Expected: each completes 1 day; the log shows closure residual ≤ 1e-9 W m⁻².
- [ ] **Step 3: Restart test.**
  - `--ocean codron --days 2` from a start file, stopped and rerun with `--restart --days 1` after `--days 1`.
  - Compare against a continuous `--days 2` run: `latest_state.nc` is identical in every variable (`xarray.testing.assert_identical`).
- [ ] **Step 4: Diff check.** `git diff 5098d6a8 -- examples/simcloud_test/amip_runs.py | grep -i codron` shows only the lines in `build_ocean` and its import.
- [ ] **Step 5: README.** Update the "Cloud schemes"/runs table with the `--ocean` choices and `--start-from`.
- [ ] **Step 6: Commit.** `feat(examples): one-line ocean choice, start files, frozen constants and outputs in the AMIP driver`. Then comment on #43.

### Task 5: Aquaplanet driver on `CoupledSurface` (issue #43, O4)

**Files:**
- Modify: `scripts/experiments/codron_aquaplanet.py`

**Interfaces:**
- Consumes: `CoupledSurface` (Task 3).
- Behaviour:
  - The two arms build `ocean` with the same two constructor lines as E2/E3, with `minimum_temperature=271.35`.
  - The script's own accumulator loop, its closure check (now `CoupledSurface`'s job, checked by the floor-aware closure in the log) and its separate `ocean_model` checkpoint entries are removed.
  - The checkpoint keeps only the sympl state and the running means.
  - The atmosphere (grey LW, constant SW α = 0.28, bulk boundary layer, 360-day year) is unchanged.

- [ ] **Step 1: Make the change.**
- [ ] **Step 2: 2-day runs of both arms** with `--days 2` (and the script's smoke options if it has them), plus the stop/restart check of the script's docstring. Expected: completes; a run stopped after day 1 and resumed matches a continuous 2-day run bit for bit.
- [ ] **Step 3: Commit.** `refactor(experiments): aquaplanet driver couples the ocean through CoupledSurface`. Then comment on #43.

### Task 6: Deep-layer steady state and start files (issue #44, O5)

**Files:**
- Create: `climt/_components/codron_ocean/offline.py`, `scripts/experiments/ocean_ladder_start_state.py`
- Test: `tests/test_codron_ocean_offline.py`

**Interfaces:**
- Consumes: `OceanSwitches`, `OceanNumbers`, `split_parameters` and the JAX transport/diffusion tendency functions (Task 2); `build_ocean_grid`, `to_ocean_order`, `to_model_order`.
- Produces:
  - `layer_convergence(ts, td, tau_x, tau_y, grid, numbers, switches) -> (c1, c2)`: per-layer heat convergence (W m⁻²) from Ekman/Sverdrup, GM and diffusion tendencies, *without* convective adjustment and floor, for given temperatures (JAX, ocean order).
  - `deep_steady_state(t_obs, tau_x, tau_y, grid, numbers, switches, td_guess) -> td`:
    - Inputs: `t_obs`, `tau_*` with a leading month axis of 12.
    - Solves Σₘ c2(t_obs[m], td, τ[m]) = 0 on every sea cell for one annual `td`, by Newton with a dense Jacobian over sea cells (`jax.jacfwd`).
    - Wrapped in `jax.lax.custom_root`, so `jax.grad` through it with respect to `numbers` uses implicit differentiation.
    - Raises `RuntimeError` naming the residual if it does not reach max |Σc2| < 1e-6 W m⁻² in 30 iterations.
  - Script `ocean_ladder_start_state.py --amip-run DIR --out FILE [--steady-state]`:
    - Reads E1's checkpoint at the start of model year 2 (`checkpoints.nc`, the entry dated 1 January of year 2).
    - Adds `deep_ocean_temperature`:
      - by default, the rule (2/3)·annual-mean observed SST + (1/3)·271.35 K;
      - with `--steady-state`, the `deep_steady_state` solution from E1's year-1 monthly-mean stress and the observed monthly SST, clipped to [271.35 K, annual-mean observed SST]. If the solve raises, the script exits non-zero.
    - Writes a one-entry checkpoint file that `--start-from` accepts, and prints the clipped-cell counts.

- [ ] **Step 1: Write the failing tests** (8×16 synthetic sea grid, Case 7b numbers).

```python
def test_layer_convergence_conserves_heat():   # sum over sea of area*(c1 + c2) == 0  (atol 1e-9 * sum area*|c1|)
def test_layer_convergence_matches_step():     # c1, c2 equal the per-layer heat change of one jitted step with surface
    ...                                         # flux 0, convective adjustment and floor off, dt = 60 s (rtol 1e-6)
def test_steady_state_zero_residual():         # 12 months of synthetic t_obs (zonal profile + seasonal cycle), tau = trades:
    # max |sum_m c2| < 1e-6 W m-2 and td finite on sea
def test_steady_state_implicit_grad():         # d(sum area*td)/d gm_diffusivity via jax.grad == central finite difference
    ...                                         # (rel step 1e-4), relative error <= 1e-4
```

- [ ] **Step 2: Run and see them fail.** Expected: `ModuleNotFoundError: climt._components.codron_ocean.offline`.
- [ ] **Step 3: Implement** `offline.py`.
- [ ] **Step 4: Run the tests.** Expected: pass.
- [ ] **Step 5: Write the script.** Check it on the Task 4 smoke output: it writes a file that `--start-from` accepts. Run `--steady-state` with the smoke run's stress repeated for 12 months.
- [ ] **Step 6: Commit.** `feat(codron-ocean): offline layer convergence and deep-layer steady state; ocean-ladder start files`. Then comment on #44.

### Task 6b: `CoupledSurface` for every surface type (added 2026-12-16, Joy)

Joy: one `CoupledSurface` should own all surface types (sea, land, land ice), not the ocean alone; today the Earth driver calls `BucketHydrology` and `LandIceColumns` directly. Land and land ice step on the atmosphere timestep and need forcing beyond net heat flux and stress (precipitation, snowfall), so this needs a short design (brainstorm with Joy) before code. Must land before Task 9 freezes the atmosphere. The ocean-only API (`CoupledSurface(component, interval, area_type, prescribed)`) used by Tasks 4–6 stays valid as the one-surface case.

**Design:** `docs/superpowers/specs/2026-12-16-coupled-surface-all-types-design.md` (approved by Joy 2026-12-16: option B, `CoupledSurface` after the dycore owns every surface and computes the fluxes the boundary layer applies). **Plan:** `docs/superpowers/plans/2026-12-16-coupled-surface-all-types.md` (6 tasks; Task 6 reruns this plan's Task 4 smoke and restart checks).

**Status:** Plan: docs/superpowers/plans/2026-12-16-coupled-surface-all-types.md — done 5a21aee7..3e20ed5e (Tasks 1–5) plus the Earth driver commit (Task 6).

**Follow-up:** amend the sea-ice spec §5.5 on `feature/sea-ice-itd` to couple through `Surface(..., over=...)`.

### Task 7: JAX SimCloud (issue #45, O6)

**Files:**
- Create: `climt/_components/simcloud/kernels_jax.py`
- Modify: `climt/_components/simcloud/component.py` (select the JAX kernel when a JAX array is in the state, as `CodronOcean.array_call` does; set `has_jax_kernel = True`)
- Test: `tests/test_simcloud_jax.py`
- Docs: `HISTORY.rst`

**Interfaces:**
- Consumes: `simcloud_core(air_pressure, interface_pressure, temperature, q_vapor, surface_pressure, P, omega=None, is_ocean=None)`, the NumPy reference, and `SimCloudParams`.
- Produces: `simcloud_jax(air_pressure, interface_pressure, temperature, q_vapor, surface_pressure, numbers, constants, omega=None, is_ocean=None)`.
  - It returns the same dict of fields as `simcloud_core`.
  - `numbers` are the tunable `SimCloudParams` floats, traced: `linear_a_surf`, `linear_a_top`, `linear_power`, `p_ref`, `qv_surface`, `qv_surface_lowcloud`, `freezedry_power`, `park_a`, `park_b`, `T_min`, `T_max`, `reff_liq`, `reff_ice`, `qcl_val`.
  - `constants` are the physical constants and `do_add_stratocumulus`, static.
  - The stratocumulus level search per column is written with `jnp` masks or `jax.lax` ops (no Python loop over columns). It keeps the level fix of 5368ba85: Sc on kk and kk−1, never level 0.

- [ ] **Step 1: Write the failing tests.**

```python
def test_parity_random_columns():   # 500 random columns (seeded), omega mixed sign, is_ocean mixed:
    ...                              # every output |jax - simcloud_core| <= 1e-12 (float64)
def test_parity_saved_state():      # a 32x16 AMIP smoke state (from Task 4's smoke run, saved as tests/data/simcloud_smoke_state.nc,
    ...                              # < 2 MB) including stratocumulus columns: same tolerance
def test_grad_matches_finite_difference():   # loss = column-summed liquid+ice water path over all columns;
    # for qcl_val, linear_a_surf, park_a: jax.grad vs central difference (rel step 1e-5), rel error <= 1e-5
def test_component_selects_jax():   # SimCloud()(state with JAX arrays) returns JAX arrays equal to the NumPy call
```

- [ ] **Step 2: Run and see them fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run the tests and `tests/test_simcloud_components.py`.** Expected: all pass.
- [ ] **Step 5: Commit.** `feat(simcloud): JAX kernel with traced parameters`. Then comment on #45.

### Task 8: Offline Newton tuning of `qcl_val`: tools (issue #46, O7)

**Files:**
- Modify: `examples/simcloud_test/amip_runs.py` (add `--save-radiation-states DIR`)
- Create: `scripts/experiments/tune_simcloud_offline.py`
- Test: `tests/test_simcloud_offline_tuning.py`
- Superseded: `scripts/experiments/tune_simcloud_earth.py` gets a module docstring line pointing to the new script. It is not deleted. Reuse its `load_ceres_climatology` by import.

**Interfaces:**
- **Driver option `--save-radiation-states DIR`:**
  - Over model months 2–13 it writes sampled states. The sample times are every 6 h, shifted by 1 h each model day: hours (6k + d) mod 24 on day d.
  - Each sample holds every input of `SimCloud`, `RRTMGShortwave`, `RRTMGLongwave` and `InCloudWaterPath`, if used, for **all** columns. The format is one netCDF file per model month, float64, with a `sample` dimension.
  - It also writes the run's own all-sky and clear-sky TOA fluxes at those samples.
- **Script functions:**
  - `offline_cre(states_dir, qcl_val, mask, seed_base=0) -> float`:
    - Rebuilds `SimCloud(qcl_val=…)`, `RRTMGShortwave` and `RRTMGLongwave` with the driver's settings.
    - Calls `np.random.seed(seed_base + sample_index)` immediately before each RRTMG call, so McICA numbers depend only on the sample.
    - Returns the annual, area-weighted net CRE (all-sky minus clear-sky TOA net, W m⁻²) over `mask`.
  - `target_mask(state)`: `area_type == "sea"` and |lat| ≤ 45°.
  - `ceres_target(mask, lat, lon)`: CERES EBAF annual net CRE, area-averaged onto the model grid, averaged over the mask.
  - `newton_step(qcl0, cre0, slope, target) -> float`.
- **Command line:** `tune_simcloud_offline.py --states DIR --qcl QCL0 [--ceres-dir DIR]`. It prints:
  - the sampling check (offline CRE at qcl₀ against the run's own masked CRE);
  - the slope from qcl₀(1 ± 0.1);
  - the Newton value;
  - everything also written to `debug_data/ocean_ladder/tuning.json`.

- [ ] **Step 1: Write the failing tests** (32×16, using a 2-sample states directory written by a 1-day smoke run with `--save-radiation-states` and the sampling compressed by a test-only `--save-every-hours 12`).

```python
def test_identical_seeds_identical_fluxes():   # offline_cre(dir, q, mask) twice -> exactly equal
def test_offline_reproduces_run():              # offline_cre(dir, qcl_of_run, mask) == run's own masked CRE at the samples (atol 1e-6)
def test_cre_monotone_in_qcl():                 # offline_cre at 0.5q, q, 2q strictly decreasing (more condensate, more negative net CRE)
def test_newton_step_algebra():                 # newton_step(0.1, -20.0, -50.0, -22.0) == 0.1 + (-22+20)/(-50) == 0.14
```

- [ ] **Step 2: Run and see them fail.**
- [ ] **Step 3: Implement.** Add `--save-every-hours` as a hidden test option, default 6.
- [ ] **Step 4: Run the tests.** Expected: pass.
- [ ] **Step 5: Commit.** `feat(experiments): offline Newton tuning of SimCloud's qcl_val on saved AMIP states`. Then comment on #46.

### Task 9: Freeze the atmosphere, tune, tag (issue #46, O7)

**Files:**
- Modify: `examples/simcloud_test/amip_runs.py` (`GAS_MOLE_FRACTIONS`, `GAS_SOURCES`, `SIMCLOUD_QCL_VAL`)
- Create: `debug_data/ocean_ladder/RUNS.md`, `debug_data/ocean_ladder/launch.sh` (git-ignored)

- [ ] **Step 1: Gases.**
  - Download the NOAA GML annual global-mean files (CO₂, CH₄, N₂O) and the HATS combined global series (CFC-11, CFC-12, HCFC-22, CCl₄). Average 1991–2020.
  - Write the values and URLs into the tables.
  - Sanity: CO₂ 380–385 ppm, CH₄ about 1.79 ppm, N₂O about 320 ppb. Stop and report if any is outside ±3% of these.
- [ ] **Step 2: Full test suite** (`climt-dev`, excluding `tests/test_hd209458b_reproduction.py`). Expected: no new failures against the branch's base. List any pre-existing failures in `RUNS.md`.
- [ ] **Step 3: Tuning run 1.**
  - 96×48 AMIP, 395 days, `--save-radiation-states`, `SIMCLOUD_QCL_VAL=None`, 5 threads, out-dir `debug_data/ocean_ladder/tune_1`.
  - Then `tune_simcloud_offline.py`. Expected: sampling check within 0.5 W m⁻². If not, stop and report: the sampling is biased.
- [ ] **Step 4: Check run** at the Newton value (same length, saving states).
  - If its masked CRE is within 1 W m⁻² of CERES, go to Step 5.
  - Otherwise run the script on the check run's states, take a second Newton step, and repeat this step once. If it is still outside, stop and report to Joy.
  - Record the adjustment: (actual change − offline-predicted change) in `RUNS.md`.
- [ ] **Step 5: Freeze.**
  - Set `SIMCLOUD_QCL_VAL` and commit: `feat(examples): freeze the ocean-ladder atmosphere (gases, solar constant, tuned qcl_val)`.
  - `git tag ocean-ladder-v1` (local).
  - `git worktree add --detach ~/github/climt-runs/ocean-ladder ocean-ladder-v1`.
  - Reuse the Fortran build: copy the `.so` files if `git diff --stat 5098d6a8 ocean-ladder-v1 -- fortran ':(exclude)fortran/tests'` is empty. Otherwise do a clean rebuild there.
  - Comment on #46 with `qcl_val`, the check-run CRE and the tag. Close #46.

### Task 10: The runs (issues #47, #48, #49; O8–O10)

**Files:**
- Create: `scripts/experiments/ocean_ladder_heat_convergence.py`
- Update: `debug_data/ocean_ladder/RUNS.md`, `debug_data/ocean_ladder/launch.sh`

**Interfaces:**
- Produces: `ocean_ladder_heat_convergence.py --run DIR --years A B --out FILE`. It writes the monthly climatology (12, lat, lon) of `ocean_mixed_layer_heat_convergence` over model years A–B as a `MonthlyClimatology` file. It prints the area-weighted global mean over sea, which is reported as the deep uptake (spec §4.4).

All runs come from `~/github/climt-runs/ocean-ladder` with `PYTHONPATH` set to it, 5 threads, `caffeinate -i -s`, and the run-control pattern of the deleted Codron run: `setsid`, a SIGTERM checkpoint, and a launch script that restarts with `--restart`. `RUNS.md` records PIDs, commands, start and end times and the pass-test numbers.

- [ ] **Step 1: E1.** `--ocean data --nx 96 --ny 48 --topography spectral --days 4015`, out `debug_data/ocean_ladder/E1`.
- [ ] **Step 2: Start files**, once E1 has passed day 365 (its checkpoint dated 1 January of year 2 exists):
  - `ocean_ladder_start_state.py --amip-run E1 --out start_rule.nc` (for E2 and E4);
  - `... --steady-state --out start_steady.nc` (for E3). If the solve fails, use `start_rule.nc` for E3 and write that in `RUNS.md`.
  - Comment on #47 when E1 finishes.
- [ ] **Step 3: E2, E3, A1, A2** (taking turns on the cores; E3 first, since it is longest):
  - first the heat sink, from the finished E1: `ocean_ladder_heat_sink.py --run E1 --years 2 11 --out heat_sink.nc`;
  - E3: `--ocean codron --heat-convergence heat_sink.nc --start-from start_steady.nc --days 10950`;
  - E2: `--ocean slab --heat-convergence heat_sink.nc --start-from start_rule.nc --days 5475`;
  - A1/A2: `codron_aquaplanet.py`, 15 and 30 years.
- [ ] **Step 4: E3 pass test** after year 30, over the last 10 model years: |ocean heat uptake as a global mean (net surface flux + heat sink + floor heat over sea)| < 0.5 W m⁻² and |trend of global-mean T₂| < 0.01 K yr⁻¹.
  - If it fails, continue in 3650-day chunks (`--restart --days 3650`) and retest, up to 60 years in total.
  - At 60 years, stop and report.
  - Write each test's numbers in `RUNS.md`. Comment on #48 when E2, E3, A1 and A2 are done.
- [ ] **Step 5: E4.** `ocean_ladder_heat_convergence.py --run E3 --years <last 10> --out e4_q.nc`, then `--ocean slab-fixed --heat-convergence e4_q.nc --start-from start_rule.nc --days 5475`. Comment on #49 when done.

### Task 11: Analyses and figures (issue #53, O11)

**Files:**
- Create: `scripts/experiments/ocean_ladder_analysis.py` (reuse functions from the untracked `scripts/experiments/amip_codron_analysis.py` and `codron_aquaplanet_compensation.py` in the main checkout by copying them in, with credit in the docstring)

**Interfaces:**
- Produces: `ocean_ladder_analysis.py --root debug_data/ocean_ladder [--part closure|drift|sst|transport|precip|aquaplanet|amip-obs|listing]`. It writes figures to `debug_data/ocean_ladder/figures/` and numbers to `debug_data/ocean_ladder/summary.json`.

- [ ] **Step 1: closure and drift.** Per run: global TOA net, surface net, ocean heat-content change and floor heat. For each ocean run the residual (surface flux + floor − ocean storage) must be ≤ 1e-6 W m⁻²; otherwise stop and report. Drift: annual global T_s, T₂ and TOA net.
- [ ] **Step 2: sst.** Zonal-mean and map SST minus observed (the `DataOcean` file) for E2–E4.
- [ ] **Step 3: transport.**
  - Northward ocean heat transport for E3 (from its convergence diagnostics), E4 (from `e4_q.nc`), E1 implied (poleward integral of F̄ − ⟨F̄⟩ over sea) and E2 (zero).
  - Atmosphere transport from TOA minus surface, and the total.
  - One figure.
- [ ] **Step 4: precip.** Zonal mean, all runs.
- [ ] **Step 5: aquaplanet.**
  - Zonal-mean precipitation for A1 and A2, and the number of precipitation maxima within ±20°. The prediction is 1 for A1 and 2 for A2.
  - Report pass/fail against Bhatnagar et al. (2026).
- [ ] **Step 6: amip-obs.**
  - E1 TOA net, SW, LW and CRE against CERES (global and zonal).
  - Sea-level pressure, Z500, lowest-level wind and ω500 against NCEP, if Giri's files (issue #52) are in `debug_data/ocean_ladder/obs/`. Otherwise print that they are missing and skip.
- [ ] **Step 7: listing.** Write `figures/ocean_listing.txt`: the four `build_ocean` lines, read from the tagged driver with `inspect.getsource`.
- [ ] **Step 8: E4 against E3.** Max |zonal-mean SST difference| reported against the 0.5 K conjecture.
- [ ] **Step 9: Commit and comment.** Commit the script: `feat(experiments): ocean-ladder analyses`. Comment on #53 with the summary numbers.

### Task 12: Demo: offline calibration of Codron against E1 (issue #50, O12)

**Files:**
- Create: `scripts/experiments/codron_offline_calibration.py`

**Interfaces:**
- Consumes: `layer_convergence`, `deep_steady_state` (Task 6); `split_parameters` (Task 2); E1's daily output (years 2–11) and the observed SST file.
- Produces: `codron_offline_calibration.py --amip-run DIR`, which writes `debug_data/ocean_ladder/calibration.json` and figures.

- [ ] **Step 1: Inputs.**
  - Monthly climatologies of F (net downward surface heat flux from the four radiative and two turbulent fields) and τ from E1 years 2–11.
  - The observed monthly SST on the model grid.
  - The ice-free mask: sea cells where the observed SST ≥ 271.85 K in every month.
- [ ] **Step 2: Misfit.**
  - θ = log(ekman_friction, gm_diffusivity, horizontal_diffusivity).
  - T₂(θ) = `deep_steady_state` with those numbers.
  - C̄₁(θ) = mean over months of c1(T_obs,m, T₂, τ_m).
  - J(θ) = Σ_mask area · [(C̄₁ − ⟨C̄₁⟩) + (F̄ − ⟨F̄⟩)]², with ⟨·⟩ the area mean over the mask.
- [ ] **Step 3: Fit** from Case 7b with `jax.scipy.optimize.minimize(method="BFGS")`.
  - Check `jax.grad(J)` against central differences at Case 7b (relative error ≤ 1e-4) before fitting.
  - Report the cells where the solved T₂ exceeds the annual-mean T_obs.
- [ ] **Step 4: Identifiability.** The Gauss–Newton matrix JᵀJ at the optimum, from `jax.jacfwd` of the residual vector. Report its eigenvalues and eigenvectors, and J at Case 7b and at the optimum.
- [ ] **Step 5: Figures.** Fitted and target implied transport against latitude; the eigenvectors as bar charts. Follow the teaching-notebook figure style.
- [ ] **Step 6: Commit and comment.** `feat(experiments): offline calibration of Codron against the AMIP run`. Comment on #50 with the fitted values and eigenvalues.

---

## Execution notes

- **Task order:** 1 → 2 → 3 → 4 → 5, 6, 7 (any order; 6 is on the critical path) → 8 → 9 → 10 → 11, 12. Task 7 may run in parallel with 8–10.
- **Dispatch:** Tasks 3, 6, 7 and 12 need design judgment (numerics, JAX control flow, implicit differentiation). Dispatch them to `sdd-implementer-escalated`. The rest go to `sdd-implementer`.
- Tasks 9 and 10 launch long runs. The executor starts them and returns; it does not wait in a loop.
