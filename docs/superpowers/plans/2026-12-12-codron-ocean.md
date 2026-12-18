# Codron Two-Layer Ocean (DSOM Case 7b) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a two-layer "dynamical slab" ocean (Codron 2012; Bhatnagar et al. 2026, Case 7b) to climt with NumPy and JAX kernels, and compare it with a pure slab ocean in an aquaplanet.

**Architecture:** One sympl `Stepper`, `CodronOcean`, owns the open-ocean surface energy balance and the temperatures of both layers on the atmosphere's (lat, lon) grid. It is advanced by climt's own `build_column_model`, never by `GFSDynamicalCore`. Transport is finite-volume on cell faces, with zero flux through any face that touches a non-sea cell, ported from the Generic-PCM rev 3423 Fortran. The atmosphere runs as it does today. A small accumulator averages the atmosphere's surface fluxes and wind stress over the coupling interval and hands them to the ocean. A new `SurfaceLayerDiagnostics` component reports T2m, q2m, U10 and V10.

**Tech Stack:** Python and vectorised NumPy (no numba or scipy needed), optional JAX (x64), sympl, climt `build_column_model`, `gfs_dynamical_core` for the atmosphere, pytest in the `climt` conda env.

**Spec:** the "Model specification" section of this document. It was checked against these sources:
- Codron (2012), Clim. Dyn. 38:379 (Zotero `RWD2AEUP`)
- Bhatnagar et al. (2026), GMD 19:3285 (Zotero `NHEER23I`)
- the Fortran in `~/github/trunk_r3423/LMDZ.GENERIC/libf/phystd/`: `slab_heat_transp_mod.F90` (`slab_ekman2`, `divgrad_phy`) and `ocean_slab_mod.F90` (`ocean_slab_noice`)

Where the paper and the code disagree, the code wins. The disagreements are listed at the end of the spec.

## Global Constraints

- New code runs on NumPy alone: no numba requirement, no scipy, no compiled extension. The Pyodide wheel must keep working. The vectorised NumPy kernels are the reference implementation (the "oracle").
- `import climt` must not import JAX. JAX code lives only in `kernels_jax.py` files, is imported lazily, and calls `climt._core.jax_support.require_x64` before computing. Components dispatch to it when any state value is a `jax.Array`; follow `climt/_components/cork/lw/component.py`.
- The ocean is never put in `GFSDynamicalCore`'s component list. It is stepped by `build_column_model(state, timestep=..., steppers=[ocean])`.
- The constructor defaults are the Case 7b values in the parameter table below.
- Run Python and pytest with `conda run -n climt ...`.
- Experiment scripts go in `scripts/experiments/`. Their output (netCDF, figures) goes in `debug_data/` at the repo root.
- Branch: `feature/codron-ocean`, from `develop`.
- JAX test files start with `jax = pytest.importorskip("jax")` and `pytestmark = pytest.mark.jax`, and enable x64. Follow `tests/test_cork_lw_kernels_jax_parity.py`.
- Keep face-value reconstruction in small standalone functions (`face_value_centred`, `face_value_upstream`). They are the seam where a future numerics library (WENO, limiters) can plug in. Do **not** change the schemes now: Case 7b's ε, κ and D were tuned with these schemes, including the implicit diffusion of zonal upstream advection.

## Review Focus

1. **Latitude order.** climt grids are north-first (`get_grid` gives 68.8°, 41.4°, … for `ny=6`). Results must not depend on the order. Test: Task 1, `test_descending_and_ascending_give_same_geometry`.
2. **Land and sea-ice cells in the grid.** They must keep their values, close their faces and produce no NaN. Tests: Task 2, `test_land_cells_unchanged_and_faces_closed`; Task 4, `test_non_sea_cells_untouched`.
3. **A row exactly at the equator** (regular grid, odd `ny`, so f = 0). Tendencies must stay finite. Test: Task 2, `test_regular_grid_with_equator_row`.
4. **A coupling interval longer than the polar-row diffusion limit** (Δx²/2D_eff ≈ 10 h at 128×62). Sub-stepping must keep it stable. Test: Task 3, `test_long_step_is_substepped_and_stable`.
5. **Use with `Scenarios`,** where columns are independent copies. The ocean couples columns, so it must be refused. Test: Task 4, `test_refuses_scenarios`.

---

## Model specification

**Grid (finite volume on the atmosphere's grid).**
- Work internally with rows ordered south to north. Flip on entry and exit if the state is north-first.
- Row j sits at latitude φ_j, column i at longitude λ_i. Δλ = 2π/nlon. The radius a comes from `get_constant("planetary_radius", "m")` and Ω from `get_constant("planetary_rotation_rate", "s^-1")`.
- **Cell edges.** If the latitudes match Gaussian nodes (arcsin of `numpy.polynomial.legendre.leggauss(nlat)` nodes, to within 1e-6 rad), the edge sines are the cumulative Gaussian weights: sin φ_edge = −1 + cumsum(w), south to north. Cell areas then equal the dycore's quadrature weights. Otherwise put the edges at midpoints between rows, with ±90° at the ends.
- **Cell area:** A_j = a² Δλ (sin φ_{j+½} − sin φ_{j−½}).
- **Meridional faces.** There are nlat+1 of them; face k lies between row k−1 (south) and row k (north). Faces 0 and nlat are the poles and are always closed.
  - Face length: L_m = a cos φ_k Δλ, at the edge latitude.
  - Centre spacing: Δy = a (φ_k − φ_{k−1}).
- **Zonal faces.** Face i lies between columns i and i+1, wrapping periodically.
  - Length: L_z = a (φ_{j+½} − φ_{j−½}).
  - Spacing: Δx = a cos φ_j Δλ.
- **Open faces.** A cell is sea where `area_type == "sea"`. A face is open only if both of its cells are sea and it is not a polar face.
- **Coriolis terms.** f = 2Ω sin φ. At meridional faces, β = 2Ω cos φ / a.

**Wind-driven mass flux** (kg per metre of face per second).
- Near-equator weight: w = exp(−f²/ε²) when `sverdrup=True`, or w = ε²/(f² + ε²) when `sverdrup=False`.
- Safe Coriolis parameter: f_s = sign(f) · max(|f|, ε/100), taking sign(0) = +1.
- At a meridional face (northward positive), τ is the area-weighted mean of the two rows: (A_s τ_s + A_n τ_n)/(A_s + A_n). Then

      M_m = (1 − w)(−τx/f_s) + w τy/ε − w (∂τx/∂y)/β,   ∂τx/∂y = (τx_n − τx_s)/Δy

  The last term is present only when `sverdrup=True`.
- At a zonal face (eastward positive), τ is the mean of the two cells, and f and w are taken at the row latitude:

      M_z = (1 − w) τy/f_s + w τx/ε

- With `sverdrup=False` these reduce exactly to Codron Eq. 3: M_x = (ετx + fτy)/(ε² + f²) and M_y = (ετy − fτx)/(ε² + f²).

**Gent–McWilliams (GM) mass flux.** It acts on meridional faces only; the zonal GM flux is zero.
- Layer-mean temperature: T̄ = (Ts + Td)/2.
- Vertical temperature difference at the face: ΔzT = max(½[(Ts−Td)_s + (Ts−Td)_n], 0.25 K).
- Slope: σ = clip((T̄_n − T̄_s)/Δy · L_gm / ΔzT, −σ_max, +σ_max).
- Flux in the surface layer: M_gm = −ρ κ σ. The deep layer gets −M_gm.

**Heat fluxes through faces** (units K kg s⁻¹; layer 1 is the surface, layer 2 the deep layer). These apply to the Ekman and GM mass fluxes separately.
- Meridional faces use centred face values:
  H₁ = M L_m ½(Ts_s + Ts_n),  H₂ = −M L_m ½(Td_s + Td_n).
- Zonal faces use upstream values (the deep flow runs opposite to the surface flow):
  if M_z ≥ 0: H₁ = M_z L_z Ts_west and H₂ = −M_z L_z Td_east;
  otherwise H₁ = M_z L_z Ts_east and H₂ = −M_z L_z Td_west.
- **Vertical mass flux of a cell** (kg s⁻¹, upward positive): W = Σ over the cell's faces of the outward surface-layer flux M·L. Compute it separately for Ekman (W_ek) and GM (W_gm).
- **Vertical temperature.** Choose it upstream, on the sign of the *combined* flux: T̂ = Td if W_ek + W_gm > 0, else T̂ = Ts.
- **Cell tendencies for each process p:**
  G₁ = (net inflow of H₁) + W_p T̂,  G₂ = (net inflow of H₂) − W_p T̂,
  ∂Ts/∂t = G₁/(A ρ Hs),  ∂Td/∂t = G₂/(A ρ Hd).

**Horizontal diffusion.** Each layer is diffused on its own, with centred differences and closed faces masked.
- Effective diffusivity: D_eff = D · L_ref / (Hs + Hd). With the defaults that is 8000 · 50/200 = 2000 m² s⁻¹.
- Flux through a face: −D_eff · ΔT/spacing · length. The tendency is the net inflow divided by A.

**One ocean step** of length dt (the coupling interval):
1. Run n = ceil(dt / substep_seconds) sub-steps of length δt = dt/n. In each sub-step:
   a. Compute the Ekman and GM tendencies from the temperatures at the start of the sub-step. Apply the Ekman update, then the GM update, both computed from those same starting temperatures.
   b. Compute diffusion from the updated temperatures and apply it.
2. On open-sea cells: Ts += dt · F_net / (ρ c Hs), where F_net is the mean net downward surface heat flux over the step.
3. Convective adjustment: wherever Td > Ts, set both to (Hs Ts + Hd Td)/(Hs + Hd).
4. There is no freezing and no sea ice; open water may cool below 271.35 K. Non-sea cells keep their Ts and Td.

The wind stress used in step 1 is the mean over the coupling interval.

**Parameters (constructor defaults = Case 7b).**

| name | value | | name | value |
|---|---|---|---|---|
| `mixed_layer_depth` Hs | 50 m | | `gm_diffusivity` κ | 2000 m² s⁻¹ |
| `deep_layer_depth` Hd | 150 m | | `gm_max_slope` σ_max | 2e-3 |
| `sea_water_density` ρ | 1026 kg m⁻³ | | `gm_vertical_scale` L_gm | 500 m |
| `sea_water_heat_capacity` c | 3994 J kg⁻¹ K⁻¹ | | `gm_minimum_stratification` | 0.25 K |
| `ekman_friction` ε | 1e-5 s⁻¹ | | `horizontal_diffusivity` D | 8000 m² s⁻¹ |
| `ekman`, `sverdrup` | True, True | | `diffusivity_reference_depth` L_ref | 50 m |
| `gent_mcwilliams` | True | | `diffusion`, `convective_adjustment` | True, True |
| `substep_seconds` | 3600 s | | | |

The pure-slab arm is `CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False)`.

**Diagnostics** (means over the step).
- `ocean_heat_convergence_from_ekman`, `..._from_gent_mcwilliams` and `..._from_diffusion`, in W m⁻². Each is the column total over both layers: ρ c (Hs ΔTs + Hd ΔTd)/dt for that process.
- `ocean_upward_mass_flux`: (W_ek + W_gm)/A, in kg m⁻² s⁻¹.
- `surface_specific_humidity`: saturation humidity at the new Ts on open sea; passed through unchanged elsewhere.

**Where the paper and the code disagree** (the code is implemented; list these in the docs):
- The paper's Eqs. 6–7 give the convective flux F_c the same sign in both layers.
- Codron 2012 Eq. 7 prints −D∆Ts.
- The code's default κ is 1000; the paper's Case 7b uses 2000.
- The GM vertical scale is hard-coded at 500 m. The layer centres are 100 m apart.
- Diffusion is normalised by 50/ΣH.
- The paper says the curl-driven flux replaces the frictional flux near the equator. In the code the frictional τy/ε term keeps full weight there in both modes.

---

### Task 1: Ocean grid geometry

**Files:**
- Create: `climt/_components/codron_ocean/__init__.py`, `climt/_components/codron_ocean/geometry.py`
- Test: `tests/test_codron_ocean_geometry.py`

**Interfaces:**
- Produces: `OceanGrid(NamedTuple)`, with all arrays ordered south to north:
  - `lat` (nlat,) in rad; `area` (nlat, nlon)
  - `len_m`, `dy_m`, `f_m`, `beta_m` (nlat+1,)
  - `len_z`, `dx_z`, `f_c` (nlat,)
  - `open_m` (nlat+1, nlon) and `open_z` (nlat, nlon), as float 0/1
  - `sea` (nlat, nlon), as float 0/1
  - `flipped` (bool: whether the model order is north-first)
- Produces: `build_ocean_grid(latitude_deg, longitude_deg, area_type, radius, rotation_rate) -> OceanGrid`. The first three arguments are 2-D (lat, lon) model-order arrays.
- Produces: `to_ocean_order(x, grid)` and `to_model_order(x, grid)`. Each flips axis 0 when `grid.flipped`.

- [ ] **Step 1: Write the failing tests.**
  - `test_area_sums_to_sphere`: for `get_grid(nx=128, ny=62)` (Gaussian) and `get_grid(nx=16, ny=9, latitude_grid="regular")`, `grid.area.sum()` equals 4πa² to rtol 1e-12.
  - `test_gaussian_areas_match_quadrature_weights`: `grid.area.sum(axis=1) / (2π a²)` equals the `leggauss(62)` weights to rtol 1e-12.
  - `test_polar_faces_closed`: `open_m[0]` and `open_m[-1]` are all 0.
  - `test_land_closes_faces`: a single `"land"` cell in an all-sea 16×8 grid closes exactly its 2 meridional and 2 zonal faces.
  - `test_descending_and_ascending_give_same_geometry`: the same grid with rows reversed gives identical `OceanGrid` arrays and the opposite `flipped`.
- [ ] **Step 2: Run them and confirm they fail.**
  Run: `conda run -n climt pytest tests/test_codron_ocean_geometry.py -v`. Expected: ImportError.
- [ ] **Step 3: Implement `geometry.py` as described under "Grid" in the spec.** Build it with NumPy only. Read area_type as strings with `.astype(str)`, as `SlabSurface` does.
- [ ] **Step 4: Run the tests again.** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat(codron-ocean): finite-volume geometry on the atmosphere grid"`

### Task 2: Ekman and GM transport (NumPy reference)

**Files:**
- Create: `climt/_components/codron_ocean/kernels.py`
- Test: `tests/test_codron_ocean_transport.py`

**Interfaces:**
- Consumes: `OceanGrid` and `build_ocean_grid` (Task 1).
- Produces: `OceanParameters(NamedTuple)`, with every field in the parameter table and the table values as defaults. It is hashable, so it can be a static JAX argument.
- Produces: `wind_mass_fluxes(tau_x, tau_y, grid, params) -> (m_merid (nlat+1, nlon), m_zonal (nlat, nlon))`, in kg m⁻¹ s⁻¹, already multiplied by the open-face masks.
- Produces: `gm_mass_flux(ts, td, grid, params) -> m_merid (nlat+1, nlon)`.
- Produces: `face_value_centred(t_south, t_north)` and `face_value_upstream(t_from, t_to, mass_flux)`. These are the seam.
- Produces: `transport_tendencies(ts, td, tau_x, tau_y, grid, params) -> dict`, with keys `"ekman"` and `"gent_mcwilliams"` (each a pair `(dts_dt, dtd_dt)` in K s⁻¹) and `"upward_mass_flux"` (kg m⁻² s⁻¹). The vertical upstream choice uses the sign of W_ek + W_gm, as the spec says.
- All inputs are in ocean (south-to-north) order.

- [ ] **Step 1: Write the failing tests.** Use a 32×16 Gaussian grid unless noted, with Ts = 300 − 30 sin²φ and Td = Ts − 5.

```python
def test_uniform_temperature_gives_no_tendency():
    # Ts = Td = 290 everywhere, random tau: every tendency is 0 (atol 1e-15)

def test_transport_conserves_heat():
    # random Ts > Td, random tau, a 3x3 land block; for each process
    # sum(A*rho*(Hs*dts + Hd*dtd)) / sum(A*rho*(Hs*|dts| + Hd*|dtd|)) < 1e-12

def test_sverdrup_off_matches_codron_eq3():
    # uniform tau (0.05, 0.02): m_zonal == (eps*tx + f*ty)/(eps**2 + f**2) and
    # m_merid == (eps*ty - f*tx)/(eps**2 + f**2) on open faces, rtol 1e-12

def test_easterlies_drive_poleward_flow_and_equatorial_cooling():
    # tau_x = -0.07*cos(3*phi), tau_y = 0: m_merid > 0 on faces at 5-25N and
    # < 0 at 5-25S; Ekman dTs/dt < 0 on the two rows nearest the equator

def test_upstream_vertical_exchange():
    # Ts = 300 and Td = 295 everywhere (horizontally uniform), tau_x = -0.07*cos(3*phi):
    # where W < 0 (downwelling) Ekman dTs/dt == 0 (atol 1e-15);
    # where W > 0 (upwelling) Ekman dTs/dt == W*(Td - Ts)/(rho*Hs), rtol 1e-12
    # (W here is upward_mass_flux in kg m-2 s-1)

def test_gm_is_downgradient_diffusion_when_uncapped():
    # zonally uniform Ts, Td with small gradients (cap not reached), Ts - Td >= 2 K.
    # Northward GM transport across face k, F_k = -sum over rows south of k of
    # sum_i A*rho*(Hs*dTs + Hd*dTd), equals
    # sum_i -rho*kappa*L_gm*(Tbar_n - Tbar_s)/dy_m[k] * len_m[k], rtol 1e-12

def test_gm_slope_cap():
    # a 20 K jump across one face with Ts - Td = 1 K: |m_merid| == rho*kappa*2e-3

def test_regular_grid_with_equator_row():
    # get_grid(nx=16, ny=9, latitude_grid="regular") has a row at 0 deg:
    # every output is finite

def test_land_cells_unchanged_and_faces_closed():
    # 3x3 land block: tendencies exactly 0 on land; mass fluxes 0 on faces touching land
```

- [ ] **Step 2: Run the tests and confirm they fail.** Run: `conda run -n climt pytest tests/test_codron_ocean_transport.py -v`
- [ ] **Step 3: Implement `kernels.py` from the "Wind-driven mass flux", "GM mass flux" and "Heat fluxes" parts of the spec.** Use vectorised NumPy (`np.roll` for the periodic zonal direction, slicing for meridional faces). Write no Python loops over cells.
- [ ] **Step 4: Run the tests again.** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat(codron-ocean): Ekman, Sverdrup and GM transport kernels"`

### Task 3: Diffusion, convective adjustment and the full step (NumPy)

**Files:**
- Modify: `climt/_components/codron_ocean/kernels.py`
- Test: `tests/test_codron_ocean_step.py`

**Interfaces:**
- Consumes: `transport_tendencies` and `OceanParameters` (Task 2).
- Produces: `diffusion_tendencies(ts, td, grid, params) -> (dts_dt, dtd_dt)`.
- Produces: `convective_adjustment(ts, td, sea, params) -> (ts, td)`.
- Produces: `ocean_step(ts, td, forcing, grid, params, dt) -> (ts, td, diagnostics)`.
  - `forcing` keys: `"net_downward_heat_flux"`, `"tau_x"`, `"tau_y"`.
  - `diagnostics` keys: `"ekman"`, `"gent_mcwilliams"`, `"diffusion"` (W m⁻², column totals) and `"upward_mass_flux"`.
  - The order of operations is exactly "One ocean step" in the spec.

- [ ] **Step 1: Write the failing tests.**
  - `test_diffusion_conserves_each_layer`: Σ A·dT/dt = 0 for each layer separately, relative to Σ A·|dT/dt|, to < 1e-12. Include a land block.
  - `test_diffusion_smooths_checkerboard`: a ±1 K checkerboard; the maximum |T − mean| falls after one step.
  - `test_convective_adjustment_conserves_and_stabilises`: where Td > Ts, both end up at (Hs·Ts + Hd·Td)/(Hs + Hd); Σ A(Hs·Ts + Hd·Td) is unchanged to rtol 1e-14; cells with Ts ≥ Td are untouched.
  - `test_step_energy_budget`: with all processes on, random forcing and a land block, Σ A ρ c (Hs·ΔTs + Hd·ΔTd) equals dt · Σ_sea A·F_net to rtol 1e-12.
  - `test_pure_slab_step`: with all flags off, ΔTs = dt·F/(ρ c Hs) on sea cells and Td is unchanged.
  - `test_long_step_is_substepped_and_stable`: 128×62 Gaussian grid, dt = 86 400 s, diffusion only, a ±1 K checkerboard on the two polar rows. The step uses 24 sub-steps, and over 10 steps the maximum |T − zonal mean| never increases.
- [ ] **Step 2: Run the tests and confirm they fail.** Run: `conda run -n climt pytest tests/test_codron_ocean_step.py -v`
- [ ] **Step 3: Implement the three functions.**
- [ ] **Step 4: Run `tests/test_codron_ocean_*.py`.** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat(codron-ocean): diffusion, convective adjustment and sub-stepped ocean step"`

### Task 4: `CodronOcean` component

**Files:**
- Create: `climt/_components/codron_ocean/component.py`
- Modify:
  - `climt/_components/codron_ocean/__init__.py`, `climt/_components/__init__.py`, `climt/__init__.py`: export `CodronOcean`.
  - `climt/_core/initialization.py`: register `deep_ocean_temperature` (290 K, domain `"ocean_horizontal"`) and `surface_net_downward_heat_flux` (0 W m⁻², domain `"surface"`).
  - `climt/_core/column_model.py`: the scenario guard near line 75 also refuses any component with `couples_columns = True`, with a message naming it.
- Test: `tests/test_codron_ocean_component.py`

**Interfaces:**
- Consumes: `build_ocean_grid`, `ocean_step`, `OceanParameters`, and `calculate_q_sat(surf_temp, surf_press, Rd, Rv)` from `climt/_core/util.py`.
- Produces: `class CodronOcean(sympl.Stepper)`.
  - The constructor takes every parameter in the table as a keyword, with the same names, plus `**kwargs`.
  - Class attributes: `has_jax_kernel = True` and `couples_columns = True`.
  - Inputs (all dims `["lat", "lon"]`): `latitude`, `longitude`, `area_type`, `surface_temperature`, `deep_ocean_temperature`, `surface_net_downward_heat_flux`, `surface_downward_eastward_stress`, `surface_downward_northward_stress` (N m⁻²), `surface_air_pressure`, `surface_specific_humidity`.
  - Outputs: `surface_temperature` and `deep_ocean_temperature`.
  - Diagnostics: `surface_specific_humidity`, `ocean_heat_convergence_from_ekman`, `ocean_heat_convergence_from_gent_mcwilliams`, `ocean_heat_convergence_from_diffusion` (W m⁻²), and `ocean_upward_mass_flux` (kg m⁻² s⁻¹).
  - Cache the `OceanGrid` and rebuild it when the latitude, longitude or area_type values change.

- [ ] **Step 1: Write the failing tests.**
  - `test_default_state_has_ocean_fields`: `get_default_state([CodronOcean()], grid_state=get_grid(nx=16, ny=8))` contains `deep_ocean_temperature` and `surface_net_downward_heat_flux`.
  - `test_runs_in_build_column_model`: `build_column_model(state, timestep=timedelta(hours=1), steppers=[CodronOcean()])`, then `model.step()`.
    - With zero stress, uniform temperatures and F = 100 W m⁻², Ts rises by 3600·100/(1026·3994·50) K to rtol 1e-12.
  - `test_refuses_scenarios`: the same call with `scenarios=Scenarios(2)` raises `CompileError`, and the message contains `"CodronOcean"`.
  - `test_pure_slab_matches_slab_surface`: build an aquaplanet state with surface radiative and turbulent fluxes set.
    - Run `CodronOcean` with all flags off, using ρ and c equal to the state's `sea_water_density` and `surface_thermal_capacity`, for one 1 h step.
    - Feed it F = SW↓ − SW↑ + LW↓ − LW↑ − SH − LH at interface 0, the surface.
    - The change in Ts must equal 3600 × `SlabSurface`'s tendency to rtol 1e-12.
  - `test_non_sea_cells_untouched`: land and sea_ice cells keep Ts, Td and surface_specific_humidity exactly.
  - `test_surface_humidity_is_saturated_on_sea`: on sea cells, `surface_specific_humidity` equals `calculate_q_sat(Ts_new, p_s, Rd, Rv)`.
- [ ] **Step 2: Run the tests and confirm they fail.** Run: `conda run -n climt pytest tests/test_codron_ocean_component.py -v`
- [ ] **Step 3: Implement the component, the registrations and the guard.** `array_call(state, timestep)` converts to ocean order, calls `ocean_step`, and converts back.
- [ ] **Step 4: Run `tests/test_codron_ocean_*.py`, `tests/test_column_model.py` and `tests/test_slab_ocean_transport.py`.** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat(codron-ocean): CodronOcean stepper, state fields, scenario guard"`

### Task 5: JAX kernels

**Files:**
- Create: `climt/_components/codron_ocean/kernels_jax.py`
- Modify: `climt/_components/codron_ocean/component.py` (dispatch)
- Test: `tests/test_codron_ocean_jax.py`

**Interfaces:**
- Consumes: the `OceanGrid` fields, `OceanParameters`, and the `ocean_step` contract (Task 3).
- Produces: `grid_to_jax(grid) -> OceanGrid` (the same NamedTuple holding `jnp` arrays).
- Produces: `ocean_step_jax(ts, td, forcing, grid, params, dt) -> (ts, td, diagnostics)`, with the same keys and meaning as `ocean_step`.
  - `params` and `dt` are static arguments to `jax.jit`.
  - Sub-steps run in `jax.lax.fori_loop`.
  - Masks are applied with multiplication or `jnp.where`. No boolean indexing, and no Python branching on array values.
- Component: when any state value is a `jax.Array`, `array_call` calls `require_x64` and then `ocean_step_jax`. The geometry is still built host-side from NumPy `area_type`.

- [ ] **Step 1: Write the failing tests.**
  - `test_step_parity_with_numpy`: a 32×16 grid with a land block, random fields, Case 7b, three 3 h steps. JAX and NumPy agree to rtol 1e-12 and atol 1e-12, including the diagnostics.
  - `test_pure_slab_parity`: the same with every flag off.
  - `test_gradient_matches_finite_difference`: g(s) is the area-mean Ts after four 1 h steps with τx multiplied by s. Choose fields with Ts − Td ≥ 2 K everywhere. `jax.grad(g)(1.0)` matches the central difference with h = 1e-4 to rtol 1e-5.
  - `test_component_dispatches_to_jax`: `CodronOcean().array_call(raw_state_with_jnp_arrays, timedelta(hours=1))` returns `jax.Array` outputs. Leave `area_type`, `latitude` and `longitude` as NumPy arrays.
- [ ] **Step 2: Run the tests and confirm they fail.** Run: `conda run -n climt pytest tests/test_codron_ocean_jax.py -v`
- [ ] **Step 3: Implement `kernels_jax.py` and the dispatch.**
- [ ] **Step 4: Run the JAX test file, plus the existing check that `import climt` stays JAX-free (`tests/no_jax_shim`).** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat(codron-ocean): differentiable JAX step with parity tests"`

### Task 6: `SurfaceLayerDiagnostics` (T2m, q2m, U10, V10)

**Files:**
- Create: `climt/_components/surface_layer_diagnostics/__init__.py`, `component.py`, `kernels.py`, `kernels_jax.py`
- Modify: `climt/_components/__init__.py`, `climt/__init__.py`
- Test: `tests/test_surface_layer_diagnostics.py`

**Interfaces:**
- Produces: `class SurfaceLayerDiagnostics(sympl.DiagnosticComponent)`, constructed with `(roughness_length=3.21e-5, minimum_wind_speed=1.0, **kwargs)`. The roughness default matches `SimpleBoundaryLayer`.
  - Inputs, at the lowest model level (index 0): `air_temperature`, `specific_humidity`, `eastward_wind`, `northward_wind`, `air_pressure` (`["mid_levels", "*"]`).
  - Inputs, at the surface: `surface_air_pressure`, `surface_temperature`, `surface_specific_humidity`, `area_type` (`["*"]`).
  - Diagnostics (`["*"]`): `air_temperature_at_2m`, `specific_humidity_at_2m`, `eastward_wind_at_10m`, `northward_wind_at_10m`. These names are also produced by `SecondBEST`, so do not use both in one model; say so in the docstring.
- Produces, in `kernels.py`, vectorised versions of `BestSurfaceLayer.__call__` and `SurfaceLayer.interpolate_to_height` (`climt/_components/second_best/processes/surface_layer.py`), with the same formulas and clamps:
  - `best_drag(z1, z0, wind, t_surf, t_air, over_sea) -> (c_dm, c_dh, c_dn)`
  - `interpolate_wind(...)` and `interpolate_scalar(...)`
- The lowest-level height is z1 = max((R_d T₁/g) ln(p_s/p₁), 2 m), as in `SecondBEST`. Wind speed is floored at `minimum_wind_speed`. U10 and V10 keep the direction of the lowest-level wind.

- [ ] **Step 1: Write the failing tests.**
  - `test_matches_secondbest_scalar_code`: for 200 random columns over sea and land, the vectorised outputs equal a loop over the existing scalar `BestSurfaceLayer` and `interpolate_to_height`, to rtol 1e-12.
  - `test_neutral_profile_is_log_law`: with Ts = T₁ (Ri = 0), U10 = U₁ · ln(10/z0)/ln(z1/z0) to rtol 1e-10.
  - `test_bounds`: T2m lies between Ts and T₁; |U10| ≤ |U₁|.
  - `test_jax_parity`: marked `jax`; JAX and NumPy agree to rtol 1e-12.
- [ ] **Step 2: Run the tests and confirm they fail.** Run: `conda run -n climt pytest tests/test_surface_layer_diagnostics.py -v`
- [ ] **Step 3: Implement the component and both kernels.**
- [ ] **Step 4: Run the tests again.** Expected: all PASS.
- [ ] **Step 5: Commit.** `git commit -m "feat: SurfaceLayerDiagnostics for 2 m and 10 m fields (NumPy + JAX)"`

### Task 7: Coupling helper and the aquaplanet experiment

**Files:**
- Create: `climt/_components/codron_ocean/coupling.py`, `scripts/experiments/codron_aquaplanet.py`, `scripts/experiments/codron_aquaplanet_analysis.py`
- Test: `tests/test_codron_ocean_coupling.py`

**Interfaces:**
- Produces: `class SurfaceForcingAccumulator`.
  - Constructor: `(stress_names=("eastward_wind_stress", "northward_wind_stress"))`.
  - `add(state)`: from a sympl state, accumulate F = SW↓ − SW↑ + LW↓ − LW↑ − SH − LH at interface index 0 (the surface: p_int[0] = 101 320 Pa in the default state), plus the two stresses.
  - `mean() -> dict` with keys `surface_net_downward_heat_flux`, `surface_downward_eastward_stress` and `surface_downward_northward_stress`, each as (lat, lon) arrays. It raises `ValueError` when nothing has been added.
  - `reset()` and `count`.
- Consumes: `CodronOcean` (Task 4) and `SurfaceLayerDiagnostics` (Task 6).

- [ ] **Step 1: Write the failing tests.**
  - `test_mean_of_constant_inputs`: adding the same state 6 times gives its own F and τ.
  - `test_net_flux_matches_slab_surface`: F equals `SlabSurface`'s net flux on sea cells for the same state.
  - `test_stress_sign`: one `SimpleBoundaryLayer` step on a column with u = +5 m s⁻¹ gives `eastward_wind_stress > 0`, which passes through as a positive `surface_downward_eastward_stress`. That is the direction of stress on the ocean.
- [ ] **Step 2: Run them, implement `coupling.py`, and run them again.** Run: `conda run -n climt pytest tests/test_codron_ocean_coupling.py -v`. Expected: FAIL, then PASS.
- [ ] **Step 3: Write `scripts/experiments/codron_aquaplanet.py`.**
  - **CLI:** `--ocean {slab,codron}`, `--years`, `--days` (overrides `--years`), `--nx 128 --ny 62`, `--timestep 600`, `--coupling-steps 6` (1 h), `--radiation-every 6`, `--output debug_data/codron_aquaplanet/<ocean>`, `--restart PATH`, `--seed 0`.
  - **Atmosphere:** `GFSDynamicalCore` with `number_of_damped_levels=5` and this component list:
    - `UpdateFrequencyWrapper(RRTMGShortwave())` and `UpdateFrequencyWrapper(RRTMGLongwave())`
    - `EmanuelConvection()`
    - `TimeDifferencingWrapper(GridScaleCondensation())`
    - `TimeDifferencingWrapper(SimpleBoundaryLayer(surface_fluxes="bulk"))`

    The ocean is not in this list.
  - **Insolation:** perpetual equinox, diurnal mean, zero obliquity, matching the paper's first aquaplanet. Set `zenith_angle = radians(|latitude|)`, fixed, and `set_constant("stellar_irradiance", 1361/π ≈ 433.2, "W m^-2")`. That gives the diurnal-mean equinox insolation, with a global mean of 340 W m⁻². Surface albedo is 0.07 for both direct and diffuse.
  - **State:** `get_default_state([dycore, ocean], grid_state=get_grid(nx, ny))`. The ocean declares `latitude` as `["lat", "lon"]`, as the dycore does, so the two combine.
  - **Ocean:** `CodronOcean()` for codron; `CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False)` for slab. Build it with `build_column_model(state, timestep=coupling_steps*timestep, steppers=[ocean])`.
  - **Initial conditions (both arms the same):** Ts = 300 − 40 sin²φ; Td = (2/3)·Ts + (1/3)·271.35 (Codron's 1.5-layer formula, about 10 K below Ts in the tropics); `surface_specific_humidity` = q_sat(Ts); u perturbed by 1e-2·randn with `--seed`.
  - **Loop, every atmosphere step:**
    1. dycore step;
    2. `state.update(SurfaceLayerDiagnostics()(state))`;
    3. `accumulator.add(state)`.

    **Every `coupling-steps` steps:**
    1. write `accumulator.mean()` and the current `surface_air_pressure` into `ocean_model.state`;
    2. `ocean_model.step()`;
    3. copy `surface_temperature`, `deep_ocean_temperature` and `surface_specific_humidity` back into the sympl state;
    4. check ocean energy closure: |Σ A ρ c (Hs·ΔTs + Hd·ΔTd) − dt·Σ A·F| / (dt·Σ A·|F|) < 1e-9, and raise otherwise;
    5. `accumulator.reset()`.
  - **Output:**
    - every 30 days, means of the zonal means of Ts, Td, precipitation (`convective_precipitation_rate` plus GridScaleCondensation's rate), F_net, the three ocean heat-convergence diagnostics, `ocean_upward_mass_flux`, both stresses, T2m, q2m, U10 and V10;
    - 2-D means over the final year;
    - a checkpoint every model year (all state arrays, the ocean model's state, and the time). A restart does not need to be bit-identical, because GFS keeps internal time-stepping state.
- [ ] **Step 4: Smoke test.**
  - Run `conda run -n climt python scripts/experiments/codron_aquaplanet.py --ocean codron --days 2`, then the same with `--ocean slab`.
  - Expected: both finish with every field finite and no closure error, and each prints its seconds per model day.
  - Report the projected wall-clock time for 30 years. If that exceeds 5 days, re-run the smoke test with `--nx 96 --ny 48` (3.75°, the paper's latitude spacing). If the dycore rejects that grid, keep 128×62. Record the choice in the script's docstring.
- [ ] **Step 5: Write `scripts/experiments/codron_aquaplanet_analysis.py`.**
  - It reads both arms and averages the last 10 of 30 years.
  - Figures go to `debug_data/codron_aquaplanet/figures/`:
    - zonal-mean Ts and Td for both arms;
    - Ts − Td;
    - northward heat transport by process, in PW, from cumulatively summing A × convergence from the south pole;
    - transport implied by the surface flux, against the diagnosed transport;
    - precipitation;
    - T2m and U10.
  - It prints PASS/FAIL for:
    - **A1:** implied and diagnosed transport agree to within 0.02 PW at every latitude (both arms). This is a bookkeeping check: it holds by construction.
    - **A2:** slab arm, |implied transport| < 0.05 PW everywhere.
    - **A3:** codron arm, |global-mean ρ c Hd ∂Td/∂t| < 0.1 W m⁻² over the last 10 years.
    - **A4:** at 10°–25° in each hemisphere, the diagnosed Ekman transport is within 15% of c · (−τ̄x/f) · 2πa cos φ · (T̄s − T̄d).
    - **A5:** the Ekman transport is poleward at 10°–20° in both hemispheres and equatorward somewhere in 35°–55°. The mean SST over |φ| < 20° is lower in the codron arm than in the slab arm.
    - **A6:** codron arm, max |SST(φ) − SST(−φ)| < 1 K.
  - It also reports, without PASS/FAIL: the equatorial SST against the tropical SST maximum, the latitudes of the precipitation maxima (single versus double ITCZ), and the fraction of ocean area below 271.35 K.
- [ ] **Step 6: Commit.** `git commit -m "feat(codron-ocean): surface-forcing accumulator and aquaplanet experiment"`
- [ ] **Step 7: Launch the long runs.** Run 30 model years per arm, in the background, from the same initial conditions. Then run the analysis. Compare the patterns, not the magnitudes, with Codron 2012 Fig. 4–5 and Bhatnagar et al. 2026 §3.1: equatorial SST several K cooler, GM about 0.7 PW, diffusion under 0.3 PW. The atmosphere differs, so the magnitudes will too.

### Task 8: Deprecate `include_ekman`, docs, changelog

**Files:**
- Modify:
  - `climt/_components/slab_surface.py`: `include_ekman=True` emits a `DeprecationWarning` and its numbers are unchanged. The message reads: "SlabSurface(include_ekman=True) transports the surface temperature with no return flow, which overstates upwelling cooling roughly 30-fold; use CodronOcean."
  - `docs/user-guide/slab_ocean.qmd`: a callout with the same message.
  - `docs/_quarto.yml`: add the new pages.
  - `HISTORY.rst`: a changelog entry.
- Create:
  - `docs/user-guide/codron_ocean.qmd`: the spec's equations, the Case 7b table, the coupling recipe (`build_column_model` plus `SurfaceForcingAccumulator`), the paper/code disagreements, and limitations. The limitations are: no sea ice; density depends on temperature only; on an aquaplanet the Sverdrup term is an equatorial closure, not Sverdrup dynamics (there is no western boundary); and the hard-coded 500 m and 50 m scales.
  - `docs/api/CodronOcean.qmd` and `docs/api/SurfaceLayerDiagnostics.qmd`, following `docs/api/SlabSurface.qmd`.
- Test: add `test_include_ekman_warns` to `tests/test_slab_ocean_transport.py`.

- [ ] **Step 1: Write the failing test, run it, implement the warning, and run it again.** Expected: FAIL, then PASS.
- [ ] **Step 2: Write the docs pages and the changelog entry. Then render the new pages with `quarto render docs/user-guide/codron_ocean.qmd`.** Expected: no errors.
- [ ] **Step 3: Run the full suite: `conda run -n climt pytest -q`.** Expected: no new failures.
- [ ] **Step 4: Commit.** `git commit -m "docs(codron-ocean): user guide, API pages; deprecate SlabSurface include_ekman"`
