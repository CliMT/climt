# JAX ports for the three-planet slab demo: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.
>
> **Implementer: Gemini ("neon").** If the superpowers skills are not available to you, keep their discipline anyway: work the tasks in order; in each task write the test first, run it and watch it fail, implement, watch it pass, then commit. Keep a ledger file at `.superpowers/sdd/2026-12-20-jax-ports-three-planet/progress.md` (git-ignored) with one line per finished task, plus a `Ruling:` line for every deviation from this plan, saying why and what it costs if wrong. Do not push and do not merge.

**Goal:** Every component of the three-planet slab demo gets a JAX path: a JAX tridiagonal solver, the CORK optics for the Titan and TRAPPIST-1e tables, CORK shortwave, `HuangCondensation` (the demo's grid-scale condensation) and the stable boundary layer. Emanuel on Titan and the Codron freezing floor get checked, and Codron's surface humidity uses Huang's saturation formula on every planet.

**Architecture:** Each JAX kernel lives in a sibling module (`kernels_jax.py` or `*_jax.py`); the NumPy/numba kernel stays untouched as the reference. A component's `array_call` switches to JAX when any state value is a JAX array, calls `require_x64` first, and refuses by name anything it does not cover. Tables are loaded on the host and enter JAX as constants.

**Tech Stack:** Python 3.11, JAX ≥ 0.10.1 (x64), NumPy, numba, sympl, pytest.

**Spec:** `docs/superpowers/specs/2026-12-19-jax-ports-three-planet-design.md`

## Global Constraints

- Work in `/Users/joymonteiro/github/climt/.worktrees/jax-three-planet`, branch `feature/jax-three-planet`. Run tests as `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest …`.
- `import climt` stays free of JAX. No module that `import climt` loads may import `jax` at module level; JAX modules are imported inside the method that needs them (`tests/test_jax_isolation.py` enforces this).
- climt never calls `jax.config.update`; tests do, at the top of each JAX test module.
- 64-bit only: every JAX dispatch calls `require_x64(*state.values())` before anything else.
- The dispatch test is `any(is_jax_array(v) for v in state.values())` (`climt._core.jax_support`).
- Numba/NumPy numbers do not change. The only exception is Task 7 (approved by Joy, 20 Dec): Codron's surface humidity moves from Buck's formula to Huang's on every planet.
- Anything a JAX path does not support raises `NotImplementedError`. The message names the class and the offending option or table property.
- Physical constants come from the sympl registry (`get_constant`) or `get_condensible_constants()`, never from constructor keywords.
- No host conversion of traced values: no `float(x)`, `np.asarray(x)`, `initialize_numpy_arrays_with_properties` or in-place assignment on anything derived from the state, on a JAX path. The timestep is a Python object and may be converted.
- JAX test modules start with `jax = pytest.importorskip("jax")`, `pytestmark = pytest.mark.jax` and `jax.config.update("jax_enable_x64", True)`.
- Parity tolerances: `rtol=1e-10, atol=1e-12` for the solver, condensation and boundary layer. Radiation uses those of `tests/test_cork_lw_jax_integration.py`: `rtol=1e-6, atol=1e-9` on tendencies (K s⁻¹) and `rtol=1e-6, atol=1e-6` on fluxes (W m⁻²).
- Gradient checks use the `directional_fd_check` helper (Task 1), with `rtol=1e-5`.
- Never run `tests/test_hd209458b_reproduction.py`. flake8: `--max-line-length 150 --ignore E226,W504,W605,E203,W503,E704,E241`.
- Each task adds one line to the unreleased section of `HISTORY.rst` (Added, or Fixed for Task 7). Commit messages are conventional (`feat(jax): …`, `test(jax): …`).

## Review Focus

1. Night-side columns (solar zenith > 90°) on the shortwave JAX path: zero fluxes and finite gradients, not NaN. Test in Task 3.
2. Neutral or calm air in the stable boundary layer (Ri = 0, zero wind): finite gradients through `sqrt(-Ri)` and the shear. Test in Task 5.
3. State values outside a k-table's grids (T below the grid, H₂O above its top): the JAX optics clamp exactly as NumPy does. Test in Task 2.
4. The branches of Huang's saturation humidity: water colder than −100 °C (TRAPPIST-1e's upper levels reach 170 K), where the fit is floored, and e_s within 1 Pa of p or above it (Titan's upper levels), where q_sat becomes ε·e_s. The JAX path takes the same branches, with finite gradients. Test in Task 4.
5. A component called inside `jax.jit` (tracers, not concrete arrays): it works and matches eager. Test in every task.

---

### Task 1: JAX tridiagonal solver and test helpers

**Files:**
- Create: `climt/_core/tridiagonal_jax.py`
- Modify: `tests/jax_cases.py` (add `directional_fd_check`)
- Test: `tests/test_tridiagonal_jax.py`

**Interfaces:**
- Produces: `solve_tridiagonal_jax(lower, diag, upper, rhs) -> jax.Array`. It has the same layout as `climt._core.tridiagonal.solve_tridiagonal_batched`: the system runs along the last axis and leading axes are a batch; `lower` and `upper` have last-axis length n−1, `diag` and `rhs` length n.
- Produces: `directional_fd_check(loss, x, h, rtol=1e-5, seed=0) -> None` in `tests/jax_cases.py`. `loss` maps an array like `x` to a scalar. The helper draws a random direction `v` (normal, seeded) and asserts that `jax.grad(loss)(x) · v` matches `(loss(x + h v) − loss(x − h v)) / 2h` to `rtol`.

- [ ] **Step 1: Write the failing tests** in `tests/test_tridiagonal_jax.py`:
  - `test_matches_batched_numpy`: random diagonally dominant systems, batch shape `(3, 4)` and n = 20 (`diag = 4 + rand`, off-diagonals in [−1, 1]). `assert_allclose(solve_tridiagonal_jax(...), solve_tridiagonal_batched(...), rtol=1e-12)`.
  - `test_single_unknown`: n = 1 returns `rhs / diag`.
  - `test_jit_matches_eager`: `jax.jit(solve_tridiagonal_jax)` equals the eager result to 1e-14.
  - `test_gradient_matches_finite_difference`: `directional_fd_check(lambda r: jnp.sum(solve(l, d, u, r) ** 2), rhs, h=1e-6)`; the same for `diag`.
- [ ] **Step 2: Run** `pytest tests/test_tridiagonal_jax.py -v`. Expected: FAIL with ImportError.
- [ ] **Step 3: Implement `solve_tridiagonal_jax`** as the Thomas algorithm with `jax.lax.scan`: a forward sweep for c′ and d′, then a reverse scan for x. Choose Thomas over `jax.lax.linalg.tridiagonal_solve`: it follows the NumPy solver's order of operations, and its gradient comes from scan autodiff. Handle n = 1 with a Python branch on the static shape. Do not import this module from `climt/_core/__init__.py`.
- [ ] **Step 4: Run** the tests and `pytest tests/test_jax_isolation.py`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(jax): batched tridiagonal solver`.

### Task 2: Planet columns, CORK optics for every table layout, CORK longwave on Titan and TRAPPIST-1e

**Files:**
- Modify: `tests/jax_cases.py` (planet columns)
- Modify: `climt/_components/cork/optics/correlated_k_jax.py`, `climt/_components/cork/lw/kernels_jax.py`, `climt/_components/cork/lw/component.py:213-256` (the JAX refusals)
- Modify: `tests/test_jax_dispatch.py` (only if the refusal message changes break an existing match)
- Test: `tests/test_cork_jax_planets.py`

**Interfaces:**
- Produces, in `tests/jax_cases.py`:
  - `PLANETS = ("earth", "trappist1e", "titan")`.
  - `CORK_TABLES = {"earth": ("earth_low_res_lw", "earth_low_res_sw"), "trappist1e": ("trappist1e_hab1_lw", "trappist1e_hab1_sw"), "titan": ("titan_lw", "titan_sw")}`. The demo's TRAPPIST-1e is THAI Hab1.
  - `planet(name)`: a context manager. It calls `reset_atmospheric_properties()`, then `load_atmospheric_properties(name)` unless name is `"earth"`, and resets again on exit.
  - `planet_column(name, nlev=20, ncol=3, seed=0) -> dict[str, np.ndarray]`. Call it inside `planet(name)`. Pressures come from `climt.get_grid(nx=ncol, ny=1, nz=nlev, p_surf_in_Pa=ps)`, reshaped to `(nlev, ncol)` and `(nlev + 1, ncol)`, in Pa. Keys: `air_temperature`, `specific_humidity`, `air_pressure`, `air_pressure_on_interface_levels`, `surface_air_pressure`, `surface_temperature`, `surface_specific_humidity`, `eastward_wind`, `northward_wind`. Profiles, with x = p/ps:

    | planet | ps (Pa) | Ts (K) | T(p) | q(p) |
    |---|---|---|---|---|
    | earth | 101325 | 288 | max(288 x^0.19, 200) | 0.012 x³ |
    | trappist1e | 1e5 | 240 | max(240 x^0.19, 170) | 2e-3 x³ |
    | titan | 1.467e5 | 93.5 | max(93.5 x^0.11, 70) | 0.03 x² |

    Each column's T gets a seeded uniform offset in [−1, 1] K. Wind: u = 5 + 10(1 − x), v = 2(1 − x). Surface temperature: Ts + [0, −3, +3] across the columns (cycled if ncol ≠ 3), so neutral, stable and unstable surface layers are all present. Surface humidity: 1.2 × q at the lowest level.
- Produces: `compute_tau_jax(..., ndim=7)`, a new static keyword. `ndim=7` is today's path. `ndim=6` (T, log p, log X) does bilinear (T, log p) at the two X nodes, then `_x_blend`. `ndim=5` (T, log p) does bilinear interpolation, linear in k. When `ndim < 7`, `log_c` and `log_c_grid` are ignored; when `ndim == 5`, `log_x` and `log_x_grid` are too. The continuum is added only when `has_cont` is set, which needs an H₂O axis.
- Produces: `CorkLWTable` gains `ndim: int`, a Python int. `build_cork_lw_table` accepts 5-, 6- and 7-D tables and fills any absent grid with `jnp.zeros(2)`, which is never read. `cork_lw_jax` computes `log_x` only when `ndim >= 6` and `log_c` only when `ndim == 7`, using Python branches on `jtable.ndim`.
- Consumes: nothing from Task 1.

- [ ] **Step 1: Write the failing tests** in `tests/test_cork_jax_planets.py`:
  - `test_optics_parity[table]` over all six tables in `CORK_TABLES`. Load with `load_k_table`, take that planet's column, and use gas amounts = air column mass `dp/g` with shape `(1, nlev, ncol)`. H₂O mole fraction comes from q as in `CorkLongwaveRadiation`, and CO₂ is 4e-4. Compare `compute_tau_jax(..., ndim=k.ndim)` with NumPy `compute_ck_optical_depth`: `rtol=1e-10`.
  - `test_out_of_range_state_clamps_like_numpy`: on `trappist1e_hab1_lw`, set one level to T = 50 K and another to an H₂O mole fraction of 0.5. Parity at `rtol=1e-10`.
  - `test_lw_array_call_parity[planet]`: `CorkLongwaveRadiation(optics="correlated_k", table=CORK_TABLES[planet][0])`, with the state built as in `tests/test_cork_lw_jax_integration.py::_make_state` but from `planet_column`. NumPy against JAX on the tendency and every diagnostic, at the radiation tolerances.
  - `test_lw_gradient_on_titan`: `directional_fd_check` of `sum(tendency²)` with respect to T, `h=1e-4`.
  - `test_lw_jit_matches_eager[planet]`.
- [ ] **Step 2: Run** them. Expected: the optics tests FAIL (no `ndim` keyword); the array_call tests FAIL with `NotImplementedError` (the refusal of non-7-D tables).
- [ ] **Step 3: Implement** the `ndim` keyword, the `CorkLWTable.ndim` field and the `cork_lw_jax` branches. Then relax the component's refusal. Accept a table when all of the following hold:
  - `self._premixed_bg or self._fully_premixed`;
  - one gas;
  - additive overlap;
  - `k.ndim in (5, 6, 7)`;
  - `(k.ndim >= 6) == ("h2o_vmr_grid" in table)`;
  - `(k.ndim == 7) == self._has_co2_axis`.

  Keep the existing refusal messages' key phrases, because `tests/test_jax_dispatch.py` matches them: "pre-mixed" for the premixed check. For the axis check, use the message "CorkLongwaveRadiation JAX kernel requires a 5-, 6- or 7-dimensional correlated-k table whose axes match its grids; got {ndim}-D …", which keeps "7-dimensional" in the text.
- [ ] **Step 4: Run** `pytest tests/test_cork_jax_planets.py tests/test_cork_lw_jax_integration.py tests/test_cork_optics_jax_parity.py tests/test_cork_lw_kernels_jax_parity.py tests/test_jax_dispatch.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(jax): CORK optics for 5- and 6-D tables; longwave on Titan and TRAPPIST-1e`.

### Task 3: CORK shortwave on JAX

**Files:**
- Create: `climt/_components/cork/sw/kernels_jax.py`
- Modify: `climt/_components/cork/sw/component.py` (dispatch at the top of `array_call`, plus `_array_call_jax`)
- Test: `tests/test_cork_sw_jax.py`

**Interfaces:**
- Consumes: `compute_tau_jax(..., ndim)` and `_bracket` (Task 2); `planet`, `planet_column`, `CORK_TABLES` and `directional_fd_check` (Tasks 1–2).
- Produces, in `cork/sw/kernels_jax.py`, mirroring `cork/sw/kernels.py` element by element:
  - `delta_scale_jax(tau, ssa, g)` and `sw_dif_and_source_jax(tau, w0, g, mu0)`. These are elementwise over arrays. Every `if`/`max`/`min` guard of the numba code (`1e-30`, `_MIN_K`, `_MIN_MU0`, the energy clamps) becomes `jnp.where`, `jnp.maximum` or `jnp.minimum`. Divisions are guarded so that the branch not taken stays finite.
  - `adding_jax(sfc_albedo, Rdif, Tdif, src_up, src_dn, src_sfc)`, with the layer axis first. A `lax.scan` from the surface up gives the combined albedo, source and denominator; a reverse scan gives the fluxes.
  - `sw_two_stream_jax(tau, ssa, asymmetry, zenith, albedo, solar_flux, weights) -> (up_band, down_band, up_broad, down_broad)`. The shapes are those of `_sw_two_stream_core`, except `solar_flux`, which is `(nband, ngpt, ncol)`. The direct beam at the interfaces is a reverse cumulative product of the layers' unscattered transmittances. Columns with `cos(zenith) <= 1e-4` give zero: compute with `mu0_safe = where(day, mu0, 1.0)`, then multiply the fluxes by the day mask.
  - `CorkSWTable(NamedTuple)` with fields `k, T_grid, p_grid_log, log_x_grid, ndim, gpoint_weights, solar_source, rayleigh`. `rayleigh` is zeros(nband) when the table has none. Build it with `build_cork_sw_table(table) -> CorkSWTable` on the host.
  - `cork_sw_jax(T, p, p_int, h2o, zenith, albedo, earth_sun_factor, tau_cloud, ssa_cloud, g_cloud, jtable, g, cpd, h2o_molar_mass_ratio) -> (tendency, up_broad, down_broad, up_band, down_band, tau)`. It mirrors the NumPy `correlated_k` branch of `CorkShortwaveRadiation.array_call`: gas optical depth on the air column mass, Rayleigh `rayleigh[b] · dp / g` with single-scattering albedo `tau_ray / tau_total`, cloud mixing, the two-stream solve, then heating.
- **Ruling (made here):** the NumPy path reads `earth_sun_factor` from column 0 only (`float(...[0])`), and that cannot be traced. The JAX path uses each column's factor. The two agree whenever the factor is the same in every column, which is how every climt caller sets it.

- [ ] **Step 1: Write the failing tests** in `tests/test_cork_sw_jax.py`:
  - `test_two_stream_parity_random`: seeded random arrays with nband = 3, ngpt = 4, nlev = 20, ncol = 4:
    - tau in [0, 5], ssa in [0, 0.99], g in [0, 0.9];
    - zenith `[0.2, 1.0, 1.5, 2.0]`, the last one night;
    - albedo in [0, 0.5].

    Compare with `sw_two_stream` (solar flux broadcast per column): `rtol=1e-10, atol=1e-12`.
  - `test_conservative_scattering_is_finite`: ssa = 1 and g = 0 everywhere, where k hits the `_MIN_K` floor. Parity, and all values finite.
  - `test_array_call_parity[planet]`: `CorkShortwaveRadiation(optics="correlated_k", table=CORK_TABLES[planet][1])` with zenith `[0.3, 1.2, 2.0]`, albedo 0.06, `earth_sun_factor` 0.5 in every column and zero clouds. Tendency and every diagnostic match at the radiation tolerances.
  - `test_night_column_is_zero_with_finite_gradient` (Review Focus 1): every flux in the third column is exactly 0. `jax.grad` of `sum(tendency²)` with respect to T is finite everywhere and 0 in that column.
  - `test_gradient_matches_finite_difference`: on Earth, with respect to T and with all columns in daylight, `h=1e-4`.
  - `test_jit_matches_eager[planet]`.
  - `test_refusals`, parametrised:
    - `optics="parmentier"` → message contains "optics";
    - `diagnostics_level=1` → "diagnostics_level";
    - a table whose `_premixed_bg` and `_fully_premixed` are both forced False → "pre-mixed".

    Every message also contains "CorkShortwaveRadiation".
- [ ] **Step 2: Run** them. Expected: FAIL (no module; NumPy-only `array_call`).
- [ ] **Step 3: Implement** the kernels and the component dispatch. The JAX table is built lazily into `self._jax_table` (initialised to `None` in `__init__`), as in the longwave component. Refuse:
  - `optics != "correlated_k"`;
  - a table that is neither pre-mixed kind;
  - more than one gas, or non-additive overlap;
  - a 7-D table;
  - `diagnostics_level != 0`.

  Return the same keys as the NumPy path at diagnostics level 0.
- [ ] **Step 4: Run** `pytest tests/test_cork_sw_jax.py tests/test_jax_isolation.py -v` plus the existing CORK shortwave tests (`pytest tests -k "cork and sw" -q`). Expected: PASS.
- [ ] **Step 5: Commit** `feat(jax): CORK shortwave (delta-Eddington two-stream with adding)`.

### Task 4: HuangCondensation on JAX

The demo condenses with `HuangCondensation` (Joy, 20 Dec), not `GridScaleCondensation`. `GridScaleCondensation` computes saturation over liquid water only (Bolton). Huang (2018) blends the water and ice fits between SimCloud's `T_min` and `T_max`, and adds the heat of fusion for the ice share. For a condensible other than water, it uses that condensible's Rankine–Kirchhoff curve. `GridScaleCondensation` gets no JAX port.

**Files:**
- Create: `climt/_components/simcloud/condensation_jax.py`
- Modify: `climt/_components/simcloud/condensation.py` (dispatch in `HuangCondensation.array_call`)
- Test: `tests/test_huang_condensation_jax.py`

**Interfaces:**
- Consumes: `planet`, `planet_column` and `directional_fd_check`.
- Produces: `huang_q_sat_and_slope_jax(T, p, params: CondensationParams) -> (q_sat, dq_sat_dT)`. It mirrors `_huang_q_sat_and_slope` elementwise over arrays, with a Python branch on `params.is_water` and `jnp.where` for every runtime branch:
  - the −100 °C floor, where the slope is zero;
  - the 0 ≤ f ≤ 1 liquid-share clamp and its zero slope;
  - `denom < 1`, which gives `ε e_s` and `ε des/dT` (water), or `ε e_s` and `ε e_s d ln e_s/dT` (other condensibles).

  Divisions and powers are evaluated on safe stand-ins in the branch not taken, so gradients stay finite. The Rankine–Kirchhoff curve is written in `jnp`, because the numba `_rk_es_and_dlnes_dT` cannot take tracers. Do not import `simcloud/kernels_jax.py` for `_huang_es`: it has no slope and no non-water branch.
- Produces: `huang_condensation_jax(T, q, p, p_int, params) -> (new_T, new_q, precip)`. It mirrors `_condensation_kernel`, vectorised over `(nlev, ncol)`:
  - condensation happens where `q > q_sat`;
  - the liquid share comes from the ramp, and `L = Lv + (1 − f_liq) Lf`;
  - precipitation is the column sum of `condensed · dp / g`.

  `array_call` computes the precipitation rate as `precip / (rho_l · dt)`, with dt a Python float from the timestep.

- [ ] **Step 1: Write the failing tests:**
  - `test_parity[planet]`: the planet column with q multiplied by 3. Assert that at least one level condenses (`precip > 0` in every column), then check parity of both outputs and both diagnostics at `rtol=1e-10, atol=1e-12`.
  - `test_q_sat_branches_match_numpy` (Review Focus 4): compare `huang_q_sat_and_slope_jax` with the numba function point by point.
    - Water: T in {150, 173.15, 240, 260, 280} K at p in {1, 1e3, 1e5} Pa. This covers the floor, both ramp ends and `denom < 1`.
    - Titan: T in {70, 93.5, 120} K at p in {10, 1e4, 1.467e5} Pa.

    Parity at `rtol=1e-12`. `jax.grad` of q_sat with respect to T is finite at every point.
  - `test_gradient_matches_finite_difference[planet]`: `sum(new_T²)` with respect to T on the q × 3 column, `h=1e-4`.
  - `test_jit_matches_eager[planet]`.
- [ ] **Step 2: Run.** Expected: FAIL (ImportError).
- [ ] **Step 3: Implement** the two functions and the dispatch (`require_x64` first, reshape with `jnp`).
- [ ] **Step 4: Run** the new tests and `pytest tests/test_simcloud_components.py tests/test_condensible_components.py tests/test_sundqvist_condensation.py tests/test_jax_isolation.py -q`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(jax): HuangCondensation for any condensible`.

### Task 5: Stable boundary layer on JAX

**Files:**
- Create: `climt/_components/stable_boundary_layer/kernels_jax.py`
- Modify: `climt/_components/stable_boundary_layer/component.py` (dispatch in `array_call`, plus `_array_call_jax`)
- Modify: `docs/user-guide/stable_boundary_layer.qmd` (a short "JAX" section before "References": the dispatch rule, every option covered, 64-bit only)
- Test: `tests/test_stable_boundary_layer_jax.py`

**Interfaces:**
- Consumes: `solve_tridiagonal_jax` (Task 1); `planet`, `planet_column` and `directional_fd_check`.
- Produces, in `kernels_jax.py`:
  - `stability_function_jax(Ri, c, b, long_tail)`, `surface_c_jax(a2, z, z0, b, c_star)`, `interface_c_jax(length, z_lower, z_upper, b, c_star)` and `mixing_length_jax(z, k, lam)`. These are `jnp` copies of `stability.py`. The numba versions cannot take tracers. In `stability_function_jax`, take `sqrt` of `where(Ri < 0, -Ri, 1.0)` so that the stable branch never differentiates `sqrt` at 0.
  - `diffuse_profile_jax(profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source)`. It is the same system as `simple_boundary_layer.component._diffuse_profile`, batched: profiles are `(nlev, ncol)`, `rho` and `diff` are `(nlev − 1, ncol)`, and exchange and source are `(ncol,)`. It solves with `solve_tridiagonal_jax` on the transposed arrays (levels last).
  - `stable_boundary_layer_jax(T, Ts, p, p_int, ps, q, qs, v, u, sensible, latent, params: StableBoundaryLayerParams, dt: float, flux_mode: int, diffuse_dse: bool, long_tail: bool) -> dict[str, jax.Array]`. Its keys are the component's outputs and diagnostics: `air_temperature`, `specific_humidity`, `northward_wind`, `eastward_wind`, `surface_downward_northward_stress`, `surface_downward_eastward_stress`, `surface_upward_sensible_heat_flux`, `surface_upward_latent_heat_flux`. It mirrors `_stable_boundary_layer_kernel` line for line, vectorised over columns. The mid-level heights are a cumulative sum of the hypsometric layer thicknesses. `flux_mode`, `diffuse_dse` and `long_tail` are Python values, so they become Python branches, not traced ones.
- The component returns `(diagnostics, new_state)` with exactly the NumPy path's keys for its mode: bulk mode adds the two applied-flux diagnostics, and the other modes give the stress only.

- [ ] **Step 1: Write the failing tests:**
  - `test_parity_all_options`, parametrised over planet × `surface_fluxes` in `('bulk', 'external', None)` × `diffuse` in `('dry_static_energy', 'temperature')` × `stable_function` in `('long_tail', 'louis1979')`. External mode supplies a sensible flux of 20 W m⁻² and a latent flux of 50 W m⁻². Use the planet column and a timestep of 30 minutes. Every output and diagnostic matches at `rtol=1e-10, atol=1e-12`.
  - `test_neutral_calm_column_has_finite_gradient` (Review Focus 2): a column with uniform θ_v (T = T_s (p/ps)^(R_d/c_p), q = 0), u = v = 0 and Ts equal to the lowest level's T. `jax.grad` of `sum(new_T²)` with respect to T and to `surface_temperature` is finite.
  - `test_sensible_flux_gradient_matches_finite_difference`: on TRAPPIST-1e in bulk mode, the column-sum of the applied sensible flux with respect to `surface_temperature`, `h=1e-3`.
  - `test_jit_matches_eager[planet]`, with the component's `array_call` inside `jax.jit` and the timestep closed over.
  - `test_numpy_path_unchanged`: run `pytest tests/test_stable_boundary_layer.py` as part of Step 4; no new test is needed.
- [ ] **Step 2: Run.** Expected: FAIL (ImportError, or NumPy-only `array_call`).
- [ ] **Step 3: Implement** the kernels, the dispatch and the docs section. `_params()` stays the single source of the parameters; it holds plain floats, so it can be passed straight in.
- [ ] **Step 4: Run** `pytest tests/test_stable_boundary_layer_jax.py tests/test_stable_boundary_layer.py tests/test_simple_boundary_layer.py tests/test_jax_isolation.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(jax): StableBoundaryLayer on JAX, every option`.

### Task 6: Existing JAX paths under the demo's settings

SimCloud on Titan is checked by the three-planet plan (`feature/aquaplanet-suite`); do not repeat it here.

**Files:**
- Modify: `tests/jax_cases.py` (`emanuel_case` gains `p_surf_in_Pa=101325.0` and a `"titan"` profile)
- Test: `tests/test_emanuel_jax_parity.py`, `tests/test_codron_ocean_jax.py`
- Modify (only if a test fails): `climt/_components/emanuel/pure_python_v3.py`, `climt/_components/codron_ocean/kernels_jax.py`

**Interfaces:**
- The `"titan"` profile, for use under `planet("titan")`: `p_surf_in_Pa=1.467e5`, T[i] = max(93.5 − 1.2 i, 70) K, q = 0.03 in levels 0–7 and 1e-4 above.

- [ ] **Step 1: Write the tests:**
  - `test_jax_vs_numpy_parity_on_titan` in `tests/test_emanuel_jax_parity.py`: under Titan, run `emanuel_case(profile="titan", p_surf_in_Pa=1.467e5)` through the NumPy and JAX `array_call`. Tendencies and diagnostics match at `atol=rtol=1e-10`, as in the module's other parity tests.
  - `test_freezing_floor_parity` in `tests/test_codron_ocean_jax.py`: `grid = _grid()`, `ts, td, forcing = _random_fields(grid, seed=3)`, with ts and td lowered to 265 K in a 4 × 4 sea block so that the floor acts. Then `_, _, diags = _assert_steps_match(grid, PURE_SLAB._replace(minimum_temperature=271.35), ts, td, forcing)`. This is the module's own NumPy-against-JAX step check, at its own tolerances. Assert `diags["floor"].max() > 0`.
- [ ] **Step 2: Run them.** These may pass at once, because they check existing code. If one fails, find the cause first. If the JAX path lacks something (for example, it does not follow the condensible), either make it follow the NumPy kernel, or make it raise `NotImplementedError` naming what it lacks. Ledger the choice as a `Ruling:`.
- [ ] **Step 3: Commit** `test(jax): Emanuel on Titan and the Codron freezing floor match NumPy`.

### Task 7: Codron's surface humidity from Huang's formula, on every planet

`CodronOcean` writes `surface_specific_humidity` from water's Buck formula (`calculate_q_sat`) on both paths, even on Titan. Over a methane sea at 93.5 K that is about 0, so the boundary layer's bulk latent flux nearly vanishes. Joy (20 Dec): use Huang's saturation on every planet. That is `HuangCondensation`'s `_huang_q_sat_and_slope`: Huang's mixed-phase fits for water, and the active condensible's own Rankine–Kirchhoff curve otherwise. On Earth and TRAPPIST-1e the sea is floored at 271.35 K, above Huang's `T_max` = 268.15 K, so the sea always uses Huang's liquid-water fit. The Earth change is therefore Buck to Huang over liquid water, a small one.

**Before this task:** run `git merge --no-ff refactor/huang-everywhere`. That branch is made by `docs/superpowers/plans/2026-12-20-huang-condensation-everywhere.md`, which runs first. Both branches start from `refactor/condensible-sympl`. Resolve any `HISTORY.rst` conflict by keeping both entries. If that branch does not exist yet, stop and ledger it; do not write the helpers a second time.

**Files:**
- Uses, from the merge: `huang_condensation_params()` and `huang_q_sat(T, p, params)` in `climt/_components/simcloud/condensation.py`.
- Modify: `climt/_components/codron_ocean/component.py:205-215`. Replace the NumPy `calculate_q_sat` call with `huang_q_sat(ts, ps, huang_condensation_params())`; the params are built in `__init__` and kept.
- Modify: the JAX block at `:262-268`. Use `huang_q_sat_and_slope_jax` (Task 4) on the same finite stand-ins off the sea. Remove `q_sat_jax` from `codron_ocean/kernels_jax.py`, and its import, once nothing uses it.
- Modify: `tests/test_codron_ocean_component.py:189`. The expected humidity becomes `huang_q_sat(...)` in place of `calculate_q_sat(...)`.
- Modify: the Codron page `docs/user-guide/codron_ocean.qmd`, wherever it names the surface-humidity formula.
- Test: `tests/test_codron_ocean_condensible.py`

**Interfaces:**
- Consumes: `huang_q_sat_and_slope_jax(T, p, params)` from Task 4; `huang_condensation_params()` and `huang_q_sat(T, p, params)` from the merged branch.

- [ ] **Step 1: Write the failing tests:**
  - `test_titan_surface_humidity_is_methane_saturation`: under Titan, use the state from `_raw_state(CodronOcean(...), mixed=False)` in `tests/test_codron_ocean_jax.py` (import it), with ts = 93.5 K and ps = 1.467e5 Pa. The NumPy `surface_specific_humidity` equals `huang_q_sat` at `rtol=1e-12` and exceeds 0.01.
  - `test_earth_surface_humidity_is_huang`: the same comparison on Earth at ts = 290 K. Also assert that it differs from `calculate_q_sat` by less than 1 %, which bounds the size of the change.
  - `test_jax_matches_numpy[planet]` for Earth and Titan: `rtol=1e-12`.
- [ ] **Step 2: Run.** Expected: the Titan and Earth humidity tests FAIL (Codron still uses Buck).
- [ ] **Step 3: Implement** both Codron paths. Then update the existing test and the docs.
- [ ] **Step 4: Run** `pytest tests/test_codron_ocean_condensible.py tests/test_codron_ocean_component.py tests/test_codron_ocean_jax.py tests/test_simcloud_components.py tests/test_condensible_components.py -q`. Expected: PASS.
- [ ] **Step 5: Commit** `fix(codron): surface humidity from Huang's saturation, on every planet`.

### Task 8: The night-side boundary-layer test condenses with Huang

The test column in `scripts/experiments/stable_boundary_layer/night_side_column.py` uses `GridScaleCondensation`, and the results table on the stable boundary-layer page came from it. Joy (20 Dec): Huang everywhere.

**Files:**
- Modify: `scripts/experiments/stable_boundary_layer/night_side_column.py` (the component).
- Modify: `docs/user-guide/stable_boundary_layer.qmd` (the component list near `:181`, plus the results table and the figure if the numbers move).
- Modify: `scripts/experiments/stable_boundary_layer/README.md` (night-side results section).

- [ ] **Step 1: Swap** the component.
- [ ] **Step 2: Rerun** every run in the page's table, in the background, with output to `debug_data/stable_boundary_layer/` (archive the old files in `v3_bolton/` first): the four schemes at 2 and 5 m/s, and the two minimum-shear runs. The page and the README give the exact settings. Then run `analyse_night_side.py` on the new output, with the second argument, to redraw the docs figure.
- [ ] **Step 3: Update** the table, the figure and any sentence whose number moved. If a claim in "The runs show four things" no longer holds, rewrite it and ledger a `Ruling:`. Render the page (`quarto render docs/user-guide/stable_boundary_layer.qmd` from `docs/`). Expected: exit 0.
- [ ] **Step 4: Commit** `docs(stable-bl): night-side test reruns with HuangCondensation`.

### Finish

- [ ] Full suite: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests -q --ignore=tests/test_hd209458b_reproduction.py -x -p no:cacheprovider > .superpowers/sdd/2026-12-20-jax-ports-three-planet/suite.txt 2>&1; tail -5 …/suite.txt`. Known environmental failures that are not yours:
  - the cork_table_builder and linepyline-validation tests (`numba_stats` is missing);
  - the pure-wheel build tests (PyPA `build` is missing).

  Any other failure is yours.
- [ ] flake8 on every changed file (settings above).
- [ ] Report in the ledger: commits per task, every `Ruling:` line, anything skipped and why.
