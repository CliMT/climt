# YSU Boundary Layer Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Give climt a nonlocal boundary layer, `YSUBoundaryLayer` (NumPy and JAX), and the original Fortran as `YSUBoundaryLayerFortran`, so that nonlocal mixing on a tidally locked planet can be measured against `StableBoundaryLayer`.

**Architecture:** climt-fv gains one function, `column_diffusion`, which solves the implicit mixing of a column and returns the fluxes that produced it. climt computes the YSU depth, diffusivity and nonlocal fluxes in one whole-array source over `xp` (NumPy or JAX) and passes them to that function. The unchanged ccpp-physics Fortran is wrapped with cffi as a component of its own, and is the reference for the port.

**Tech Stack:** Python ≥ 3.11, NumPy, JAX (optional), numba (existing kernels only), sympl, climt-fv ≥ 0.3.0, gfortran and cffi (`climt-fortran` 2.1.0), pytest.

**Spec:** `docs/superpowers/specs/2026-12-26-ysu-boundary-layer-design.md`

## Global Constraints

- climt's `AGENTS.md` and climt-fv's `AGENTS.md` apply. Read both first.
- climt level 0 is at the ground. Kernel arrays are `(nlev, ncol)`, interface arrays `(nlev + 1, ncol)`.
- Fluxes are positive upward, except names that say `downward`.
- climt-fv never imports climt or sympl. `import climt` imports neither `climt_fv` nor `jax`.
- One source over `xp` for the port. No numba kernel and no `_jax` twin of it.
- No physical constant is a constructor keyword or a literal in a kernel. YSU's tuning numbers are the defaults of `YSUParams`.
- Defaults do not change: `StableBoundaryLayer` stays the default everywhere, and `cloud_buoyancy=False`.
- Outside the convective layer, and wherever the surface is stable, K is `StableBoundaryLayer`'s long-tail Louis K.
- Never run `tests/test_hd209458b_reproduction.py`.
- `climt-dev` is shared with other sessions. Never `pip install -e` a worktree into it. Point at worktrees with `PYTHONPATH`.
- Pushes, pull requests, tags and releases need Joy's go-ahead at the time.
- Commit messages end with `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`.
- **Nothing here merges before climt v1 is released** (Joy, 26 December). All work stays on local branches: no push, pull request, tag or release. Where a task says to ask Joy for one, it goes on the merge checklist at the end of this plan instead.
- Slow commands are split into independent parts that run at the same time, at most three. A measuring script finishes in about a minute unless a reliable answer needs longer.

**Working copies.** climt-fv: a new worktree on `feature/column-diffusion` from `origin/main`. climt: a new worktree on `feature/ysu-fortran` from `origin/develop` (Tasks 2–4, first pull request), then `feature/ysu-boundary-layer` on top of it (Tasks 5–9, second pull request). Neither starts from `exp/ysu-moisture`.

**Running climt tests.** `FV` is the climt-fv worktree, needed until 0.3.0 is released and installed:

```bash
PYTHONPATH=$PWD:$PWD/fortran:$FV conda run -n climt-dev python -m pytest -q <files>
```

**Reference code (read, do not copy into the package):** in the worktree `.worktrees/ysu-moisture`, `scripts/experiments/ysu_prototype/`: `corr.py` (the whole closure, whole-array, NumPy and JAX), `corr_check.py` (its parity run), `fv_diffusion.py` and `validate_diffusion.py` (the solve and its exact solutions), `friction.py` (friction heat).

## Review Focus

1. **Long steps under a strong inversion:** entrainment can take more vapour than a layer holds (−12 g/kg at 900 s in 0.03% of random 50-level columns). Humidity must stay non-negative. Pinned in Task 5.
2. **JAX gradients in calm or unheated columns:** cube roots at zero gave NaN gradients. They must be finite and match finite differences. Pinned in Task 7.
3. **An installed `climt-fortran` 2.0.0 without `_ysu`:** Emanuel, RRTMG and SOCRATES must go on working, and only `YSUBoundaryLayerFortran` may fail, with the fix in the message. Pinned in Task 4.
4. **A flux and a surface temperature that disagree** (`'external'` mode over a surface that has just cooled, or dew on a warm day): outputs finite, budgets closed, no nonlocal flux unless both say convective. Pinned in Task 6.
5. **Model tops at zero pressure and the shallowest layers:** the top interface has no finite height, and h can fall inside the lowest layer. Outputs must stay finite. Pinned in Tasks 2 and 6.

## Files

climt-fv:

| File | Responsibility |
|---|---|
| `climt_fv/tridiagonal.py` | the solver, already on `main`; moves to the core layer |
| `climt_fv/diffusion.py` | `column_diffusion` |
| `tests/test_diffusion.py`, `tests/test_diffusion_jax.py` | exact solutions, budgets, NumPy against JAX |

climt:

| File | Responsibility |
|---|---|
| `climt/_components/stable_boundary_layer/diffusivity.py` | Louis K, heights and bulk Richardson number over `xp`; used by its JAX kernel and by YSU |
| `fortran/_lib/ysu/` | `ysuvdif.F90`, `machine.F`, `ysu_binder.f90`, `Makefile`, `LICENSE`, `README` |
| `fortran/climt_fortran/_ysu.py` | the Python wrapper |
| `climt/_components/ysu_boundary_layer/params.py` | `YSUParams` |
| `climt/_components/ysu_boundary_layer/interface.py` | property dictionaries and constructor checks shared by both components |
| `climt/_components/ysu_boundary_layer/closure.py` | depth, K, nonlocal fluxes |
| `climt/_components/ysu_boundary_layer/cloud.py` | the cloud corrections |
| `climt/_components/ysu_boundary_layer/mixing.py` | the five solves, friction heat, fluxes |
| `climt/_components/ysu_boundary_layer/component.py` | `YSUBoundaryLayer` |
| `climt/_components/ysu_boundary_layer/fortran.py` | `YSUBoundaryLayerFortran` |

---

### Task 1: `column_diffusion` in climt-fv

**Files:**
- Create: `climt_fv/diffusion.py`, `tests/test_diffusion.py`, `tests/test_diffusion_jax.py`
- Modify: `climt_fv/__init__.py`, `tests/test_layers.py`, `tests/test_import_hygiene.py`, `AGENTS.md`, `HISTORY.rst`

**Interfaces:**
- Consumes: `tridiagonal.solve(below, diagonal, above, right) -> x`, along axis 0.
- Produces: `climt_fv.column_diffusion(c, mass, conductance, flux, dt, first=(0, 0), last=(0, 0)) -> (new_c, fluxes)`. `c`, `mass`: `(n, ...)`; `conductance`: `(n − 1, ...)`; `flux`, `fluxes`: `(n + 1, ...)`, positive towards increasing index. `first` and `last` are `(exchange, target)`, each adding `exchange * (target − new_c)` into the column.

- [ ] **Step 1: Move the solver to the core layer.** `climt_fv/tridiagonal.py` has been on `main` since pull request 109, in the `models` layer. A core module may import only core, so in `tests/test_layers.py` move `"tridiagonal"` from `models` to `core` and add `"diffusion"` to `core`. Make the same change to the layer list in `AGENTS.md`. The solver itself does not change.

- [ ] **Step 2: Run** `python -m pytest -q tests/test_tridiagonal.py tests/test_tridiagonal_jax.py tests/test_layers.py tests/test_import_hygiene.py`. Expected: PASS. Commit: `refactor(tridiagonal): the column solver belongs to the core layer`.

- [ ] **Step 3: Write the failing tests** in `tests/test_diffusion.py`. Take the exact solutions from `validate_diffusion.py`, and reduce each to its assertion:

```python
def test_decaying_cosine_is_second_order_in_space():       # 10, 20, 40, 80 even layers
    assert 1.95 < order(errors) < 2.05
def test_decaying_cosine_on_stretched_layers():            # rising towards 2
    assert orders[-1] > 1.85 and orders[0] < orders[-1]
def test_decaying_cosine_is_first_order_in_time():
    assert 0.95 < order(errors) < 1.05
def test_boundary_layer_diffusivity():                     # K ~ z (H - z), Legendre mode
    assert order(errors) > 1.9
def test_half_space_under_a_steady_flux():                 # Carslaw & Jaeger
    assert relative_error < 3e-4
def test_half_space_with_a_bulk_flux():                    # surface value and the returned flux
    assert relative_error < 3e-4 and flux_error < 3e-4
def test_snow_on_ice_after_sudden_contact():
    assert order(errors) > 1.9
def test_both_faces_held_gives_the_series_resistance_flux():
    np.testing.assert_allclose(fluxes, expected, rtol=1e-8)
@pytest.mark.parametrize("number", (1e2, 1e5, 1e8))        # K dt / dz**2
def test_a_step_profile_never_overshoots(number):
    assert new.min() >= c.min() - 1e-12 and new.max() <= c.max() + 1e-12
def test_each_layer_changes_by_the_difference_of_the_returned_fluxes():
    np.testing.assert_allclose(mass * (new - c) / dt, fluxes[:-1] - fluxes[1:], atol=1e-11 * abs(fluxes).max())
def test_the_column_does_not_care_which_end_is_up():       # flip c, mass, conductance; flip and negate flux; swap ends
    np.testing.assert_allclose(flipped[::-1], new, rtol=1e-13)
def test_the_inputs_are_not_changed(): ...                 # copies compare equal afterwards
```

In `tests/test_diffusion_jax.py` (marked `jax`): equal to NumPy under `jit` to `rtol=1e-12` for both outputs with random inputs and both ends implicit; and the gradient of `new.sum()` in `conductance` and in `first[0]` matches central differences to `rtol=1e-6`.

- [ ] **Step 4: Run them.** Expected: FAIL, `ModuleNotFoundError: climt_fv.diffusion`.

- [ ] **Step 5: Implement `column_diffusion`** in `climt_fv/diffusion.py` with `namespace(...)` from `_xp`. Interior fluxes are rebuilt as `flux − conductance * (new[1:] − new[:-1])`, the end fluxes as `flux[0] + exchange * (target − new[0])` and `flux[-1] − exchange * (target − new[-1])`. Export it from `climt_fv/__init__.py`, and add `climt_fv.diffusion` to the import list in `tests/test_import_hygiene.py`.

- [ ] **Step 6: Run** the new tests, then `python -m pytest -q -m "not slow"` and `flake8 climt_fv tests`. Expected: PASS.

- [ ] **Step 7:** Add a `HISTORY.rst` entry for `column_diffusion` under *Unreleased*, a row for it in the "One of each" table of `AGENTS.md`, and commit: `feat(diffusion): implicit column diffusion that returns its fluxes`.

(The version number and the release wait for the merge checklist.)

---

### Task 2: One whole-array Louis diffusivity

**Files:**
- Create: `climt/_components/stable_boundary_layer/diffusivity.py`, `tests/test_louis_diffusivity.py`
- Modify: `climt/_components/stable_boundary_layer/kernels_jax.py`

**Interfaces:**
- Produces, all taking `xp` last:

```python
class LouisColumn(NamedTuple):
    z: object            # (nlev, ncol), m, hypsometric, as in the numba kernel
    z_interface: object  # (nlev + 1, ncol), m
    rho: object          # (nlev - 1, ncol), at interior interfaces
    K_m: object          # (nlev - 1, ncol)
    K_h: object
def stability_function(Ri, c, b, long_tail, xp)
def louis_column(T, q, u, v, p, p_int, ps, params, long_tail, xp) -> LouisColumn
def bulk_richardson_number(T0, q0, u0, v0, p0, ps, Ts, qs, Rd, Cp, g, eps_v, P0, gust, xp) -> (z1, wind, Ri_B)
```

`z_interface[0] = 0`; interior ones interpolate `z` linearly in ln p between the two layers; the top one is `2 z[-1] − z_interface[-2]`, so it is finite when the top pressure is 0.

- [ ] **Step 1: Save the old results.** On the base commit, run `StableBoundaryLayer` with NumPy and JAX on `planet_column` for `earth`, `trappist1e` and `titan` (`tests/jax_cases.py`), all flux modes, both stable functions, and save the outputs in the scratchpad.

- [ ] **Step 2: Write the failing tests**

```python
@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("long_tail", (True, False))
def test_mixing_with_this_K_is_the_numba_component(planet_name, long_tail):
    # _diffuse_profile with louis_column's rho and K_h, against StableBoundaryLayer(surface_fluxes=None)
    np.testing.assert_allclose(new_q, component_q, rtol=1e-11)
def test_interfaces_lie_between_layers_with_a_zero_pressure_top():
    assert np.isfinite(col.z_interface).all()
    assert (np.diff(col.z_interface, axis=0) > 0).all()
    assert ((col.z > col.z_interface[:-1]) & (col.z < col.z_interface[1:])).all()
def test_bulk_richardson_number_reproduces_the_louis_drag():
    # C_h from Ri_B, z1 and stability_function equals LouisDrag's to 1e-12
```

- [ ] **Step 3: Run them.** Expected: FAIL, no module `diffusivity`.
- [ ] **Step 4: Implement** by moving the bodies out of `kernels_jax.py` with `jnp` replaced by `xp`. `stable_boundary_layer_jax` and `louis_drag_jax` call them. `kernels_jax.py` keeps no second copy.
- [ ] **Step 5: Run** the new tests, `tests/test_stable_boundary_layer.py` and `tests/test_stable_boundary_layer_jax.py`, and compare with Step 1. Expected: PASS; NumPy outputs identical, JAX within `rtol=1e-13`.
- [ ] **Step 6: Commit:** `refactor(stable-boundary-layer): one whole-array Louis diffusivity`.

---

### Task 3: The Fortran binding, `climt_fortran._ysu`

**Files:**
- Create: `fortran/_lib/ysu/{ysuvdif.F90,machine.F,ysu_binder.f90,Makefile,LICENSE,README}`, `fortran/climt_fortran/_ysu.py`, `fortran/tests/test_ysu.py`, `fortran/tests/fixtures/ysu.npz`, `scripts/experiments/ysu_fixtures.py`
- Modify: `fortran/_lib/Makefile` (add `ysu_lib` to `all`), `fortran/_cffi_build.py`, `fortran/setup.py`, `fortran/climt_fortran/__init__.py`, `fortran/tests/test_climt_fortran.py`

**Interfaces:**
- Produces:

```python
class YSUResult(NamedTuple):
    dT: np.ndarray; du: np.ndarray; dv: np.ndarray   # (nlev, ncol), s^-1
    dtracers: np.ndarray                             # (ntracer, nlev, ncol)
    height: np.ndarray                               # (ncol,), m
    top_level: np.ndarray                            # (ncol,), int32, 1-based as in the Fortran

def run_ysu(u, v, t, tracers, p, p_int, exner, phi, phi_int, shortwave_heating, longwave_heating,
            surface_pressure, stress, roughness, psim, psih, heat_flux, moisture_flux, wind, richardson,
            *, g, rd, cp, rv, latent_heat, karman, dt, cloud_top_mixing) -> YSUResult
```

  `tracers` is `(ntracer, nlev, ncol)` with vapour, cloud liquid and cloud ice first. `stress` is u*² (m² s⁻²), `heat_flux` K m/s, `moisture_flux` kg/kg m/s, heating K/s. `dt` is passed as given; the Fortran solves over `2 * dt`.
- `climt_fortran.__version__ == "2.1.0"`, `INTERFACE_VERSION` stays 2, `MODULES` ends with `"_ysu"`, and so does `EXPECTED` in `fortran/tests/test_climt_fortran.py`.

- [ ] **Step 1: Bring the source.** `ysuvdif.F90` and `machine.F` from branch `ysu-pbl-python-port` (`climt/_components/ysu/_capi/`; identical to ccpp-physics), and `LICENSE` from `~/github/other_libs/ccpp-physics/LICENSE` (Apache-2.0). Commit this unchanged first, so that the next commit shows the change to the source.
- [ ] **Step 2: Make the cloud-top switch an argument.** Line 72, `integer,parameter :: ysu_topdown_pblmix = 1`, becomes `integer, intent(in) :: ysu_topdown_pblmix`, last in the argument list before `errmsg`. Nothing else changes. `README` states the origin, the licence and this change.
- [ ] **Step 3: Record the fixtures.** `ysu_fixtures.py` reads the June `<case>_inputs` and `<case>` directories of the five cases (`unstable`, `stable`, `cloudy`, `ocean`, `multitracer`) and writes one `ysu.npz` with keys `<case>/in/<name>`, `<case>/out/<name>` (switch on: June's own outputs) and `<case>/off/<name>` (switch off: from the June driver compiled with the constant 0). On this Mac the driver needs `export SDKROOT=$(xcrun --show-sdk-path)` and its output directories made beforehand. The off outputs must not come from the new binding.
- [ ] **Step 4: Write the failing tests** in `fortran/tests/test_ysu.py`:

```python
@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("switch", ("out", "off"))
def test_fixture(case, switch):                    # dT, du, dv, dtracers, height
    np.testing.assert_allclose(result.dT, expected["ten_t"], rtol=1e-12, atol=1e-18)
def test_columns_do_not_affect_each_other():       # 4 columns together equal 4 calls of one column, exactly
def test_inputs_are_not_changed():
def test_strided_and_transposed_inputs_match():
def test_wrong_shape_or_float32_is_refused():      # ValueError or TypeError naming the argument, as _arrays.check_array gives
def test_fewer_than_three_tracers_is_refused():    # ValueError naming vapour, cloud liquid, cloud ice
```

- [ ] **Step 5: Run them.** Expected: FAIL, no module `_ysu`.
- [ ] **Step 6: Implement.** `ysu_binder.f90` holds `subroutine ysu_columns(...) bind(c)`, `(ncol, nlev)` Fortran order, which is climt's `(nlev, ncol)` C order, so no array is transposed. It passes `ntcw=2`, `ntiw=3`, `ndiff=ntrac`, `landmask=1`, `xmu=1`, `u10=v10=0`, `lssav=ldiag3d=qdiag3d=.false.`, `ep1=rv/rd−1`, `ep2=rd/rv`, and returns `errflg`, which Python turns into `RuntimeError(errmsg)`. Build flags: `-O2 -ffree-line-length-none -fdefault-real-8 -fdefault-double-8 -fPIC`.
- [ ] **Step 7: Build in place and run**

```bash
cd fortran && SDKROOT=$(xcrun --show-sdk-path) conda run -n climt-dev python setup.py build_ext --inplace
```

  Then `fortran/tests` with the usual `PYTHONPATH`. Expected: PASS, including the older parity tests.
- [ ] **Step 8: Commit:** `feat(fortran): climt_fortran._ysu, the ccpp-physics YSU scheme`.

---

### Task 4: `YSUBoundaryLayerFortran`

**Files:**
- Create: `climt/_components/ysu_boundary_layer/{__init__,interface,fortran}.py`, `tests/test_ysu_fortran.py`
- Modify: `climt/_core/fortran.py`, `climt/_core/initialization.py`, `climt/_components/__init__.py`, `climt/__init__.py`, `tests/test_fortran_loader.py`, `tests/test_quantity_names.py`, `tests/test_components.py`, `HISTORY.rst`

**Interfaces:**
- Consumes: `run_ysu` (Task 3); `louis_column`, `bulk_richardson_number` (Task 2); `LouisDrag`, `merge_diagnostic_properties`, `run_diagnostics`, `registered_tracer_properties`, `check_no_later_tracers`.
- Produces:
  - `climt.YSUBoundaryLayerFortran(surface_fluxes='bulk', diagnostics=None, gustiness=1.0, cloud_top_mixing=False, report_air_response=False)`
  - in `interface.py`: `SENSIBLE_FLUX`, `VAPOUR_FLUX`, `EASTWARD_FLUX`, `NORTHWARD_FLUX` (the four names of the spec, section 4), and `component_properties(owner, surface_fluxes, diagnostics, extra_inputs) -> (inputs, own_diagnostics, exposed)` used by both components
  - in `fortran.py` of `_core`: `OPTIONAL_MODULES = ("_ysu",)`

- [ ] **Step 1: Registry and loader, failing tests**

```python
def test_flux_names_are_registered():              # W m^-2, kg m^-2 s^-1, N m^-2; on interface levels
def test_a_companion_without_ysu_is_available():   # fake 2.0.0 package: fortran_status()["state"] == "available",
                                                   # load_extension("_ysu") is None, the other four load
def test_ysu_without_its_extension_names_the_fix():
    with pytest.raises(FortranUnavailableError, match="climt-fortran"): climt.YSUBoundaryLayerFortran()
```

- [ ] **Step 2: Implement them.** A missing optional module is never a failure in `_load`. One that is present but fails to import is reported in `detail` and leaves the state `available`.
- [ ] **Step 3: Component, failing tests** in `tests/test_ysu_fortran.py`:

```python
@pytest.mark.parametrize("case", CASES)
def test_june_fixtures_through_the_component(case):          # drag and fluxes from the fixture via diagnostics=[] and 'external'
    np.testing.assert_allclose(new_T - T, 600.0 * expected_ten_t, rtol=1e-9, atol=1e-12)   # climt step 600 s = 2 x 300 s
def test_drag_is_the_surface_stress_of_louis_drag():         # rtol 1e-10 against rho C_m wind u_new
def test_vapour_and_momentum_budgets_close():                # 1e-10 of the surface flux
def test_heat_loss_over_dry_land_is_pinned():                # 200 W m^-2 into a 2 km layer
    assert 0.010 < loss / 200.0 < 0.025
def test_flux_differences_reproduce_the_tendencies():        # all four fluxes
def test_no_surface_flux_mode_changes_no_column_total():     # surface_fluxes=None, dt 900 s: q and momentum to 1e-9
def test_air_response_is_refused():                          # ValueError naming YSUBoundaryLayer
def test_jax_arrays_are_refused():                           # TypeError naming YSUBoundaryLayer
def test_cloud_top_mixing_is_water_only():                   # ValueError under titan
def test_cloud_top_mixing_reads_cloud_and_radiation():       # the inputs appear only with the switch on
def test_registered_tracers_are_mixed():                     # as in tests/test_boundary_layer_tracers.py
def test_ten_steps_in_the_gfs_core(): ...                    # TimeDifferencingWrapper, finite, skip if gfs core is absent
```

- [ ] **Step 4: Run them.** Expected: FAIL, no attribute `YSUBoundaryLayerFortran`.
- [ ] **Step 5: Implement.** Decisions:
  - `u*² = C_m wind²`, with `wind² = u² + v² + gustiness²`; `psim = κ/√C_m`, `psih = κ√C_m/C_h`; Ri from `bulk_richardson_number`; heights × g as geopotential.
  - The Fortran's drag is ρu*²|u₁|/wspd². Pass `wspd = √(|u₁| wind)`, which makes it exactly ρ C_m wind, the drag of `StableBoundaryLayer`.
  - `'bulk'`: fluxes from `bulk_fluxes` at the start of the step. `None`: zero fluxes and `stress = 1e-12`, since the Fortran divides by u*³.
  - Pass `dt / 2`. New state = state + dt × tendency.
  - Interface fluxes are the running sum of mass × tendency from the top down, with s-flux = c_p × mass × dT.
  - `surface_downward_*_stress` is the interface flux at the ground.
  - The docstring carries the table of the spec, section 6.
- [ ] **Step 6: Run** those tests plus `tests/test_components.py`, `tests/test_quantity_names.py`, `tests/test_fortran_loader.py`. Expected: PASS.
- [ ] **Step 7: Commit:** `feat: YSUBoundaryLayerFortran`. Then run the full suite of `AGENTS.md` in three parts at the same time, and compare with `origin/develop`.

---

### Task 5: The closure, against the Fortran

**Files:**
- Create: `climt/_components/ysu_boundary_layer/{params,closure}.py`, `tests/test_ysu_closure.py`

**Interfaces:**
- Consumes: the fixture file of Task 3, `climt_fv.column_diffusion`.
- Produces:

```python
class YSUParams(NamedTuple):              # defaults are the Fortran's, lines 57-69
    counter_gradient_heat: float = 6.8        # afac and bfac
    counter_gradient_momentum: float = 15.9
    max_thermal_excess: float = 3.0           # K
    max_humidity_excess: float = 2.0e-3
    entrainment_ratio: float = 0.15
    entrainment_shear: float = 5.0            # u*^3 weight in w_m^3
    velocity_coefficient: float = 8.0         # phifac
    surface_layer_fraction: float = 0.1
    stable_critical_richardson: float = 0.25
    min_diffusivity_heat: float = 0.01
    min_diffusivity_momentum: float = 0.1
    max_diffusivity: float = 1000.0

class SurfaceLayer(NamedTuple):           # all (ncol,)
    ustar; wind; richardson; psim; psih; heat_flux; moisture_flux; rho      # kinematic fluxes, rho of the lowest layer

class Closure(NamedTuple):
    height; convective; entrainment_rate                      # (ncol,)
    K_heat; K_scalar; K_momentum                              # (nlev - 1, ncol)
    heat; vapour; momentum_u; momentum_v                      # nonlocal flux / rho, upward, (nlev - 1, ncol)

def root(x, exponent, xp)                                     # x**e for x > 0, else 0, finite derivative everywhere
def ysu_closure(heat, theta, theta_v, q, u, v, z, z_interface, surface, K_free_heat, K_free_momentum, mass, rho_interface,
                dt, g, eps_v, karman, params, counter_gradient=True, entrainment=True, xp=np) -> Closure      # Task 8 adds cloud=None before xp
```

  `heat` is what is mixed, in K: s/c_p in the component, θ in the parity test. `mass` is kg m⁻² per layer, and `rho_interface`, `(nlev − 1, ncol)`, is the density at interior interfaces; the vapour limit needs both.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("case", ("unstable", "cloudy", "ocean", "multitracer"))
def test_port_is_the_fortran(case):       # mixes theta; K_free is YSU's own (helper in the test file, Fortran lines 752-800);
    # dt 600 s; drag rho u*^2 |u1| / wspd^2 as `first=`; expected from <case>/off
    np.testing.assert_allclose(closure.height, hpbl, rtol=1e-10)
    for new, expected in pairs: assert abs(new - expected).max() < 1e-10 * abs(expected).max()
def test_stable_case_is_free_mixing_alone():
    assert not closure.convective.any() and (closure.heat == 0).all() and (closure.K_heat == K_free).all()
def test_no_layer_gives_away_more_vapour_than_it_holds():
    # the 20000 random columns of the prototype's neg.py (seed 0) on 25 and 50 levels, dt 300, 900, 1800, 3600 s
    assert new_q.min() >= -1e-15
def test_the_limit_does_not_act_in_the_june_cases():          # entrainment_rate equal with dt 600 s and dt 1 s
def test_switches_remove_only_their_term():                   # counter_gradient=False: heat flux is the entrainment part; and the reverse
def test_heavy_vapour_makes_evaporation_stabilising():        # eps_v < 0 (water in H2), heat_flux 0, moisture_flux > 0
    assert not closure.convective.any()
```

- [ ] **Step 2: Run them.** Expected: FAIL, no module `closure`.
- [ ] **Step 3: Implement** from the published Fortran, lines 325–800, for all columns at once. Decisions:
  - The search for h takes the first layer whose Richardson number exceeds the critical one (`argmax`) and interpolates, as in `corr.py`'s `search`.
  - Keep the Fortran's literals `.33333335` and `.6666667`. With 1/3 the parity is only 10⁻⁷.
  - The vapour counter-gradient enters the thermal excess and nothing else, as in the Fortran.
  - Every fractional power and square root whose argument can be 0 goes through `root`.
  - Only the convective layer has the floors and the cap on K. Elsewhere K is `K_free` untouched.
  - **The vapour limit (not in the Fortran):** w_e is reduced so that no layer loses more vapour to the entrainment flux in `dt` than it holds. With shape S = (z/h)³ at the interfaces up to h, w_e ≤ min over layers of mass q / (dt |Δq| (ρS above − ρS below)). The same w_e then serves heat, vapour and momentum.
  - For columns that are not convective, `height` is where Ri first exceeds `stable_critical_richardson`. It is a diagnostic only.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit:** `feat(ysu): the closure, equal to the Fortran`.

---

### Task 6: `YSUBoundaryLayer`

**Files:**
- Create: `climt/_components/ysu_boundary_layer/{mixing,component}.py`, `tests/test_ysu_boundary_layer.py`, `tests/test_ysu_climt_fv_budget.py`
- Modify: `climt/__init__.py`, `climt/_components/__init__.py`, `tests/test_components.py`, `tests/test_boundary_layer_tracers.py` (add to `BOUNDARY_LAYERS`), `tests/test_conservation.py`, `tox.ini`, `HISTORY.rst`, `AGENTS.md`

**Interfaces:**
- Consumes: `ysu_closure`, `SurfaceLayer`, `louis_column`, `column_diffusion`, `component_properties`.
- Produces: `climt.YSUBoundaryLayer(surface_fluxes='bulk', diagnostics=None, counter_gradient=True, entrainment=True, friction_heating=True, cloud_buoyancy=False, gustiness=1.0, report_air_response=False)`, and

```python
class Mixed(NamedTuple):
    T; q; u; v                    # (nlev, ncol), new
    tracers: tuple
    sensible; vapour; momentum_u; momentum_v    # (nlev + 1, ncol), upward, W m^-2, kg m^-2 s^-1, N m^-2
def mix_column(T, q, u, v, tracers, p, p_int, column, closure, heat_end, vapour_end, momentum_exchange, cp, g, dt,
               friction_heating, diffusion, xp) -> Mixed
```

  `heat_end` and `vapour_end` are `(flux, exchange, target)` at the ground; `diffusion` is `climt_fv.column_diffusion`, imported when the component is built.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("dt", (90, 900))
@pytest.mark.parametrize("mode", ("bulk", "external", None))
def test_budgets_close(dt, mode):         # winds 5 and 20 m/s, 15-200 W m^-2; energy c_p T + g z + L q + (u^2+v^2)/2, z held
    assert abs(energy_change / dt - supplied).max() < 1e-7        # W m^-2
    assert abs(vapour_change / dt - evaporation).max() < 1e-13    # kg m^-2 s^-1
    assert abs(momentum_change / dt + stress).max() < 1e-12       # N m^-2
def test_without_friction_heat_the_loss_is_the_friction_work():   # negative, and larger at 20 than at 5 m/s
def test_returned_fluxes_reproduce_the_new_state():               # friction_heating=False; T, q, u, v to 1e-12 relative
def test_fluxes_at_the_ground_are_the_surface_fluxes():
def test_stable_column_is_stable_boundary_layer(planet_name):     # friction_heating=False, earth, trappist1e, titan
    np.testing.assert_allclose(ysu_T, louis_T, rtol=1e-12)
def test_flux_and_surface_that_disagree():                        # external +50 W m^-2 over a colder surface; -20 over a warmer
    assert finite and no nonlocal flux and budgets close
def test_dew_on_a_heated_surface():                               # latent -30, sensible +100
def test_layer_top_inside_the_lowest_layer_and_zero_top_pressure():
@pytest.mark.parametrize("planet_name", ("titan", "hydrogen"))    # methane in N2; water in H2 (set gas constants in the test)
def test_other_condensibles_run_and_close(planet_name):
def test_evaporation_deepens_the_layer():                         # latent 100 against 0, same sensible 15: higher boundary_layer_height
def test_missing_climt_fv_gives_the_install_command(monkeypatch):
    with pytest.raises(ImportError, match=r"git\+https://github.com/CliMT/climt-fv"): climt.YSUBoundaryLayer()
def test_import_climt_does_not_import_climt_fv():                 # subprocess
@pytest.mark.slow
def test_night_side_does_not_decouple():                          # 50 days, dt 900 s, 2 m/s, gray radiation, land skin
    assert abs(Ts_ysu - Ts_louis) < 0.1
```

  `tests/test_ysu_climt_fv_budget.py`: one hydrostatic climt-fv column takes the component's four fluxes through `climt_fv.dycore.sources.Sources` with energy flux E = S + J (h_vapour − h_dry) + u M (set-up in the prototype's `fv_budget.py`); energy closes to 0.2 W m⁻² at 900 s and 10 m/s.

- [ ] **Step 2: Run them.** Expected: FAIL, no attribute `YSUBoundaryLayer`.
- [ ] **Step 3: Implement.** Decisions:
  - `conductance = g ρ² K / (p below − p above)`, `mass = Δp / g`. Heat is mixed as s/c_p = T + g z/c_p and then multiplied by c_p for the flux.
  - `'bulk'`: `heat_end = (0, ρ C_h wind, Ts)`, likewise vapour with `surface_specific_humidity`. The closure uses the flux at the start of the step, the solve the implicit one. `'external'`: the given fluxes. `None`: no fluxes and no drag, and no nonlocal terms.
  - Tracers use `K_scalar` and no nonlocal flux, as in the Fortran.
  - Friction heat: at each interior interface −M(ū above − ū below), half to each layer; at the ground −M ū to the lowest layer; ū is the mean of old and new wind; summed over both directions; added to T after the solve.
  - `sensible` does not include friction heat. The docstring says so.
  - A run with cloud, `cloud_buoyancy=True`, raises `NotImplementedError` until Task 8.
- [ ] **Step 4: CI.** In `tox.ini`, the environments that run `tests` also install `climt-fv @ git+https://github.com/CliMT/climt-fv@v0.3.0`. Without it every YSU test would be skipped. The tag does not exist until the release on the merge checklist. Test files use `pytest.importorskip("climt_fv.diffusion")`, which asks for the function itself and not for a version number. If the installed climt-fv has no `column_diffusion`, the component's `ImportError` asks for 0.3.0.
- [ ] **Step 5: `AGENTS.md`.** Add to "One implementation per formula": *"`YSUBoundaryLayer` is one NumPy/JAX source that mixes with `climt_fv.column_diffusion`; it has no numba kernel, and its reference is `YSUBoundaryLayerFortran`."*
- [ ] **Step 6: Run** the new tests, the tracer, component and conservation tests. Expected: PASS.
- [ ] **Step 7: Commit:** `feat: YSUBoundaryLayer, nonlocal mixing with closed budgets`.

---

### Task 7: JAX, the builders and the surface coupling

**Files:**
- Create: `tests/test_ysu_jax.py`, `tests/test_ysu_coupling.py`
- Modify: `climt/_components/ysu_boundary_layer/component.py`, `tests/test_io_restart.py`

**Interfaces:**
- Consumes: Task 6.
- Produces: `has_jax_kernel = True`, `jax_constant_fields`, `jax_parameters()`, `with_jax_parameters(values)` as in `StableBoundaryLayer`. Traced fields: all of `YSUParams` and the tunable `StableBoundaryLayerParams`.

- [ ] **Step 1: Write the failing tests**

```python
def test_jax_is_numpy(planet_name, mode):                 # every output and diagnostic, under jit, rtol 1e-12, atol 1e-14
@pytest.mark.parametrize("column", ("convective", "stable", "calm", "no surface flux", "bone dry"))
def test_gradients_are_finite(column):                    # of sum(new T) + sum(new q) in T, q, u, Ts and every parameter
def test_gradient_matches_finite_differences():           # surface heat flux, convective column, rtol 1e-6
def test_float32_is_refused():                            # JaxPrecisionError
def test_column_model_and_gcm_builders_run_it():          # build_column_model(backend="jax") and build_gcm, 10 steps, against NumPy
def test_the_builders_refuse_the_fortran():               # CompileError or TypeError naming YSUBoundaryLayer
def test_restart_is_bit_for_bit():
# tests/test_ysu_coupling.py, helpers of tests/test_implicit_coupling_column.py
def test_air_takes_the_flux_the_surface_applied(surface): # sea ice, land; 1e-9 W m^-2
def test_fixed_point_does_not_depend_on_the_air_response():
def test_interface_residual_is_round_off():
```

- [ ] **Step 2: Run them.** Expected: FAIL on `has_jax_kernel`.
- [ ] **Step 3: Implement.** `array_call` picks `xp` with `is_jax_array` and calls `require_x64`. R is the lowest layer's answer to a unit flux at the ground, solved with `column_diffusion` and `K_heat`; the nonlocal terms do not enter it. `air_response_increments` as in `StableBoundaryLayer`.
- [ ] **Step 4: Run** the new tests and `tests/test_stable_boundary_layer_jax.py`, `tests/test_build_gcm_jax.py`, `tests/test_implicit_coupling_column.py`. Expected: PASS.
- [ ] **Step 5: Commit:** `feat(ysu): JAX, column and GCM builders, implicit surface coupling`.

---

### Task 8: Cloudy buoyancy

**Files:**
- Create: `climt/_components/ysu_boundary_layer/cloud.py`, `tests/test_ysu_cloud.py`
- Modify: `closure.py`, `component.py`, `climt/_core/saturation.py`, `climt/_core/initialization.py`

**Interfaces:**
- Consumes: `ysu_closure(..., cloud=)`.
- Produces:

```python
class Cloud(NamedTuple):          # (nlev, ncol)
    fraction; lift; heating; T    # lift: theta_v the saturated parcel gains over the surface air, K; heating: K/s
def huang_q_sat_and_slope_array(T, p, params) -> (q_sat, slope)          # in _core/saturation.py, a compiled loop
def parcel_lift(theta1, q1, exner, p, eps_v, latent_heat, cp, saturation_params, xp) -> lift
def cloud_corrections(cloud, heat, theta, q, z_interface, top, surface, eps_v, Rv, latent_heat, cp, theta_v1, g, xp) -> (gain, damping)
```

- With `cloud_buoyancy=True` the component also reads `cloud_area_fraction_in_atmosphere_layer`, `air_temperature_tendency_from_longwave` and `..._shortwave` (degK day⁻¹). The two tendencies get registry entries with value 0 on mid levels, so that a default state has them.

- [ ] **Step 1: Write the failing tests**

```python
def test_no_cloud_and_no_heating_is_the_published_scheme_bit_for_bit(xp):    # every output, assert_array_equal
def test_buoyancy_coefficients_at_285_K():        # cloudy: 0.5 on heat, 970 K on water; clear: 1 and 180 K; 5 %
def test_parcel_below_its_cloud_base_gains_nothing():      # lift == 0 there, > 0 above, and equal for NumPy and JAX to 1e-12
def test_cloud_raises_h_and_entrainment():        # idealised cloud-topped layer, 60 W m^-2 of cloud-top cooling
def test_shortwave_heating_offsets_longwave_cooling():     # equal and opposite: same result as no radiation
def test_humidity_stays_non_negative_with_cloud():
def test_budgets_close_with_cloud():
@pytest.mark.slow
def test_dycoms_rf01_entrainment():               # 25 m layers, 6 h, diagnosed cloud, prototype set-up (cloud_column.py)
    assert 2.6 < entrainment_mm_per_s < 3.7       # needed 3.2; the corrections gave 3.10
```

- [ ] **Step 2: Run them.** Expected: FAIL, no module `cloud`.
- [ ] **Step 3: Implement.** The corrections, with F and x from the ground to the top interface z_t:

```
x = z/z_t;  r(z) = R(z) − x R(z_t), R = the running integral of −heating        (K m/s)
c₀ = 1 + ε q,  q₀ = ε θ;   c₁ = f (c_s − c₀),  q₁ = f (c_q − q₀)                f = cloud fraction at the interface
c_s = [1 − q + (1+ε) q L/(R_v T)] / (1 + (L/c_p) G),  c_q = c_s (L/c_p) θ/T − θ,  G = L q/(R_v T²)
gain    = (2/0.85)(g/θ_v1) ∫ [c₁ (w′θ′)₀ (1−x) + q₁ (w′q′)₀ (1−x) − (c₀+c₁) r] dz
damping = (2/0.85)(g/θ_v1) ∫ x (c₁ Δheat + q₁ Δq) dz
w_e = max[F (w_m³ + gain), 0] / max(1 + F damping, ½),   F = 0.15 θ_v1 / (g h Δθ_v)
w*³_top = max(gain − w_e damping, 0)
```

  The integral is the trapezoidal sum over interfaces. `thermal excess += fraction × lift` in the search for h. K gains κ(h−z)(z/h)²[8κ w*³_top (1−z/h)]^(1/3), and w_s uses w*³ + w*³_top. The vapour limit of Task 5 comes last. The parcel is solved with 12 Newton steps.
- [ ] **Step 4: Run** all YSU tests. Expected: PASS.
- [ ] **Step 5: Commit:** `feat(ysu): buoyancy of cloud inside the layer, opt-in`.

---

### Task 9: Column experiments and hand-over

**Files:**
- Modify: `examples/aquaplanet/planets.py`, `examples/aquaplanet/run.py`, `examples/aquaplanet/README.md`, `tests/test_aquaplanet_example.py`, `HISTORY.rst`
- Create: `scripts/experiments/ysu_emanuel_column.py`, `docs/superpowers/plans/2026-12-26-ysu-gcm-handover.md`

**Interfaces:**
- Produces: `make_physics(planet, radiation="socrates", boundary_layer="louis")` and `--boundary-layer {louis,ysu-local,ysu,ysu-cloudy}`. `ysu-local` has `counter_gradient=False, entrainment=False`; all three have `friction_heating=False`, so that drag, stable mixing and friction heat are the same in all four.

- [ ] **Step 1: Failing test:** each choice builds the expected component with those keywords, `louis` leaves the component list as it was, and a one-day TRAPPIST-1e column runs for each (skip without the spectral files).
- [ ] **Step 2: Implement, run, commit:** `feat(aquaplanet): choose the boundary layer`.
- [ ] **Step 3: Does YSU move the vapour that Emanuel moves?** `ysu_emanuel_column.py` runs the TRAPPIST-1e column with SOCRATES, 50 levels, 200 days, last 50 averaged, three ways: `ysu`, `ysu-cloudy`, and `ysu-cloudy` with YSU's K and nonlocal fluxes returned to Louis above the lifting condensation level of the lowest layer (wrapped in the script, not a keyword). At equilibrium the two vapour fluxes add up to the evaporation whatever happens, so the sum is no test. The test is whether removing YSU above cloud base changes the state: humidity at 925 hPa by more than 0.3 g/kg, or the outgoing longwave by more than 5 W m⁻². Write the three profiles (log-pressure axis) and the vapour flux of each scheme to `debug_data/ysu_emanuel/`.
- [ ] **Step 4: Stop and report to Joy** if either limit is passed. The GCM runs wait for that decision.
- [ ] **Step 5: Hand-over note** for Giri: the four commands, 50 levels or more if a deck forms, what to compare (day-side humidity, cloud, day–night temperature contrast, energy imbalance) and the run-to-run spread as the yardstick. Posting it to `climt-paper-tasks` needs Joy's go-ahead.
- [ ] **Step 6: Full suite** as in `AGENTS.md`, failures compared with `origin/develop`, `flake8 climt fortran/climt_fortran --config=tox.ini`. Expected: no new failure. Commit.

---

## Decisions in this plan that the spec does not have

1. **A limit on entrainment** so that humidity cannot become negative (Task 5). It acted in 0.04% of random 50-level columns at 900 s, 0.5% at 3600 s, and in none of the June cases.
2. **`tridiagonal` moves to climt-fv's core layer** (Task 1). The branch it comes from has it one layer up and will need the same line when it merges.
3. **`climt-fortran` becomes 2.1.0 with `_ysu` optional** (Task 4), so present installs go on working.
4. **The wind passed to the Fortran is √(|u₁| wind)** (Task 4), so its drag equals `LouisDrag`'s, gustiness included.
5. **The limits in the Emanuel test,** 0.3 g/kg and 5 W m⁻² (Task 9).

---

## Merge checklist, after climt v1

Joy gave the go-ahead for all of it on 27 December 2026. What touches climt still waits for v1.

- Done on 27 December: item 1 (https://github.com/CliMT/climt-fv/pull/132, tag `v0.3.0`) and item 7
  (https://github.com/JoyMonteiro/climt-paper-tasks/issues/71; the runs start after the manuscript runs).
- Of item 2, the licences of climt, RRTMG and the Mersenne Twister are in the wheels now. Emanuel's code states none.
- Item 6 (the docs pages) was brought forward at Joy's word on 27 December: only the merge of `post-v1` into `develop`
  still waits for v1. `docs/user-guide/ysu_boundary_layer.qmd` covers both components.

**Changed on 26 December 2026:** at Joy's word both climt branches (`feature/ysu-fortran` and `feature/ysu-boundary-layer`) are
merged into `post-v1`, which goes to `develop` after v1. So items 2 to 5 are no longer two pull requests of their own, but what to do
when `post-v1` goes to `develop`: item 3 falls away, the conflict of item 5 is resolved, and the release of `climt-fortran` 2.1.0,
the tests of item 4 and the installation of the released climt-fv remain. Until climt-fv is released (item 1), tox and CI
cannot install it for this branch: run the tests with a checkout of climt-fv's `feature/column-diffusion` on the path.

Open questions: whether to limit cloudy YSU in deep cloud (https://github.com/CliMT/climt/issues/261), and the test
`test_emanuel_callable_from_numba`, which fails now and then (https://github.com/CliMT/climt/issues/262).

1. **climt-fv:** merge `main` into `feature/column-diffusion`, run its suite, open the pull request.
   - `main` now has `_solve` in `climt_fv/dycore/cases/simple_physics.py`, which solves the same system as `column_diffusion`.
     Replace it by `column_diffusion(x, mass, exchange, zeros, 1.)[0]`, `zeros` being no flux on the `n + 1` interfaces, so that
     "One of each" in climt-fv's `AGENTS.md` stays true.
   - Expect a trivial conflict in `tests/test_import_hygiene.py`.
   - After the merge, release the version that holds `column_diffusion`. This plan calls it 0.3.0. If that number has gone to
     something else, change it wherever climt names it: `tox.ini` (three lines), the `ImportError` of `YSUBoundaryLayer`,
     `HISTORY.rst`, `examples/aquaplanet/README.md` and the hand-over note.
2. **climt, first pull request:** merge `develop` into `feature/ysu-fortran`, run the full suite, release `climt-fortran` 2.1.0.
   - Look in the log of the wheel job for the licence test: it was only run on the stub wheel so far.
   - climt's own BSD licence and RRTMG's notices are missing from the `climt-fortran` wheels too. That is older than this work.
3. **No climt release between the two climt pull requests:** the error messages of the first one name `YSUBoundaryLayer`, which only
   the second one adds.
4. **climt, second pull request:** merge `develop` into `feature/ysu-boundary-layer`, install the released climt-fv, run the full suite.
   - Also run `pytest -m slow tests/test_ysu_boundary_layer.py tests/test_ysu_cloud.py`: CI does not run the slow tests, and the
     50-day night column is one of them.
   - Installing climt-fv in tox also switches on sea-ice tests that CI has skipped until now
     (`tests/test_sea_ice_itd_*.py`, part of `tests/test_surface_corrections.py`). Expect more time, and perhaps failures that have nothing to do with YSU.
5. **`HISTORY.rst` conflicts with `develop` in both climt branches:** lines were added on both sides. Keep both.
6. The docs pages, once the freeze ends. Besides the pages of the two components:
   - `docs/user-guide/surface_coupling.qmd`: about line 78 it says that humidity is diffused "with the same matrix", which is not so for
     `YSUBoundaryLayer` in a convective layer; the table of keywords at about line 393 lacks this component.
   - the list of components in `docs/user-guide/compiled_models_jax.qmd`.
7. Post the hand-over note to `climt-paper-tasks`.

The heating of the lowest layer that jumped between surface pressures of 1000 and 1013.2 hPa is traced: round-off in an exactly
uniform layer, in the port as well, gone after an hour. It has nothing to do with pressure or `cloud_top_mixing`
(https://github.com/CliMT/climt/issues/272).
