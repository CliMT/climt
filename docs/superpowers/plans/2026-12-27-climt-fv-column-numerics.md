# climt-fv owns the numerics of climt's columns: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A boundary layer, soil or ice component of climt returns only its physics, and climt-fv does the numerics, so that two boundary-layer schemes differ only in their algorithm.

**Architecture:** climt-fv gets the geometry of an air column (`air_column`) and one implicit mixing step for it (`mix_column`), moved from climt's `ysu_boundary_layer/mixing.py`. One NumPy/JAX source defines each; a numba version inside climt-fv runs when the arrays are NumPy's and numba is installed, and callers do not see which ran. climt's schemes pass in diffusivities, nonlocal fluxes and the exchange with the surface. Soil, snow and ice use `climt_fv.column_diffusion` on whole arrays.

**Tech Stack:** NumPy, numba (optional), JAX (optional), climt-fv, sympl, pytest.

**Spec:** CliMT/climt#274 and Joy's decision of 27 December: all numerics belong to climt-fv, with numba there for speed, and climt's components use only those. This plan replaces the first version of the same day, which kept numba kernels in climt.

**Status:** approved by Joy on 27 December, with the recommendations at the end, except that nothing goes to `develop` before v1.

## Who does what

| | climt-fv | the scheme in climt |
|---|---|---|
| layer masses, heights, interface density | `air_column` | |
| diffusivities K, nonlocal fluxes | | its closure |
| the surface | implicit exchange and known flux, inside the solve | the exchange coefficient or the flux |
| heat variable, T + g z / c_p | `mix_column` | |
| the solve, the fluxes that did it, friction heat | `mix_column` | |
| response R of the lowest layer to a surface flux | `air_response` | |

## Measured before planning

27 December, 28 levels, climt `a318dc43`, climt-fv 0.3.0, on a machine busy with other jobs (load 25 to 60), so good to some tens of percent. "New" is a prototype of Tasks 1 and 3: geometry and mixing in climt-fv's form, Louis's K in a kernel of its own.

| `StableBoundaryLayer`'s physics | today, 1 thread | new, 1 thread | today, 5 threads | new, 5 threads |
|---|---|---|---|---|
| 1 column | 0.012 ms | 0.010 ms | 0.023 ms | 0.010 ms |
| 128 columns | 0.57 ms | 0.56 ms | 0.31 ms | 0.38 ms |
| 2,048 columns | 17 ms | 23 ms | 3.8 ms | 6.7 ms |
| 18,048 columns | 143 ms | 135 ms | 47 ms | 35 ms |

So one call on arrays costs one column nothing. At 2,048 columns the new form was slower in every run (1.2 to 1.8 times); Task 3 has to measure this again on a quiet machine. NumPy instead of numba takes 1.8 ms for 1 column.

- **Results.** `StableBoundaryLayer` moves by at most 5e-13 K and 1e-14 m/s in a step. Against YSU's present mixing, with nonlocal fluxes, friction heat, tracers and R, the numba form gives identical numbers.
- **Compiling** took 7.7 s in a new process, so the kernels are cached on disk.
- **A trap in numba 0.68.1.** In the first prototype `work[:] = 0.` inside a `prange` loop did not take effect where it stood, and vapour's nonlocal flux leaked into the tracers (an error of 8e-6). It happened only in parallel and only with nonlocal fluxes. With the work on one column in a plain `@njit` function that the `prange` loop calls, the result is exact. Task 1 requires that form and tests for it. The two boundary-layer kernels of climt do not have the fault (parallel and plain Python agree exactly).

## Global Constraints

- Tasks 1 and 2 are in `CliMT/climt-fv`, from `origin/main`, by pull request. The others are in climt, one branch per task from `origin/post-v1`, each reviewed. Don't commit in `~/github/climt-post-v1`. Merging, tagging and publishing need Joy's word.
- Results stay the same to round-off (`rtol=1e-12`, `atol=1e-12 * max|field|`) except in the commits marked **results change**, which give the measured change in physical units.
- `import climt_fv` loads NumPy only: numba and JAX load at the first call that needs them. Without numba everything still works, on NumPy.
- `import climt` does not load JAX.
- climt-fv takes physical constants as arguments and never imports climt.
- `climt-dev` is shared: don't upgrade its climt-fv. Put the new one on `PYTHONPATH`, ahead of the worktree, with `NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1`.
- Run independent test files as separate processes at the same time, at most five. Never run `tests/test_hd209458b_reproduction.py`.

## Review Focus

1. More columns than the parallel threshold, with nonlocal fluxes and tracers together: each tracer is mixed with no flux but its own (Task 1).
2. No numba (Pyodide): the same results, from NumPy (Task 1).
3. One state with NumPy and JAX arrays mixed: the JAX path runs, and is not sent to numba (Task 1).
4. Ice at the melting point under strong heating, and ice that is almost gone: energy closes and nothing is NaN (Task 6).
5. A soil with one layer, or ice with two levels: the soil steps; the ice refuses fewer than 3 levels when it first sees them, saying so (Tasks 5 and 6).

---

### Task 0: Soil warmer than freezing (done, reviewed)

`fix/warm-soil-freezing`, 23087237, from `origin/develop`. It conflicts with `post-v1` only in `HISTORY.rst`. Task 5 needs it. It reaches `post-v1` with Task 5, and `develop` only after v1 is released.

---

### Task 1: climt-fv mixes an air column

**Files (climt-fv):**
- Create: `climt_fv/air_column.py`, `climt_fv/_air_column_numba.py`, `tests/test_air_column.py`
- Modify: `climt_fv/diffusion.py`, `climt_fv/__init__.py`, `pyproject.toml` (extra `numba = ["numba>=0.59"]`), `tests/test_import_hygiene.py`, `AGENTS.md` ("One of each", and the layer diagram), `HISTORY.rst`, the CI job that has numba

**Interfaces, produced:**

```python
class AirColumn(NamedTuple):
    z: Any             # (n, ncol), m above the ground
    z_interface: Any   # (n + 1, ncol)
    rho: Any           # (n - 1, ncol), interior interfaces
    mass: Any          # (n, ncol), kg m-2
    coupling: Any      # (n - 1, ncol), g rho^2 / (p_below - p_above); times K, the conductance

class Mixing(NamedTuple):          # what a scheme returns
    K_heat: Any; K_scalar: Any; K_momentum: Any        # (n - 1, ncol), m2 s-1
    heat: Any = None; vapour: Any = None               # nonlocal fluxes over rho, upward; None is zero
    momentum_u: Any = None; momentum_v: Any = None

class SurfaceEnd(NamedTuple):      # flux + exchange * (target - new value of the lowest layer)
    flux: Any = 0.; exchange: Any = 0.; target: Any = 0.

def air_column(T, q, p, p_int, ps, Rd, g, eps_v) -> AirColumn
def mix_column(T, q, u, v, tracers, column, mixing, heat_end, vapour_end, drag, cp, g, dt,
               friction_heating=False) -> Mixed
def air_response(column, K_heat, dt) -> R    # (ncol,), m2 s kg-1
```

`tracers` is one array `(ntracer, n, ncol)`, as in `climt_fv.tracers`, and so is `Mixed.tracers`; `Mixed`'s other fields keep the names they have in climt. `heat_end.flux` is in W m-2 and its `target` in K.

- [ ] **Step 1: Save a golden fixture** `tests/golden/air_column.npz` from climt `a318dc43`: inputs and outputs of `layer_heights`, `mix_column` and `air_response`, for 28 levels and 80 columns, `K` between 0.01 and 100 m2/s, nonlocal fluxes of 0.05 K m/s, 2e-5 m/s and 0.02 m2/s2, two tracers, friction heat on and off, and the three kinds of surface (exchange, known flux, none).
- [ ] **Step 2: Write the failing tests.** `golden()` returns the arguments of `mix_column`; `plain` is the NumPy path (the numba loader patched to return `None`).

```python
@pytest.mark.parametrize("path", ("numpy", "numba", "jax"))
def test_golden(path): ...                    # every field of Mixed, z, rho and R, rtol 1e-12

@pytest.mark.parametrize("ncol", (1, 80))     # serial and parallel
def test_a_tracer_feels_no_flux_but_its_own(ncol):
    args = golden(ncol)                       # with nonlocal fluxes of heat, vapour and momentum
    mixed = mix_column(**args)
    column, K = args["column"], args["mixing"].K_scalar
    for before, after in zip(args["tracers"], mixed.tracers):
        alone, _ = column_diffusion(before, column.mass, column.coupling * K,
                                    np.zeros_like(column.z_interface), args["dt"])
        np.testing.assert_allclose(after, alone, rtol=1e-13)

def test_energy_closes_with_friction_heat():
    """c_p T + g z + kinetic energy changes by the surface heat flux alone."""

def test_without_numba_numpy_runs(monkeypatch): ...    # sys.modules["numba"] = None; same as golden
def test_numpy_and_jax_arrays_together_give_jax(): ...
def test_inputs_are_not_changed(): ...
```

  `test_import_hygiene.py` also asserts that numba is loaded after the first call on NumPy arrays, and not before.

- [ ] **Step 3: Move the source.** `air_column` is climt's `layer_heights` plus density and mass; the rest is `mixing.py`. Keep the order of operations.
- [ ] **Step 4: Write the numba kernels.** One `@njit` function takes one step of one column (matrix, solve, fluxes, both ends); one `@njit` function does all the work on column `c`; a serial and a parallel driver, with different names because numba's cache would confuse them, only loop and call it. `cache=True`. Parallel from 64 columns. No assignment to a slice inside `prange`.
- [ ] **Step 5: `column_diffusion` uses the same step** for NumPy arrays of one or two dimensions, after broadcasting. Its present tests pass on both paths.
- [ ] **Step 6: Time it** with 1, 128, 2,048 and 18,048 columns on 1 and 5 threads; put the table in the pull request.
- [ ] **Step 7: Run** the fast suite and flake8, commit, open the pull request.

---

### Task 2: Release climt-fv 0.4.0, and climt requires it

**Files (climt):** `pyproject.toml`, the CI workflows, `climt/_components/ysu_boundary_layer/component.py`, `climt/_components/sea_ice_itd/transport.py`, `climt/_core/climt_fv_cloud.py`, the tests that skip without climt-fv, `HISTORY.rst`, the installation page

- [ ] **Step 1: Joy tags 0.4.0** on GitHub. PyPI is needed only before a climt release that contains this plan, because PyPI refuses packages that depend on a git address.
- [ ] **Step 2:** add `"climt-fv>=0.4,<1"` to `dependencies` and the `numba` extra; CI and `scripts/bootstrap_dev_env.sh` install the tag from GitHub until PyPI has it. climt-fv is pure Python, so the Pyodide wheel keeps working.
- [ ] **Step 3:** import climt-fv at the top of the modules that use it, and remove the lazy imports with their error messages and `importorskip`s. `test_import_climt_does_not_import_climt_fv` becomes a test that `import climt` loads no JAX.
- [ ] **Step 4:** run the files changed and `tests/test_jax_isolation.py`; commit.

---

### Task 3: The boundary layers use it

One commit per scheme. Before each, save the component's outputs for `surface_fluxes` in `'bulk'`, `'external'` and `None`, with and without `report_air_response`, for 28 levels and 80 columns.

**Files (climt):** the three components, `stable_boundary_layer/{diffusivity,kernels_jax}.py`, their tests and docs pages, `HISTORY.rst`. **Deleted:** `ysu_boundary_layer/mixing.py`, `_diffuse_profile`, `diffuse_profile_jax`, `layer_heights`.

- [ ] **Step 1: `YSUBoundaryLayer`.** `_closure` returns a `Mixing` (and the height); `louis_column` takes an `AirColumn` and returns the two K. Same to round-off on NumPy and JAX.
- [ ] **Step 2: `StableBoundaryLayer`.** The numba kernel is reduced to `louis_diffusivities(T, q, u, v, p, z, params, long_tail) -> (K_m, K_h)`; the JAX path uses `louis_column`. Both then call `mix_column`. Same to round-off.
- [ ] **Step 3: `SimpleBoundaryLayer`.** Its kernel returns `(K, boundary_layer_height)`. It has one K for heat, vapour and momentum. In this commit it keeps its own heights of the interfaces and its 0.608, so the results are the same to round-off.
- [ ] **Step 4: `SimpleBoundaryLayer` takes the heights of `AirColumn`. Results change.** Its own come from a separate hypsometric sum. Measured over a day with dry profiles of 0, 6.5 and 9.8 K/km: temperature by at most 0.04 K with 28 levels and 0.01 K with 60, and the layer's top by at most 12 m of 12 km. Its 0.608 becomes `Rv/Rd - 1` in the same commit; measure both together again.
- [ ] **Step 5: Friction heat.** `StableBoundaryLayer` and `SimpleBoundaryLayer` get the keyword `friction_heating=False`, with YSU's meaning. Their defaults, and YSU's `True`, do not change. Test: with the keyword on, energy closes, in the pattern of YSU's test.
- [ ] **Step 6: `diffuse='temperature'` goes. Results change for whoever used it.** The heat variable is numerics now, and `mix_column` has one. The option only reproduces results from before September 2026, and mixes towards a stable layer. The keyword `diffuse` is removed from both components, with a `**Removed**` entry in `HISTORY.rst`, and from the tests, the docs pages and `scripts/experiments/implicit_coupling_trappist_column.py`.
- [ ] **Step 7: Time it** on a quiet machine, before and after, for Task 1's four sizes. For 1 column the limit is on what a user runs: the whole component call at most 1.1 times as long (0.86 ms today, of which `array_call` 0.047 and the kernel 0.011), and a step of the paper's column with `build_column_model` at most 1.05 times. Report `array_call` too. For the other sizes the physics may take 1.25 times as long. If slower, stop and report.
- [ ] **Step 8: Run** the boundary-layer, YSU, air-response, coupling, conservation, tracer and JAX column tests. No cached output changes, except `SimpleBoundaryLayer`'s in Step 4.

---

### Task 4: `SimplePhysics` says that it stays apart

Joy: it does not change. It keeps its published numerics: potential temperature, a density without vapour, the surface fluxes before the solve.

- [ ] Its docstring and docs page say that it differs from the other boundary layers in its numerics too, so a comparison with them is not one of algorithms alone. Commit.

---

### Task 5: The soil

**Files (climt):** `climt/_components/second_best/{kernels,component}.py`, `tests/test_second_best.py`, `docs/user-guide/second_best.qmd`, `HISTORY.rst`

**Interfaces:** `_best_subsurface_step(T, X_w, X_i, surface_flux_bc, dt, dz, kappa, cv, Tf, Lf, rho_w, flux_coefficient=0.0, reference_temperature=0.0) -> (T_new, X_w_new, X_i_new, applied)`, on `(n,)` or `(n, ncol)`, no longer jitted.

In climt-fv's terms: `mass = cv dz`, `conductance = kappa / dz`, `flux` zero but for `-surface_flux_bc` at the top, `last = (flux_coefficient, reference_temperature)`, and `applied = -fluxes[-1]`.

- [ ] **Step 1: Save the outputs** for 200 random columns of 8 layers (T 262 to 300 K, water 0 to 0.4, ice 0 to 0.2, flux -300 to 300 W m-2, `flux_coefficient` 0 or 20).
- [ ] **Step 2: Write the failing tests:** five columns together equal each alone (`rtol=1e-13`); one layer changes by the applied flux alone; JAX arrays give NumPy's results (`rtol=1e-12`).
- [ ] **Step 3: Rewrite the kernel,** and replace the loop over columns in `array_call` by one call on the land columns.
- [ ] **Step 4: Compare and time.** Same to round-off. On plain NumPy the step took 0.055 ms instead of 0.003 ms for 1 column, 0.07 instead of 0.30 ms for 128, and 2 instead of 22 ms for 9,000; the numba path of Task 1 should help the first.
- [ ] **Step 5: Run** the `SecondBEST`, surface and coupling tests; docs; commit.

---

### Task 6: Snow and ice

Two faults of the present solver, both found while planning.

1. **Too much conduction.** The state puts `n` temperatures on levels `H / (n - 1)` apart, and the components solve with `H / n`. A linear profile through 1 m of ice with 20 K across it conducts 44.4 W m-2. `LandIce` gives 55.5 with 5 levels, 49.3 with 10 (the default) and 45.9 with 30. `SeaIce` has the same line. This is on `develop` too.
2. **A skin that stores no heat.** The top row of the matrix has no storage and the interior is Crank-Nicolson, so the column's energy does not close.

The finite volumes: every level is the centre of a volume, and the first and last have half of one, so the state keeps its meaning and `surface_temperature` stays the top level. Error of the skin temperature after a day, 1 m of ice, a flux of 20 W m-2 into it, against 400 levels:

| levels | the components today | spacing corrected | finite volumes |
|---|---|---|---|
| 5 | +4.6 K | +3.5 K | -0.4 K |
| 10 | +2.1 K | +1.5 K | -0.07 K |
| 30 | +0.6 K | +0.4 K | -0.01 K |

With a surface flux that responds to the skin by 15 W m-2 K-1, as over real ice, today's error with 10 levels is 0.25 K and the finite volumes' below 0.01 K. The budget closes to 1e-10 W m-2.

**Files (climt):** `climt/_components/{land_ice,sea_ice}/component.py`, their tests, docs pages and caches, `HISTORY.rst`. Create `climt/_core/ice_column.py`. **Deleted at the end:** `snow_ice_column.py`, `snow_ice_column_jax.py`, `land_ice/kernels_jax.py`.

**Interfaces:** `ice_step(T, dz, rho_c, kappa, base_temperature, flux, coefficient, T_melt, dt) -> IceStep(T, base_flux, melt_flux, applied)`, for NumPy and JAX; `T` is `(n, ncol)` with the base at 0, `rho_c` and `kappa` are `(n - 1, ncol)`, and fluxes are in W m-2.

- `mass` of a level is half of each layer beside it: `0.5 dz (rho_c below + rho_c above)`.
- The base level is held at `base_temperature`: solve for the levels above it, with `first = (kappa[0] / dz, base_temperature)`. The heat stored in the base's half volume when that temperature changes is part of `base_flux`.
- Top not melting: `last = (coefficient, T_top_old + flux / coefficient)`, or the known flux where `coefficient` is 0.
- Top melting: solve for the levels between, with `last = (kappa[-1] / dz, T_melt)`. `melt_flux` is the applied flux at `T_melt`, less what is conducted down, less what warms the top's half volume to `T_melt`.
- Both are solved for every column and `where` picks one, as the JAX twin does now. A column melts if the solve that is free to warm ends above `T_melt`. (Changed in review, 27 December 2026; Joy is told, no answer yet. The plan first kept the old rule, by which only a top that started at the melting point could melt, and the skin overshot.)

- [ ] **Step 1: Correct the spacing. Results change.** On `fix/ice-level-spacing`; it reaches `post-v1` with the ice branch. Not to `develop` before v1 is released (Joy, 27 December 2026, which overrides the earlier approval). `dz = total_height / (num_layers - 1)` in the three kernels, and the same spacing in `LandIceSurface`'s `land_ice_ground_heat_flux` (`land_ice/surface.py:333`). Test: the linear profile above gives 44.4 W m-2 within 1e-3 for 5, 10 and 30 levels.
- [ ] **Step 2: Write the failing tests** of `ice_step`: energy closes to 1e-8 W m-2 over 500 random columns, melting and not, with snow and without; with 10 levels the skin is within 0.1 K of 400 levels in the table's case; NumPy equals JAX; no NaN for 1 mm of ice; fewer than 3 levels raise `ValueError`.
- [ ] **Step 3: Write `ice_step`,** and use it in both components. **Results change.** The bookkeeping of thickness, snow, albedo and melt energy keeps its formulas.
- [ ] **Step 4: Measure on Earth:** a year of `SeaIce` and of `LandIceSurface` in one column at 80 N and over Greenland, with the real components and `CoupledSurface`, before Step 1, after it and after Step 3. Put the changes of skin temperature, thickness and flux at the base in the commit message.
- [ ] **Step 5:** regenerate only the ice caches, run the ice, surface, coupling and conservation tests, update the docs, delete the old solvers, commit.

---

### Task 7: The rule, and a test that keeps it

**Files (climt):** `AGENTS.md`, `climt/_core/tridiagonal.py` (docstring), `tests/test_numerics_live_in_climt_fv.py`

- [ ] **Step 1: The test** reads every file under `climt/_components` and fails on an import of climt's tridiagonal solvers, and on a function whose name contains `diffuse`, `advect`, `upwind`, `upstream` or `flux_divergence`, outside this list, which gives a reason for each entry:

```python
EXEMPT = {
    "simple_physics/kernel.py": "keeps its published numerics",
    "sea_ice_itd/mechanics.py": "ridging spreads ice in thickness; no operator for it in climt-fv",
    "sea_ice_itd/transport.py": "calls climt_fv.ffsl_sweep",
    "codron_ocean/kernels.py": "until climt-fv has the ocean's transport",
    "codron_ocean/kernels_jax.py": "until climt-fv has the ocean's transport",
}
```

  Check that it fails on `origin/post-v1` as it was before Task 3. A name cannot catch everything, so the rule is also for reviewers.
- [ ] **Step 2: `AGENTS.md`,** "One implementation per formula": "Numerics belong to climt-fv: diffusion, advection, the geometry of a column, implicit surface exchange. A component returns its physics (diffusivities, fluxes, exchange coefficients) and calls climt-fv for the step. If climt-fv lacks an operator, add it there, with its numba version." `solve_tridiagonal` stays for the interpolation, ridging and `SimplePhysics`.
- [ ] **Step 3: Run the full suite** in at most five processes, compare with `origin/post-v1`, commit.

---

## Not in this plan

- **`CodronOcean`'s horizontal transport and diffusion:** a plan of its own. climt-fv has upwind and centred face values and closed faces in its reconstruction. It lacks horizontal diffusion with coasts and the exchange between two layers that goes with a divergent flow.
- **Transport inside the Emanuel scheme, and the Fortran components.**

## Decided by Joy, 27 December: yes to 1 and 2; 3 is corrected on `post-v1` only

1. Remove `diffuse='temperature'` (Task 3, Step 6)? Recommended.
2. Give `SimpleBoundaryLayer` climt-fv's heights, for at most 0.04 K after a day (Task 3, Step 4)? Recommended: otherwise it still differs from the others in its numerics.
3. The spacing of the ice (Task 6, Step 1) is a fault on `develop` as well. Correct it there before v1? Recommended. **Joy, 27 December 2026: no. Nothing of the post-v1 issues goes to `develop` until v1 is released, the soil fix included.**
