# Column diffusion from climt-fv: soil and boundary layers. Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** The soil, `StableBoundaryLayer`, `SimpleBoundaryLayer` and `SimplePhysics` take one implicit step of column diffusion from climt-fv's equations and stop assembling matrices of their own, with no result moved beyond round-off.

**Architecture:** Code that works on whole arrays (the soil, and the JAX path of `StableBoundaryLayer`) calls `climt_fv.column_diffusion`. The three numba kernels, which work column by column, call one shared numba twin of it, `climt._core.column_diffusion.diffuse_column`, and a test holds the twin to climt-fv. Ice is a separate plan, because its results change.

**Tech Stack:** NumPy, numba, JAX (optional), climt-fv 0.3.0, sympl, pytest.

**Spec:** CliMT/climt#274, and section 7 of `docs/superpowers/specs/2026-12-26-ysu-boundary-layer-design.md`.

## Why the numba kernels stay

The issue asks for the speed before any kernel is replaced. Measured on 27 December (one thread, 28 levels, climt `a318dc43`, climt-fv 0.3.0, on a machine that other jobs were using, so good to some tens of percent):

| | numba, now | climt-fv, NumPy |
|---|---|---|
| `StableBoundaryLayer` physics, 1 column | 0.013 ms | 1.8 ms |
| the same, 128 columns | 0.54 ms | 2.2 ms |
| the same, 18,048 columns | 81 ms | 105 ms |
| the same, 18,048 columns, 5 threads | 23 ms | 99 ms |
| four solves alone, 1 column | 0.007 ms | 0.38 ms (0.09 ms stacked into one call) |
| soil step, 1 column | 0.003 ms | 0.055 ms |
| soil step, 128 columns | 0.30 ms | 0.074 ms |
| soil step, 9,000 columns | 22 ms | 2.0 ms |

The paper's column takes 0.32 ms for a whole step with `build_column_model`, and the `SimplePhysics` kernel in it about 0.01 ms (`benchmarks/results/`). Four NumPy solves would more than double that step. The soil is the opposite case: it calls its kernel once per column from Python, so arrays win from about 128 columns, and 0.05 ms for one column is small beside the component's own overhead.

The numba twin costs what the present solver costs (1.14 µs per solve for both). Over 400 random columns it is within 1.9e-12 K of `climt_fv.column_diffusion` and within 1.4e-12 K of `_diffuse_profile`.

## Global Constraints

- Branches start from `origin/post-v1` and are reviewed before they merge there. Nothing goes to `develop`. Don't commit in `~/github/climt-post-v1`.
- One branch per task. Tasks 1 and 2 are independent of the others; Tasks 4 and 5 need Task 3; Task 6 is last.
- No result moves beyond round-off, except in Task 1. Bound: `rtol=1e-12`, `atol=1e-12 * max|field|`. If a cached output fails, fix the order of operations; don't regenerate the cache.
- `import climt` imports neither `climt_fv` nor `jax`.
- climt-fv is 0.3.0 or later. The `climt-dev` environment has 0.2.0 and other sessions share it, so don't upgrade it. Put 0.3.0 on the path, from the root of your worktree:

```bash
mkdir -p ../_climt_fv_0.3.0
git -C ~/github/climt-fv archive v0.3.0 climt_fv | tar -x -C ../_climt_fv_0.3.0
export PYTHONPATH=$PWD/../_climt_fv_0.3.0:$PWD NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=~/miniconda3/envs/climt-dev/bin/python
$PY -c "from climt_fv import column_diffusion"    # must print nothing
```

- Run test files that don't depend on each other as separate processes at the same time, at most five. `tests/test_implicit_coupling_column.py` takes minutes, so give it a process of its own.
- Never run `tests/test_hd209458b_reproduction.py`.

## Before this reaches `develop`

After Task 2 `SecondBEST` needs climt-fv, which it does not need today, and climt-fv is not on PyPI. PyPI refuses a package that depends on a git address, so climt-fv has to be published there, and `climt-fv>=0.3,<1` added to `dependencies` in `pyproject.toml`, before a climt with Task 2 is released. Publishing is Joy's step. Until then `SecondBEST` raises the same `ImportError` as `YSUBoundaryLayer`, saying what to install.

## Review Focus

1. Warm soil under a net loss of heat (every night): it cools by the heat lost and no more (Task 1).
2. A grid with one soil layer (`n_soil_interface_levels=2`), so no interior interface: the step runs and closes its budget (Task 2).
3. climt-fv missing or too old: the error comes when the component is built, not at its first step, and says what to install (Task 2).
4. `StableBoundaryLayer` on NumPy arrays without climt-fv: it works as before, since only its JAX path needs it (Task 5).
5. A timestep that carries units (`UnytBackend`): results stay plain floats; the components' `float(timestep.total_seconds())` is kept (Task 3).

---

### Task 1: Soil warmer than freezing no longer drops to freezing when it loses heat

A bug found while reading the kernel. When the applied surface flux is zero or negative, `_best_subsurface_step` caps the whole column at the freezing point (`if applied <= 0: T_new = np.minimum(T_new, Tf)`). Soil at 290 K under a net flux of -20 W m⁻² has 273.15 K in all layers after one step of 10 minutes. The cap has been there since `6dbcb407` (July), and it is on `develop`. The AMIP runs use `BucketHydrology` and are not affected.

The cap can go. The line before it already adds the latent heat of what freezes or melts, limited by the water or ice present, and that brings a layer to freezing exactly when it should. Without the cap, over 20,000 random steps, the budget closes to 4e-9 W m⁻² (7e5 with it), and no layer holds ice above freezing or water below it. The soil's tests and cached outputs pass unchanged.

This is a change of physics, so it is a commit of its own, before the solver changes.

**Files:**
- Modify: `climt/_components/second_best/kernels.py`, `tests/test_conservation.py` (`TestSecondBESTEnergy.modify_state`), `HISTORY.rst`
- Test: `tests/test_second_best.py`

- [ ] **Step 1: Write the failing test**

```python
@pytest.mark.parametrize("flux", (-300.0, -20.0, 0.0, 20.0))
@pytest.mark.parametrize("ice", (0.0, 0.1))
def test_subsurface_step_keeps_its_energy(flux, ice):
    """The soil changes by the heat that enters it, on both sides of freezing."""
    from climt._components.second_best.kernels import _best_subsurface_step

    cv, dz, dt, Tf, Lf, rho_w = 2.0e6, 0.1, 600.0, 273.15, 3.34e5, 1000.0
    T = np.linspace(271.0, 290.0, 6)
    X_w, X_i = np.full(6, 0.2), np.full(6, ice)
    T_new, _, X_i_new, applied = _best_subsurface_step(
        T, X_w, X_i, flux, dt, dz, 1.5, cv, Tf, Lf, rho_w, 0.0, T[-1])

    def energy(T, X_i):
        return dz * np.sum(cv * T - rho_w * Lf * X_i)

    assert (energy(T_new, X_i_new) - energy(T, X_i)) / dt == pytest.approx(applied, abs=1e-6)
```

- [ ] **Step 2: Run it.** `$PY -m pytest -q tests/test_second_best.py -k keeps_its_energy`. Expected: 3 failed, 5 passed. The three without ice and with flux -300, -20 and 0 fail. With ice they pass today, because melting it takes up the heat before the cap acts.
- [ ] **Step 3: Delete the two lines of the cap** in `_best_subsurface_step`.
- [ ] **Step 4: Make the conservation test harder.** In `TestSecondBESTEnergy.modify_state` start the soil at 290 K instead of 260 K, and cut the comment down to its point 1 (no water or ice, so that `amount` need not count latent heat). Point 2 described the cap.
- [ ] **Step 5: Run** `tests/test_second_best.py`, `tests/test_conservation.py`, `tests/test_components.py -k SecondBEST`, `tests/test_surfaces.py`, `tests/test_air_response_surfaces.py` and `tests/test_implicit_coupling_column.py`. Expected: all pass, no cache changed.
- [ ] **Step 6: Commit**, with a `**Fixed**` entry in `HISTORY.rst` that gives the 290 K example: `fix(second-best): soil above freezing no longer drops to freezing when it loses heat`.

---

### Task 2: The soil steps with `climt_fv.column_diffusion`

**Files:**
- Create: `climt/_core/climt_fv_support.py`
- Modify: `climt/_components/second_best/kernels.py`, `climt/_components/second_best/component.py` (`__init__`, step 5 of `array_call`), `climt/_components/ysu_boundary_layer/component.py` (`_column_diffusion` goes), `docs/user-guide/second_best.qmd`, `HISTORY.rst`
- Test: `tests/test_second_best.py`

**Interfaces:**
- Produces: `climt._core.climt_fv_support.require_column_diffusion(component_name: str) -> Callable`. It returns `climt_fv.column_diffusion`, or raises `ImportError` with today's YSU message and `component_name` in place of `YSUBoundaryLayer`.
- Produces: `_best_subsurface_step(T, X_w, X_i, surface_flux_bc, dt, dz, kappa, cv, Tf, Lf, rho_w, flux_coefficient=0.0, reference_temperature=0.0, xp=np) -> (T_new, X_w_new, X_i_new, applied)`. The order of arguments is today's. `T`, `X_w`, `X_i` are `(n,)` or `(n, ncol)`, the surface at index `n - 1`; the arguments of a column are scalars or `(ncol,)`; `applied` has the shape of `T[-1]`. It is no longer jitted.

The equations in climt-fv's terms (a flux is positive towards increasing index, here upwards):

- `mass = cv * dz` in every layer, `conductance = kappa / dz` on the `n - 1` interior interfaces;
- `flux` is zero but for `flux[n] = -surface_flux_bc`;
- `last = (flux_coefficient, reference_temperature)`, and `applied = -fluxes[-1]`.

- [ ] **Step 1: Save the reference.** On the commit before this task, write the kernel's four outputs for these inputs to a file outside the repository: `rng = np.random.default_rng(0)`, 200 columns of 8 layers, `T` 262 to 300 K, `X_w` 0 to 0.4, `X_i` 0 to 0.2, net flux -300 to 300 W m⁻², `dz` 0.05 to 0.5 m, `kappa` 0.3 to 2.5, `cv` 1e6 to 3e6, `flux_coefficient` 0 in half of the columns and 20 in the rest, `dt` 600 s.
- [ ] **Step 2: Write the failing tests**

```python
def _soil(ncol, n=8):
    rng = np.random.default_rng(1)
    T = rng.uniform(262.0, 300.0, (n, ncol))
    return (T, rng.uniform(0.0, 0.4, (n, ncol)), rng.uniform(0.0, 0.2, (n, ncol)),
            rng.uniform(-300.0, 300.0, ncol), 600.0, rng.uniform(0.05, 0.5, ncol),
            rng.uniform(0.3, 2.5, ncol), rng.uniform(1e6, 3e6, ncol),
            273.15, 3.34e5, 1000.0, np.full(ncol, 20.0), T[-1].copy())


def _column(args, k):
    return [a[..., k] if isinstance(a, np.ndarray) else a for a in args]


def test_soil_columns_are_independent():
    from climt._components.second_best.kernels import _best_subsurface_step
    args = _soil(5)
    together = _best_subsurface_step(*args)
    for k in range(5):
        for a, b in zip(together, _best_subsurface_step(*_column(args, k))):
            np.testing.assert_allclose(a[..., k], b, rtol=1e-13)


def test_soil_of_one_layer():
    """No interior interface: the layer changes by the applied flux alone."""
    from climt._components.second_best.kernels import _best_subsurface_step
    T_new, _, _, applied = _best_subsurface_step(
        np.array([290.0]), np.zeros(1), np.zeros(1), -50.0, 600.0, 0.1, 1.5, 2.0e6,
        273.15, 3.34e5, 1000.0)
    assert applied == pytest.approx(-50.0)
    assert T_new[0] == pytest.approx(290.0 - 50.0 * 600.0 / (2.0e6 * 0.1), rel=1e-13)


@pytest.mark.jax
def test_soil_step_on_jax_arrays():
    pytest.importorskip("jax")
    from jax import numpy as jnp
    from climt._components.second_best.kernels import _best_subsurface_step
    args = _soil(5)
    on_jax = [jnp.asarray(a) if isinstance(a, np.ndarray) else a for a in args]
    for a, b in zip(_best_subsurface_step(*on_jax, xp=jnp), _best_subsurface_step(*args)):
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-15)


def test_without_climt_fv_the_soil_is_refused_when_built(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "climt_fv", None)    # as if it were not installed
    with pytest.raises(ImportError, match="SecondBEST needs climt_fv.column_diffusion"):
        SecondBEST()
```

  Enable x64 in the JAX test the way the other `jax` tests of climt do.

- [ ] **Step 3: Run them.** Expected: failures from the two-dimensional input, the `xp` keyword and the missing error.
- [ ] **Step 4: Write `require_column_diffusion`,** and use it in `YSUBoundaryLayer` in place of `_column_diffusion`.
- [ ] **Step 5: Rewrite `_best_subsurface_step`** on arrays with the equations above. The freeze/melt part keeps its formulas, with `xp` for `np`. `SecondBEST.__init__` calls `require_column_diffusion("SecondBEST")`.
- [ ] **Step 6: Replace the loop over columns** in `SecondBEST.array_call` by one call on the land columns, and write its outputs back with `land_mask`.
- [ ] **Step 7: Compare with Step 1's file.** Expected: all four outputs within the global bound. Put the largest temperature and flux differences in the commit message.
- [ ] **Step 8: Run** the files of Task 1's Step 5, `tests/test_ysu_boundary_layer.py` and `tests/test_jax_isolation.py`. Expected: all pass, no cache changed.
- [ ] **Step 9: Docs.** In `second_best.qmd` the solve is climt-fv's, and `SecondBEST` needs climt-fv 0.3.0. `HISTORY.rst`: a `**Changed**` entry that says the same.
- [ ] **Step 10: Commit** `refactor(second-best): the soil mixes with climt_fv.column_diffusion, all columns at once`.

---

### Task 3: One numba column step, used by both simple boundary layers

**Files:**
- Create: `climt/_core/column_diffusion.py`, `tests/test_column_diffusion.py`
- Modify: `climt/_components/simple_boundary_layer/component.py`, `climt/_components/stable_boundary_layer/component.py`, and the tests that import `_diffuse_profile` (`tests/test_air_response.py`, `tests/test_louis_diffusivity.py`, `tests/test_simple_boundary_layer.py`)

**Interfaces:**
- Produces: `diffuse_column(c, mass, conductance, dt, flux, exchange, target) -> new_c`, decorated with `@jit_compile`. `c` and `mass` are `(n,)`, `conductance` is `(n - 1,)`, the others are floats. `flux` is the known flux into layer 0, `exchange * (target - new_c[0])` the implicit one, and nothing crosses the other end. It equals `climt_fv.column_diffusion(c, mass, conductance, [flux, 0, ..., 0], dt, first=(exchange, target))[0]`. It solves with `solve_tridiagonal` and does not change its inputs.

What the two kernels pass:

| Was | Becomes |
|---|---|
| layer thickness inside the matrix | `mass = (p_int[:-1] - p_int[1:]) / g` |
| `rho`, `diff` | `conductance = g * rho * rho * K / (p[:-1] - p[1:])` |
| `beta_h`, `beta_h * Ts` | `exchange = cond_h`, `target = Ts` (`qs` for vapour) |
| `g dt F / (Cp dp0)`, `g dt F / (Lv dp0)` | `flux = F / Cp`, `flux = F / Lv` |
| `beta_m` | `exchange = cond_m`, `target = 0` |
| the response: a unit source, then `* g dt / dp0` | `flux = 1` on a column of zeros; the response is `new_c[0]` itself |

- [ ] **Step 1: Save the reference.** On the commit before this task, write the outputs and diagnostics of `SimpleBoundaryLayer` and `StableBoundaryLayer` to a file outside the repository, for `surface_fluxes` in `'bulk'`, `'external'` and `None`, both values of `diffuse`, and `report_air_response=True` where the mode allows it. State: 28 levels, 16 columns, seeded perturbations of 0.3 K and 1 m/s, `dt` 600 s. Also save the time of each kernel for 1 column.
- [ ] **Step 2: Write the failing tests** in `tests/test_column_diffusion.py`

```python
def _columns():
    rng = np.random.default_rng(3)
    for _ in range(200):
        n = int(rng.integers(1, 40))
        yield (rng.normal(280.0, 8.0, n), rng.uniform(50.0, 900.0, n),
               10.0 ** rng.uniform(-5.0, 2.0, n - 1), 10.0 ** rng.uniform(1.5, 4.5),
               rng.normal(0.0, 0.2), rng.choice([0.0, 0.01, 0.1]), 300.0)


def test_equals_climt_fv():
    fv = pytest.importorskip("climt_fv")
    if not hasattr(fv, "column_diffusion"):
        pytest.skip("climt-fv is older than column_diffusion")
    for c, mass, conductance, dt, flux, exchange, target in _columns():
        faces = np.zeros(len(c) + 1)
        faces[0] = flux
        expected, _ = fv.column_diffusion(c, mass, conductance, faces, dt, first=(exchange, target))
        np.testing.assert_allclose(
            diffuse_column(c, mass, conductance, dt, flux, exchange, target), expected, rtol=1e-12)


def test_content_changes_by_what_enters():
    for c, mass, conductance, dt, flux, exchange, target in _columns():
        new = diffuse_column(c, mass, conductance, dt, flux, exchange, target)
        entered = dt * (flux + exchange * (target - new[0]))
        assert np.sum(mass * (new - c)) == pytest.approx(entered, abs=1e-11 * np.sum(mass * c))


def test_inputs_are_not_changed():
    c, mass, conductance = np.array([300.0, 290.0]), np.array([500.0, 400.0]), np.array([0.1])
    before = [a.copy() for a in (c, mass, conductance)]
    diffuse_column(c, mass, conductance, 600.0, 0.1, 0.05, 301.0)
    for a, b in zip((c, mass, conductance), before):
        np.testing.assert_array_equal(a, b)
```

- [ ] **Step 3: Run them.** Expected: `ModuleNotFoundError` for `climt._core.column_diffusion`.
- [ ] **Step 4: Write `diffuse_column`,** use it in both kernels as in the table, and delete `_diffuse_profile`.
- [ ] **Step 5: Move the old tests.** Those of `_diffuse_profile` in `test_simple_boundary_layer.py` go where `test_column_diffusion.py` covers them (no-flux, prescribed source, no mutation); the analytic two-layer case moves there, rewritten for `diffuse_column`. The other two files call `diffuse_column` through the table. Keep the unyt test of `SimpleBoundaryLayer`, and correct the name in its message.
- [ ] **Step 6: Compare with Step 1's file.** Expected: within the global bound; each kernel at most 1.1 times its old time for 1 column, best of 5.
- [ ] **Step 7: Run** `tests/test_column_diffusion.py`, `test_simple_boundary_layer.py`, `test_stable_boundary_layer.py`, `test_louis_diffusivity.py`, `test_air_response.py`, `test_boundary_layer_tracers.py`, `test_conservation.py` and `test_components.py -k BoundaryLayer`. Expected: all pass, no cache changed.
- [ ] **Step 8: Commit** `refactor(boundary-layer): one numba column step, the twin of climt_fv.column_diffusion`.

---

### Task 4: `SimplePhysics` uses the same step

**Files:**
- Modify: `climt/_components/simple_physics/kernel.py`
- Test: `tests/test_simple_physics_port.py` (as it is), `benchmarks/results/simple_physics_port.txt`

**Interfaces:**
- Consumes: `diffuse_column` of Task 3.

In this kernel index 0 is the top. The surface fluxes are applied before the diffusion, so `flux`, `exchange` and `target` are all 0. `mass = pdel / g`, and `conductance[k] = g * K[k + 1] * rho * rho / (pmid[k + 1] - pmid[k])`, with `km` for the winds and `ke` for potential temperature and vapour.

- [ ] **Step 1: Save the reference.** On the commit before this task, write the outputs of `simple_physics_kernel` for every case in the fixture file of `test_simple_physics_port.py` to a file outside the repository.
- [ ] **Step 2: Replace the four solves.** Delete the work rows `_CA`, `_CC`, `_CAM`, `_CCM` and renumber the rest and `_NWORK`.
- [ ] **Step 3: Compare with Step 1's file.** Expected: within the global bound.
- [ ] **Step 4: Run** `tests/test_simple_physics_port.py`, `test_per_column_parameters.py`, `test_reed_jablonowski_drag.py`, `test_condensible_components.py` and `test_components.py -k SimplePhysics`. Expected: all pass, no cache changed.
- [ ] **Step 5: Time it.** `NUMBA_NUM_THREADS=1 $PY benchmarks/benchmark_simple_physics_port.py` on the old and the new commit, one after the other. Expected: the kernel takes at most 1.1 times as long. Commit the new results file; if the ratio is larger, stop and report.
- [ ] **Step 6: Commit** `refactor(simple-physics): diffuse with the shared column step`.

---

### Task 5: The JAX path of `StableBoundaryLayer` calls climt-fv

**Files:**
- Modify: `climt/_components/stable_boundary_layer/kernels_jax.py`, `HISTORY.rst`, the docs page of `StableBoundaryLayer`
- Test: `tests/test_stable_boundary_layer.py`

**Interfaces:**
- Consumes: `require_column_diffusion` of Task 2, and the table of Task 3 (the same `mass`, `conductance`, `flux`, `exchange` and `target`, on `(nlev, ncol)`).

- [ ] **Step 1: Write the failing test,** marked `jax`: with `monkeypatch.setattr("climt_fv.column_diffusion", counted)`, where `counted` counts its calls and passes them on, one call of the component on JAX arrays makes four calls (temperature, vapour, two winds), and five with `report_air_response=True`. Import `column_diffusion` when the kernel runs, not at the top of the module.
- [ ] **Step 2: Replace `diffuse_profile_jax`** and delete it.
- [ ] **Step 3: Check the path without climt-fv.** Test: with `monkeypatch.setitem(sys.modules, "climt_fv", None)`, `StableBoundaryLayer` still steps a NumPy state, and a JAX state raises `ImportError` matching `StableBoundaryLayer needs climt_fv.column_diffusion`.
- [ ] **Step 4: Run** the `jax` tests of `test_stable_boundary_layer.py`, `test_louis_diffusivity.py`, `test_jax_differentiation.py`, `test_jax_isolation.py` and the JAX column and GCM tests (`git grep -l "StableBoundaryLayer" tests | xargs grep -l jax`). Expected: all pass. The comparison with the numba kernel stays the oracle.
- [ ] **Step 5: Commit** `refactor(stable-boundary-layer): the JAX path mixes with climt_fv.column_diffusion`. The message says that a long JAX run will not repeat an earlier one bit for bit, because round-off grows in a chaotic model. The frozen AMIP is safe at its tag.

---

### Task 6: The rule, and a test that keeps it

**Files:**
- Modify: `AGENTS.md` ("One implementation per formula"), the docstring of `climt/_core/tridiagonal.py`
- Test: `tests/test_column_diffusion.py`

- [ ] **Step 1: Write the test**

```python
def test_no_component_builds_its_own_diffusion_matrix():
    """Column diffusion is climt_fv.column_diffusion or its twin diffuse_column."""
    root = pathlib.Path(climt.__file__).parent / "_components"
    allowed = {"sea_ice_itd/mechanics.py"}      # ridging, not diffusion
    users = {str(path.relative_to(root)) for path in root.rglob("*.py")
             if "solve_tridiagonal" in path.read_text(encoding="utf-8")}
    assert users == allowed
```

- [ ] **Step 2: Run it.** Expected: it passes, since Tasks 2 to 5 removed the others. Check that it can fail: it must fail on `origin/post-v1` as it was before Task 2.
- [ ] **Step 3: Change `AGENTS.md`.** The line on tridiagonal solves becomes: "column diffusion: `climt_fv.column_diffusion` for whole arrays (NumPy and JAX), and its numba twin `diffuse_column` (`climt/_core/column_diffusion.py`) inside column kernels; snow and ice still use `climt/_core/snow_ice_column.py`". A second line: "other tridiagonal systems: `solve_tridiagonal` (`climt/_core/tridiagonal.py`) and its JAX twin". `tridiagonal.py` stays: `diffuse_column`, the interpolation, the snow and ice columns and the sea-ice mechanics use it. Its docstring no longer tells diffusion components to call it directly.
- [ ] **Step 4: Run the full suite,** split into five processes, without `tests/test_hd209458b_reproduction.py`. Compare the failures with `origin/post-v1` and report any that are new.
- [ ] **Step 5: Commit** `docs: column diffusion comes from climt-fv; a test keeps it so`.

---

## Not in this plan

`SeaIce` and `LandIce`. Their results change (skin temperature by about 1 K after a day of 50 W m⁻² into layers of 0.1 m), so they need a decision on the layout of the nodes and a measurement on Earth, in a plan of their own.
