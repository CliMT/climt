# JAX `build_column_model` and `build_gcm` Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `build_column_model(..., backend="jax")` and `build_gcm(..., backend="jax")` compile the three-planet slab demo's component list (wrappers and `CoupledSurface` included) into one pure JAX run function whose component parameters are inputs.

**Architecture:** The numba builder first learns the demo's wrappers and a raw-array surface coupler. Both are written once with an array-module argument (`xp`), so the JAX builder reuses them under `lax.scan` and `lax.cond`. Parameters come from a per-component `jax_parameters()` method that returns the fields its JAX kernel already traces. `build_gcm` puts the same physics step in front of a pure GFS step factored out of `gfs_dynamical_core`.

**Tech Stack:** Python 3.11, NumPy, numba, JAX (x64), sympl, climt, gfs_dynamical_core.

**Spec:** `docs/superpowers/specs/2026-12-20-jax-builders-design.md` (this branch).

## Global Constraints

- Branch `feature/jax-build`, worktree `.worktrees/jax-build` (based on `feature/jax-three-planet`). Never push, merge into another branch, or tag without asking Joy.
- Environment: `PYTHONPATH=$PWD conda run -n climt-dev python ...` (conda run prints nothing until the command exits).
- Never run `tests/test_hd209458b_reproduction.py`; pass `--ignore=tests/test_hd209458b_reproduction.py` to every full-suite run. Known environmental failures on this branch: `tests/cork_table_builder/test_kappa_sampling.py` (3), `tests/test_cork_linepyline_validation.py` (1), `tests/test_pure_wheel_build.py` (1 failed, 3 errors).
- `import climt` stays free of JAX (`tests/test_jax_isolation.py`); the JAX builder is imported lazily when `backend="jax"` is passed.
- 64-bit only (`require_x64`).
- The numba numbers do not change; the numba builder's existing tests pass unchanged.
- Read AGENTS.md before adding names, constants or components. Physical constants are read with `get_constant` when a component is built.
- Anything the JAX path cannot do exactly raises `CompileError` naming the component and what it lacks.
- flake8: `--max-line-length 150 --ignore E226,W504,W605,E203,W503,E704,E241` on new and touched files.
- Commit messages end with the session's attribution lines.

## Review Focus

- **`run` called twice:** two `model.run(n)` calls equal one `model.run(2n)` call: the radiation update phase, the Adams–Bashforth history and the surface's partial sums carry over. Test in Task 6.
- **A start time between coupling boundaries** (state time 00:20 with a 1-hour surface): the first surface step comes at 01:00 with the mean of the calls it has, exactly as `CoupledSurface`. Test in Task 3 (numba) and Task 6 (JAX).
- **A `params` dict with a wrong label, a missing field or an extra field:** `ValueError` naming the label and the field, not a JAX tracing error. Test in Task 6.
- **`jax.vmap` over a batch of parameter sets:** equals the separate runs, and the radiation still runs only on its update steps (count the calls with a host callback or compare wall time). Test in Task 7.
- **An `outputs` name nothing reads or writes:** `CompileError` naming it before tracing. Test in Task 6.

---

### Task 1: Compiled components run on NumPy or JAX arrays

**Files:**
- Modify: `climt/_core/compile.py` (`_InputPlan.apply`, `_OutputPlan.apply`, `CompiledComponent.__call__`)
- Test: `tests/test_compile_component_jax.py` (new)

**Interfaces:**
- Produces: `CompiledComponent.__call__(raw, timestep=None, time=None, xp=np)`; `_InputPlan.apply(array, xp=np)`, `_OutputPlan.apply(array, xp=np)`. With `xp=jax.numpy` the plans use `xp.asarray`, `xp.broadcast_to` and array methods only, and never copy to NumPy.

- [ ] **Step 1: Write the failing tests**

```python
def test_compiled_huang_condensation_runs_on_jax_arrays_under_jit():
    # compile_component(HuangCondensation(), state) on an Earth column (tests/jax_cases.planet_column);
    # raw = {k: jnp.asarray(v)}; out = jax.jit(lambda r: c(r, timestep=600.0, xp=jnp))(raw)
    # every returned array is a jax.Array, and equals c(raw_numpy, timestep=600.0) to rtol 1e-12

def test_numpy_call_unchanged():
    # c(raw_numpy, timestep=600.0) returns np.ndarray, and the plans still copy (mutating the
    # returned input view does not change raw) -- the existing tests/test_compile*.py pass
```

- [ ] **Step 2: Run to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q tests/test_compile_component_jax.py`
Expected: FAIL (`TracerArrayConversionError` or unexpected keyword `xp`).

- [ ] **Step 3: Implement.** With `xp` not NumPy, `fresh`/copy logic is unnecessary (JAX arrays are immutable): skip `np.array(..., order="C")`.

- [ ] **Step 4: Run the new tests and `tests/test_compile*.py tests/test_column_model*.py`.** Expected: PASS.

- [ ] **Step 5: Commit.**

---

### Task 2: The numba builder accepts the demo's wrappers

**Files:**
- Create: `climt/_core/schedule.py`
- Modify: `climt/_core/column_model.py` (`build_column_model`, `ColumnModel.step`)
- Test: `tests/test_column_model_wrappers.py` (new), `tests/column_demo_cases.py` (new helper)

**Interfaces:**
- Produces in `schedule.py`:
  - `ScheduledComponent` (dataclass): `compiled: CompiledComponent`, `kind: str` (`"diagnostic"`, `"tendency"`, `"stepper"`), `every: int` (1 = every step), `time_differenced: bool`, `label: str`, `component` (the innermost wrapped component).
  - `translate(components, kind_group: str, state: dict, timestep_seconds: float) -> list[ScheduledComponent]`. `UpdateFrequencyWrapper(c, interval)` gives `every = interval / timestep` (must be a whole number, else `CompileError` naming the component, interval and timestep). `TimeDifferencingWrapper(stepper)` gives a tendency entry whose call returns `(output − input) / dt` for each stepper output, plus the stepper's diagnostics. `DiagnosticAsTendency(d)` gives a tendency entry with no tendencies. Wrappers nest; each layer is translated in order. `ScalingWrapper` and any other wrapper raise `CompileError` naming it.
  - `labels(components) -> list[str]`: class name of the innermost component, `_2`, `_3`, … for repeats in list order.
  - `call_scheduled(entry, raw, dt, xp=np) -> (first, second)`: one call with the time-differencing applied.
- Produces in `column_model.py`: `ColumnModel.step` runs an entry when `self.step_index % entry.every == 0` (step index counted from the model's start), else reuses the entry's last outputs. `ColumnModel.step_index: int`.
- Produces in `tests/column_demo_cases.py`: `demo_components(planet: str, cork: bool = True) -> dict` (keyword arguments for `build_column_model`: `tendency_components` as in the spec's call, CORK tables from `tests/jax_cases.CORK_TABLES`); `demo_state(planet: str, components: dict, nz: int = 25) -> dict` (a 1×1 column under `jax_cases.planet(planet)`, all `area_type` "sea", zenith 60°, factor 0.5, surface temperature 290 K for Earth and TRAPPIST-1e and 92 K for Titan); `sympl_loop(state, components, timestep, n_steps, surface=None) -> dict` (the reference: `AdamsBashforth(*tendency_components)`, steppers, then `surface(state)` after each step, as `examples/simcloud_test/amip_runs.py` does).

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("planet", PLANETS)
def test_wrapped_demo_column_matches_the_sympl_loop(planet):
    # 300 steps of 10 min, no surface: build_column_model(state, timestep=10 min, **demo_components(planet))
    # every state field equals sympl_loop(...)'s to rtol 1e-10, atol 1e-12

def test_update_frequency_runs_every_k_steps():
    # a counting TendencyComponent wrapped in UpdateFrequencyWrapper(c, 1 h), timestep 10 min, 13 steps:
    # it is called on steps 0, 6, 12 (3 calls)

def test_time_differencing_enters_the_adams_bashforth_history():
    # TimeDifferencingWrapper(HuangCondensation()) in tendency_components gives the same state after
    # 5 steps as the sympl loop with the same wrapper (rtol 1e-12), and differs from passing
    # HuangCondensation() in steppers

def test_interval_not_a_whole_number_of_steps_is_refused():
    with pytest.raises(CompileError, match="UpdateFrequencyWrapper.*45 min"):
        build_column_model(state, timestep=timedelta(minutes=45),
                           tendency_components=[UpdateFrequencyWrapper(c, timedelta(hours=1))])

def test_scaling_wrapper_is_refused(): ...  # CompileError naming ScalingWrapper
```

- [ ] **Step 2: Run to verify they fail.** Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q tests/test_column_model_wrappers.py`. Expected: FAIL (wrappers refused by `compile_component`).

- [ ] **Step 3: Implement `schedule.py` and use it in `build_column_model`.** `compile_component` keeps refusing wrappers; only `translate` unwraps them.

- [ ] **Step 4: Run the new tests and every existing `tests/test_column_model*.py`.** Expected: PASS, existing tests unchanged.

- [ ] **Step 5: Commit.**

---

### Task 3: A raw-array surface coupler, and `surface=` in the numba builder

**Files:**
- Create: `climt/_core/surface_coupling.py`
- Modify: `climt/_core/column_model.py`
- Test: `tests/test_surface_coupling_raw.py` (new)

**Interfaces:**
- Consumes: Task 1's `xp` calls; `climt/_components/surfaces.py` (`_MultiSurface`) as the reference.
- Produces:
  - `RawSurface.build(surface: _MultiSurface, state: dict, timestep_seconds: float, xp=np) -> RawSurface`. Calls `surface.prime(state)` on a copy of the example state. Supported: exactly one `Surface`, `fluxes="state"`, an `interval`, a mask covering every cell, `prescribed` allowed. Anything else raises `CompileError` naming it (several surfaces, `over=`, `fluxes="bulk"` or `"model"`, `interval=None`, a partial mask, an interval that is not a whole number of steps).
  - `RawSurface.initial_carry() -> dict` (forcing sums, count, step offset to the next boundary).
  - `RawSurface.update(raw: dict, carry: dict, step_index, xp=np) -> (writes: dict, carry: dict)`. One atmospheric step's worth of `_MultiSurface.__call__`: recompute `surface_specific_humidity` (compiled `SurfaceSpecificHumidity`), read the state fluxes, add them to the sums; on a boundary (a multiple of the interval after midnight; first boundary computed from the start time at build) step the compiled surface model once over `interval` on the mean forcing, `prescribed` fields at the middle of the interval, every other input as it is now; write its outputs, diagnostics, `interface_residual` and the closure (`last_closure` as a field named `surface_energy_closure_<surface name>`; check AGENTS.md naming and the registry first). Between boundaries `writes` holds the last values, as `_MultiSurface` does.
  - With `xp=np`, `update` uses Python `if` on the boundary; with `xp=jnp`, the caller wraps the step in `lax.cond` (Task 6), so `update` exposes `boundary(step_index) -> bool-like` and `step(raw, carry) -> (writes, carry)` separately.
  - `build_column_model(..., surface=None)`: the model calls `RawSurface.update` after the steppers and the prescribed reset, before time advances (the spec's order).

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("planet", PLANETS)
def test_raw_surface_matches_coupled_surface(planet):
    # demo state; CoupledSurface([Surface(CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
    #   convective_adjustment=False, minimum_temperature=floor), where="sea", fluxes="state",
    #   interval=timedelta(hours=1))]); 20 calls at 10 min with fluxes perturbed per call:
    # every field RawSurface writes equals what CoupledSurface returns, call by call, rtol 1e-12

def test_start_between_boundaries_steps_a_partial_first_window():
    # state time 00:20, interval 1 h, 10-min steps: first surface step on the call landing on 01:00,
    # with the mean of 4 calls, equal to CoupledSurface's (rtol 1e-12)

@pytest.mark.parametrize("planet", PLANETS)
def test_numba_column_with_surface_matches_the_sympl_loop(planet):
    # 300 steps, demo components + surface: build_column_model vs sympl_loop(..., surface=...), rtol 1e-10

@pytest.mark.parametrize("bad", ["two surfaces", "bulk", "model", "no interval", "partial mask", "over"])
def test_unsupported_surfaces_are_refused(bad): ...  # CompileError naming what it found
```

- [ ] **Step 2: Run to verify they fail.** Expected: FAIL (module not found).

- [ ] **Step 3: Implement**, mirroring `_MultiSurface.__call__`, `_window`, `_accumulate`, `_model_view`, `_fed`, `_prescribed`, `_step`, `_closure`, `_merge_fields` and `_merge_fluxes` (`climt/_components/surfaces.py:767-1404`) for the supported case only. Call the surface model through `compile_component` with `timestep = interval`, not through `_ColumnRunner`; check against `_ColumnRunner`'s result in the first test.

- [ ] **Step 4: Run the new tests and `tests/test_coupled_surface*.py tests/test_surfaces*.py`.** Expected: PASS.

- [ ] **Step 5: Commit.**

---

### Task 4: `SurfaceSpecificHumidity` on JAX

**Files:**
- Modify: `climt/_components/surface_specific_humidity.py`
- Test: `tests/test_surface_specific_humidity_jax.py` (new)

**Interfaces:**
- Produces: `SurfaceSpecificHumidity.array_call` switches to a JAX path when any input is a JAX array (`is_jax_array`, `require_x64`), following the active condensible exactly as the NumPy path does.

- [ ] **Step 1: Failing tests:** for each planet (`jax_cases.planet`), the JAX output equals NumPy's to rtol 1e-12; `jax.jit` gives the same; `jax.grad` of the sum with respect to `surface_temperature` matches a central difference to rtol 1e-6; `tests/test_jax_isolation.py` still passes.
- [ ] **Step 2: Run, see them fail.**
- [ ] **Step 3: Implement** (reuse the condensible saturation functions the Huang JAX kernel uses, `climt/_components/simcloud/condensation_jax.py`).
- [ ] **Step 4: Run the new tests and `tests/test_surface_specific_humidity*.py`.** Expected: PASS.
- [ ] **Step 5: Commit.**

---

### Task 5: Components expose their JAX parameters

**Files:**
- Modify: `climt/_components/emanuel/pure_python_v3.py`, `climt/_components/simcloud/condensation.py`, `climt/_components/simcloud/component.py`, `climt/_components/codron_ocean/component.py`, `climt/_components/stable_boundary_layer/component.py`
- Test: `tests/test_jax_parameters.py` (new)

**Interfaces:**
- Produces, on `EmanuelConvectionPython`, `HuangCondensation`, `SimCloud`, `CodronOcean`, `StableBoundaryLayer`:
  - `jax_parameters(self) -> dict[str, float]`: the fields of the component's parameter tuple that its JAX kernel takes as traced values, with their current values. `SimCloud`: `SimCloudNumbers._fields`. `CodronOcean`: `OceanParameters` fields not in `OceanSwitches`. `HuangCondensation`: float fields of `CondensationParams` (not `is_water`). Emanuel: the `EmanuelParams` fields the kernel traces (not its integer fields). `StableBoundaryLayer`: its float parameter fields.
  - `with_jax_parameters(self, values: dict) -> same type`: a shallow copy whose parameter tuple has those fields replaced (values may be JAX tracers). Unknown names raise `ValueError` naming the class, the name and the declared names.
- `StableBoundaryLayer`: `_params` becomes an attribute, a `StableBoundaryLayerParams` built in `__init__` (constants read with `get_constant` then); its call sites (`component.py:337, 376`) read the attribute.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("cls", [EmanuelConvectionPython, HuangCondensation, SimCloud, CodronOcean, StableBoundaryLayer])
def test_jax_parameters_round_trip(cls):
    # c = cls(<demo settings>); p = c.jax_parameters(); all values are floats;
    # c.with_jax_parameters(p) gives the same NumPy outputs as c on an Earth column (rtol 0)

@pytest.mark.parametrize("cls", ...)  # same five
def test_each_jax_parameter_is_differentiable(cls):
    # for every name in jax_parameters(): jax.grad of the sum of one JAX call's outputs with respect
    # to that parameter (through with_jax_parameters) is finite, and matches a central difference
    # (relative step 1e-6) to rtol 1e-4, or both are 0 to atol 1e-12

def test_unknown_parameter_is_refused():
    with pytest.raises(ValueError, match="HuangCondensation.*nonsense"):
        HuangCondensation().with_jax_parameters({"nonsense": 1.0})

def test_stable_boundary_layer_numbers_unchanged():
    # its existing tests/test_stable_boundary_layer*.py pass unchanged
```

- [ ] **Step 2: Run, see them fail.**
- [ ] **Step 3: Implement.** If a field the kernel was expected to trace is used in Python control flow, leave it out of `jax_parameters()` and record a Ruling naming the field.
- [ ] **Step 4: Run the new tests and the five components' existing test files.** Expected: PASS.
- [ ] **Step 5: Commit.**

---

### Task 6: The JAX column builder

**Files:**
- Create: `climt/_core/column_model_jax.py`
- Modify: `climt/_core/column_model.py` (`build_column_model(..., backend="numba")` dispatches)
- Test: `tests/test_column_model_jax.py` (new)

**Interfaces:**
- Consumes: Tasks 1–5 (`translate`, `labels`, `call_scheduled`, `RawSurface`, `jax_parameters`, `with_jax_parameters`).
- Produces:
  - `build_column_model(state, *, timestep, tendency_components=(), diagnostic_components=(), steppers=(), time_stepping="adams_bashforth", order=3, prescribed=(), scenarios=None, threads=None, surface=None, backend="numba")`. `backend="jax"` imports `column_model_jax` lazily and returns a `JaxColumnModel`. `scenarios` with `backend="jax"` raises `CompileError` saying ensembles are `jax.vmap` over `params`. `threads` is ignored under JAX.
  - `JaxColumnModel` attributes: `state` (dict of JAX arrays, canonical form), `specs`, `time`, `step_index`, `params` (`{label: {field: float}}` from `jax_parameters()`; components without the method contribute nothing).
  - `JaxColumnModel.run_function(n_steps: int, outputs: Sequence[str], output_every: int = 1) -> Callable[[dict, dict, dict], tuple[dict, dict, dict]]`: a jitted pure `f(state, params, carry) -> (state, carry, record)`. `carry` holds `step_index`, the Adams–Bashforth history, each periodic entry's last outputs and the surface carry. `record[name]` is stacked over `n_steps // output_every` samples.
  - `JaxColumnModel.initial_carry() -> dict`.
  - `JaxColumnModel.run(n_steps, params=None, outputs=None, output_every=1) -> RunResult`: calls `run_function`, advances `state`, `time`, `step_index` and the stored carry; `outputs` is required (else `ValueError`). `RunResult.to_xarray()` and `to_state()` as in the numba model.
  - The step: the spec's order (diagnostics; tendencies, each periodic one under `lax.cond(step_index % every == 0, call, reuse)`; Adams–Bashforth with history in the carry; steppers; prescribed reset; surface accumulate and `lax.cond(boundary, step, keep)`; `step_index + 1`). Components are called through `with_jax_parameters(params[label])` copies made inside the traced function. No `time` is passed to components.
  - `params` validation before tracing: a missing label or field, or an extra one, raises `ValueError` naming the label and field.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("planet", PLANETS)
def test_jax_column_matches_numba_without_cork(planet):
    # demo_components(planet, cork=False) + surface, 300 steps of 10 min, same call with backend="numba" and "jax":
    # every state field agrees to rtol 1e-10, atol 1e-12

@pytest.mark.parametrize("planet", PLANETS)
def test_jax_column_matches_numba_with_cork(planet):
    # demo_components(planet) + surface, 300 steps: every field agrees to rtol 1e-5. Also record the max relative
    # difference after 100, 200 and 300 steps; if it grows by more than 10x from 100 to 300, fail with the three
    # numbers (report, do not loosen)

def test_two_runs_equal_one():
    # m1.run(150) twice and m2.run(300) give identical states (rtol 0) and identical records

def test_start_between_surface_boundaries():  # state time 00:20; first surface step at 01:00, as the numba model

def test_params_validation():
    # model.run(10, params={**p, "Nope": {}}) -> ValueError naming "Nope";
    # missing field and extra field -> ValueError naming label and field

def test_outputs_required_and_checked():
    # run(10) without outputs -> ValueError; outputs=["not_a_field"] -> CompileError naming it

def test_scenarios_refused_under_jax(): ...  # CompileError mentioning vmap

def test_import_climt_stays_jax_free(): ...  # extend tests/test_jax_isolation.py: build with backend="numba" imports no jax
```

- [ ] **Step 2: Run, see them fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run the new tests, Tasks 2–5's tests and `tests/test_jax_isolation.py`.** Expected: PASS.
- [ ] **Step 5: Commit.**

---

### Task 7: Short-window gradients, ensembles, costs and the user guide

**Files:**
- Create: `tests/test_column_model_jax_gradients.py`, `benchmarks/jax_column_build.py`, `docs/user-guide/compiled_models_jax.qmd`
- Modify: `docs/_quarto.yml` (add the page), `HISTORY.rst`
- Results: `benchmarks/results/jax_column_build.json`

**Interfaces:**
- Consumes: Task 6's `JaxColumnModel`.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.slow
@pytest.mark.parametrize("planet", PLANETS)
def test_five_day_gradient_matches_finite_differences(planet):
    # f = model.run_function(720, outputs=["surface_temperature"], output_every=6) on the demo column + surface;
    # loss(p) = mean of the recorded surface_temperature; g = jax.grad(loss)(model.params)
    # for every (label, field): central difference with relative step 1e-6 agrees with g to rtol 1e-4,
    # or both are 0 to atol 1e-12 (qcl_val under clear-sky CORK)

def test_vmap_over_parameters_equals_separate_runs():
    # three Emanuel parameter sets stacked; jax.vmap(f, in_axes=(None, 0, None)) equals three separate calls
    # (rtol 1e-12); the radiation entries run only on update steps (count with jax.debug.callback)
```

- [ ] **Step 2: Run, see them fail or pass.** If they pass at once, the builder already supports them; record that in the ledger and go on.
- [ ] **Step 3: `benchmarks/jax_column_build.py`** writes, per planet: compile seconds of `run_function` for 144 steps (1 day), compile and run seconds of one gradient over 720 steps, run ms per step of the JAX and the numba column, machine and versions (the fields `benchmarks/scm_build.py` records). If compiling the gradient takes more than 15 minutes, stop and report the numbers before working around it.
- [ ] **Step 4: Run the benchmark; commit its JSON.**
- [ ] **Step 5: User-guide page** `compiled_models_jax.qmd`: the call (`backend="jax"`), which wrappers and which surface are supported and what is refused, `params` and `run_function` with a gradient example, `vmap` for ensembles, the 64-bit requirement, and the measured compile and run times from the JSON. HISTORY line. Render it with `quarto render docs/user-guide/compiled_models_jax.qmd` from `docs/` (render only, never publish).
- [ ] **Step 6: Commit.**

---

### Task 8: A pure GFS step in `gfs_dynamical_core`

**Files (repository `~/github/gfs_dynamical_core`, in a new worktree on branch `feature/pure-step`; that checkout has uncommitted changes in `examples/mjo_quadrupole_steady_state.py` and `setup.py` that are not yours: do not touch them):**
- Create: `gfs_dynamical_core/jax/pure_step.py`
- Modify: `gfs_dynamical_core/component_jax.py` (`GFSDynamicsJAX.array_call` uses the new functions)
- Test: `tests/test_jax_pure_step.py` (new)

**Interfaces:**
- Produces:
  - `GFSSetup` (NamedTuple of the configs `array_call` builds on first use: `dyn_config`, `trans_config`, `stepper_config`, `phis_grads`, `latitudes`, `gauss_weights`, `pdryini`, `fvirt`, `zero_negative_moisture`, tracer names).
  - `gfs_setup(grid: dict[str, np.ndarray], timestep_seconds: float, options: dict) -> tuple[GFSSetup, SpectralState]`: everything `array_call` does on its first call (grid fields in the component's input units and dims; tracer 0 is `specific_humidity`).
  - `gfs_step(spec_state, grid: dict, tendencies: dict, setup: GFSSetup) -> tuple[SpectralState, dict]`: one call's worth of `array_call` after setup, pure and jittable: the virtual-temperature tendency conversion (`component_jax.py:425-470`), `advance_with_tendencies`, the transform to grid and the moisture correction. `tendencies` keys are the state names (`eastward_wind`, `northward_wind`, `air_temperature`, `surface_air_pressure`, tracer names) in the component's units per second; missing keys are zero.

- [ ] **Step 1: Failing test:** three calls of `GFSDynamicsJAX` on a Held–Suarez state with fixed tendencies equal `gfs_setup` + three `jax.jit(gfs_step)` calls to rtol 1e-12; the repository's existing JAX tests pass.
- [ ] **Step 2: Run, see it fail.**
- [ ] **Step 3: Implement**; `array_call` keeps its behaviour by calling the two functions.
- [ ] **Step 4: Run the repository's test suite.** Expected: PASS, no change in the existing tests.
- [ ] **Step 5: Commit on `feature/pure-step`, bump the version (patch), then stop and ask Joy** whether to push the branch and tag it. climt-dev uses the local checkout (`pip install -e`), so Task 9 can proceed on the local commit while waiting; record the commit hash in this plan's Log.

---

### Task 9: `build_gcm`

**Files:**
- Create: `climt/_core/gcm_jax.py`
- Modify: `climt/__init__.py` (export `build_gcm` without importing JAX), `docs/user-guide/compiled_models_jax.qmd` (a GCM section), `HISTORY.rst`
- Test: `tests/test_build_gcm_jax.py` (new)

**Interfaces:**
- Consumes: Task 6's step machinery (diagnostics, tendencies with periodic entries, parameters, surface) and Task 8's `gfs_setup`, `gfs_step`.
- Produces:
  - `build_gcm(state, *, timestep, tendency_components=(), diagnostic_components=(), surface=None, dycore=None, backend="jax") -> JaxGCM`. `dycore` is a dict of `GFSDynamicsJAX` keyword arguments (for example `number_of_damped_levels`). Steppers are refused (`CompileError`: wrap them in `TimeDifferencingWrapper`). Any `backend` other than `"jax"` raises `CompileError` (a numba `build_gcm` is a non-goal).
  - `JaxGCM` has the same `params`, `state`, `time`, `step_index`, `initial_carry`, `run_function`, `run` and `RunResult` as `JaxColumnModel`. Its carry also holds the spectral state. One step: diagnostics and tendencies on the grid state (periodic entries under `lax.cond`), `gfs_step` with the summed tendencies, write the new grid fields, the surface (accumulate, `lax.cond` step), `step_index + 1`.

- [ ] **Step 1: Write the failing tests**

```python
def test_one_gcm_step_matches_one_sympl_step():
    # Earth, T24 grid (get_grid(nx=80, ny=40, nz=25)), demo tendency_components (CORK, wrappers) without surface;
    # build_gcm one step vs GFSDynamicsJAX(physics) one sympl call: every grid field to rtol 1e-10

@pytest.mark.parametrize("planet", PLANETS)
def test_one_day_with_the_slab_is_finite(planet):
    # demo components + surface, 30-min steps, 48 steps: every field finite; surface_temperature >= the floor

def test_steppers_refused(): ...
def test_numba_backend_refused(): ...
```

- [ ] **Step 2: Run, see them fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run the new tests and Tasks 6–7's tests.** Expected: PASS.
- [ ] **Step 5: GCM section of the user-guide page; HISTORY line; full suite** (`--ignore=tests/test_hd209458b_reproduction.py`): no failures beyond the known ones in Global Constraints. Commit.

---

### Task 10: The three-planet demo through the JAX builders

Gated: start only when `feature/aquaplanet-suite` has its Tasks 4–5 (the planet table and driver) committed. Check its `git log`; if they are not there, stop and report.

**Files:**
- Merge: `feature/aquaplanet-suite` into this branch
- Modify: `examples/aquaplanet/run.py` (a `--backend {numba,jax}` flag; `jax` requires `--radiation cork` and uses `build_column_model(..., backend="jax")` for `--mode column` and `build_gcm` for `--mode gcm`, with `make_physics` and `make_surface` unchanged), `examples/aquaplanet/README.md`
- Test: `tests/test_aquaplanet_example.py`

- [ ] **Step 1: Merge** `feature/aquaplanet-suite` (`git merge --no-ff`); resolve `HISTORY.rst` and `docs/_quarto.yml` by keeping both sides; run that branch's `tests/test_aquaplanet_example.py`.
- [ ] **Step 2: Failing tests:** `--backend jax --radiation socrates` raises `ValueError` naming CORK; for each planet, a 1-day JAX column run and a 1-day JAX GCM run write their netCDFs (`{planet}_{mode}_cork_jax.nc`) with finite fields; the JAX column's last-day mean surface temperature equals the numba CORK column's to 1e-5 relative.
- [ ] **Step 3: Implement; run the tests.** Expected: PASS.
- [ ] **Step 4: README section**: the flag, what it requires, and the cost table from Task 7. Commit.

---

### Task 11: Statistical check of the JAX GCM against the numba CORK GCM

Gated: start only when the numba CORK GCM runs of the three-planet plan's Task 9 exist in `debug_data/aquaplanet/` (`{planet}_gcm_cork.nc`). If they do not, stop and report.

- [ ] **Step 1:** Run the JAX GCM for each planet with the same time step and length (`run_all.sh`'s settings), writing `{planet}_gcm_cork_jax.nc`.
- [ ] **Step 2:** `scripts/experiments/jax_vs_numba_gcm.py`: for each planet, the global-mean temperature profile and surface temperature over the last 10 % of both runs, their differences, and the run-to-run spread of the numba run's last-10 % daily means. Write the table to the Log below.
- [ ] **Step 3: Stop and give Joy the table.** Tolerances are set with Joy from it (spec); do not pass or fail it yourself.

---

## Log

### Task 8 — `gfs_dynamical_core` (`feature/pure-step`)

Worktree: `/Users/joymonteiro/github/gfs_dynamical_core/.worktrees/pure-step`, branch `feature/pure-step` (base `68db8a8`). Pending Joy's confirmation before push/tag.

| Commit | Summary |
|---|---|
| `d61b174` | Add pure-step JAX entry points (`GFSSetup`, `gfs_setup`, `gfs_step`) |
| `fece38c` | Bump `gfs_dynamical_core` version to `0.3.6` |
| `bb48000` | Fix round 1: unit conversion in `get_tracer_input_properties` and `KeyError` on unknown tracer tendencies |
| `9db010f` | Fix `air_pressure_on_interface_levels` orientation (`_real(pd.pk)`, bottom-to-top) and wire `number_of_damped_levels` + `damping_timescale` through `gfs_setup` & `GFSDynamicsJAX.__init__` |
| `fd9e2f1` | Check `_gfs_input_properties` and `tracer_props` (concrete dims) before `self.input_properties` when transposing tendencies in `GFSDynamicsJAX.array_call` |
| `d79523c` | Pass `_gfs_output_properties` and `_gfs_input_properties` to `restore_data_arrays_with_properties` in `GFSDynamicsJAX.__call__` to prevent physics alias (`p_int`) and wildcard-dim collisions |

### Task 7 — Apples-to-Apples Column Benchmark (`benchmarks/results/jax_column_build.json`)

Measured at commit `37b86d56` on Darwin arm64 (11 cores), Python 3.11.18, JAX 0.10.1 (CPU), jaxlib 0.10.1, numba 0.68.1 (`threads=1`, `dt=10 min`, `forward_steps=144`, `gradient_steps=720`, `outputs=["surface_temperature"]`, `output_every=6`, `numba_warmup_steps=12`, `numba_run_steps=144`).

| Planet | `f1` compile (s) | `f1` run (s) | `f144` compile (s) | `f144` run (s) | `grad720` compile (s) | `grad720` run (s) | JAX (ms/step) | numba (ms/step) | Speedup (numba/JAX) |
|---|---|---|---|---|---|---|---|---|---|
| `earth` | 1.836 | 0.000589 | 1.811 | 0.020305 | 19.131 | 0.813077 | 0.1410 | 0.7963 | 5.65x |
| `trappist1e` | 1.303 | 0.000572 | 1.613 | 0.018101 | 16.381 | 0.682129 | 0.1257 | 1.4953 | 11.90x |
| `titan` | 1.559 | 0.000495 | 1.513 | 0.016763 | 16.218 | 0.491220 | 0.1164 | 0.6896 | 5.92x |

### Task 6 — CORK 100 / 200 / 300-Step Drift (JAX vs numba reference)

Max relative differences across 100, 200, and 300 steps:

| Planet | 100 steps | 200 steps | 300 steps | 300/100 ratio |
|---|---|---|---|---|
| `earth` | `3.184e-10` | `2.623e-10` | `4.980e-10` | 1.56x |
| `trappist1e` | `3.695e-11` | `2.007e-11` | `1.876e-11` | 0.51x |
| `titan` | `1.524e-10` | `1.524e-10` | `1.524e-10` | 1.00x |

### Controller Rulings

- **Cross-task interface (`schedule.py` labels):** `labels(components)` assigns unique labels (`ClassName`, `ClassName_2`, ...) across all groups and surface together to prevent parameter-key collisions in `model.params`.
- **Cross-task interface (`RawSurface` step timing & closure):** `boundary(step_index)` matches end-of-step time `t0 + (step_index + 1) * dt` (matching `CoupledSurface._window`); `test_raw_surface_matches_coupled_surface` compares closure against `coupled_surface.last_closure`.
- **Cross-task interface (`JaxColumnModel` API):** `model.run(...)` returns `RunResult` and `model.to_state()` returns sympl state (matching numba `ColumnModel`); `run_function` accepts `(state, params, carry=None)` so both 2-arg and 3-arg `jax.vmap(f, in_axes=(None, 0, None))` work.
- **Cross-task interface (`gfs_dynamical_core` worktree):** Task 8 used `~/github/gfs_dynamical_core/.worktrees/pure-step` without touching dirty files in the main checkout; push/tag deferred pending Joy's confirmation.
- **Task 2 (`test_column_model.py` & invalid wrappers):** Replaced the obsolete `UpdateFrequencyWrapper` refusal test with `sympl.ScalingWrapper`; `translate` refuses `TimeDifferencingWrapper(UpdateFrequencyWrapper(...))`, nested `UpdateFrequencyWrapper`, and mismatched inner kinds.
- **Task 2 (`demo_state` T/q profiles):** Initialized realistic planet T/q profiles (Earth/TRAPPIST-1e and Titan) so all three planets stay within CORK table bounds and exercise moist physics/convection over 300–720 steps.
- **Task 6 (`SimCloud` Titan, `trappist1e` `cork=False`):** Kept the `simcloud/kernels_jax.py` fix for `is_water=False` (Rankine–Kirchhoff saturation); accepted `dt=5 min` for `trappist1e` `cork=False` (300 steps) because `dt=10 min` without radiation blows up in the numba reference itself at step 37.
- **Task 7 (5-day gradient FD check):** Accepted `jax.jvp` (`rtol=1e-8`) + float64 rounding floor `10*eps*|loss0|/(2*h)` + `rel_step=1e-7` fallback for the 25 rounding-limited (0.4–5.4 ULP of ~290 K) and 2 branch-crossing (`CPD`, `RD`) parameters; all 71/71 parameters per planet verified exact against `jax.jvp` (`2.9e-14..4.0e-10`).
- **Task 9 pre-check / Task 8 upstream fixes:** Fixed inverted `air_pressure_on_interface_levels` (`_real(pd.pk)` bottom-to-top); wired `number_of_damped_levels` and `damping_timescale` through `gfs_setup`/`GFSDynamicsJAX.__init__`; enforced `n_lon == 2 * n_lat - 1` for native s2fft GL grids; kept `steppers=()` in `build_gcm` signature and refused non-empty values with `CompileError`.
- **Task 9 (`test_one_gcm_step_matches_one_sympl_step`):** Asserted 53/55 fields to `rtol=1e-10` and allowed `atol=1e-9` for the two CORK SW heating diagnostics (`air_temperature_tendency_from_shortwave`, `air_temperature_tendency_from_shortwave_per_band`; measured diff `2.8e-10`, matching `test_column_model_jax.py`).
- **Demo run length (Joy):** Adjusted from ~30 days to **200 days** to demonstrate stability; Giri will run full production integrations.
- **Final whole-branch review fix wave:** Fixed Titan `_romps_lcl` 200 K floor in `simcloud/kernels_jax.py` (using `200.0 if c.is_water else 1.0`) with stratocumulus inversion parity test; restored `sympl` backend in `test_build_gcm_jax.py`; removed obsolete `SimCloud` JAX refusal note in `HISTORY.rst`; made `test_simcloud_jax_follows_methane` unconditional; populated this `## Log`; chunked `examples/aquaplanet/run.py` JAX daily runs into hourly `OCEAN_INTERVAL` windows (24x peak buffer reduction).

### Task 11 — Gate Status

- Blocked on missing numba reference files: `{planet}_gcm_cork.nc` are absent in `debug_data/aquaplanet/`.
- 200-day JAX column stability runs completed in 24 s total; 200-day JAX GCM stability runs are queued next.
