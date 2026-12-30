# JAX `build_column_model` and `build_gcm`: design

Date: 2026-12-20. Paper task issues: climt-paper-tasks #62 (JAX
`build_column_model`) and #63 (JAX `build_gcm` and the three-planet slab demo).
Branch `feature/jax-build` (worktree `.worktrees/jax-build`), based on
`feature/jax-three-planet`, which has the JAX kernels this design compiles.

## Intent

Today only individual kernels run on JAX. The paper's claims about portability
and calibration need a whole model to run on JAX and be differentiable,
built from the same component list as the NumPy and numba model. Two builders
do that:

- **A JAX `build_column_model`**: the call the numba builder takes today, now
  returning a model whose step is one compiled, pure JAX function.
- **A JAX `build_gcm`**: the same physics on a full grid, handed to the JAX GFS
  dynamical core. The three-planet slab demo (Earth, Titan, TRAPPIST-1e) runs
  through it.

The first use is forward runs: portability, and speed on CPU and later GPU.
Gradients come next, and only over **short windows**: one step to a few days,
with respect to component parameters. That is the shape of the paper's
calibrations: a fast map from parameters to a target on a frozen state (see the
concept note, climt-paper-tasks #57). The builders must make those gradients
possible from the start, without rebuilding anything later.

## Goals

1. `build_column_model(..., backend="jax")` takes the same arguments as the
   numba builder and returns a model whose run is a pure function of
   `(state, params)`.
2. **The builder extracts parameters** (Joy, 20 Dec): you pass components, as
   before. The builder takes their parameters out and makes them inputs to the
   compiled function, so `jax.grad` with respect to any of them works without
   rebuilding.
3. Both builders accept the three-planet demo's component list as written,
   sympl wrappers included, plus the slab through a `surface=CoupledSurface(...)`
   keyword.
4. The numba builder learns the same wrappers and the same `surface` keyword,
   so the two builders take identical calls. The numba builder then becomes the
   round-off reference for the JAX column.
5. `build_gcm(..., backend="jax")` runs the three-planet demo (CORK, clear sky)
   on the JAX GFS core.
6. A demonstration that short-window gradients work: on the JAX column of each
   planet, the gradient of a 5-day mean quantity (surface temperature, say)
   with respect to every extracted parameter, checked against finite
   differences.

## Non-goals

- Gradients through long runs (checkpointing a year-long scan, gradients of
  climate statistics). Short windows only.
- A numba `build_gcm` (decided earlier: sympl's overhead in a GCM is small next
  to the kernels and the dynamical core).
- SOCRATES on JAX; cloud optics for CORK. The JAX demo is clear-sky CORK.
- GPU tuning and float32. CPU and 64-bit are enough for this work.
- `sympl.ScalingWrapper`, and components that use tracers, inside the column
  builder. Both are refused by name.
- `Scenarios` under JAX in the first version. An ensemble over parameters is
  `jax.vmap` over `params`. `scenarios=` with `backend="jax"` raises
  `CompileError` naming this limit. (My call: it keeps the first version
  small, and `vmap` covers the use.)
- Giving the CORK components a parameter tuple. They have none today, so
  they contribute no parameters until someone adds one.
- Surface configurations other than the demo's (see "The surface"). They are
  refused by name.

## Anti-goals

- **A JAX run that differs silently from the numba one.** Anything the JAX path
  cannot do exactly must raise `CompileError` naming the component and what it
  lacks. This is the same rule as the JAX ports design.
- A second parameter list per component. Each JAX kernel already splits its
  parameters into a traced part and a static part. The builder uses that split
  and declares nothing new.

## Constraints

- `import climt` stays free of JAX (`tests/test_jax_isolation.py`). The JAX
  builder is imported lazily when `backend="jax"` is passed.
- 64-bit only (`require_x64`).
- The numba numbers do not change. The numba builder's existing tests pass
  unchanged. The new wrapper and surface support is additive.
- Never run `tests/test_hd209458b_reproduction.py`.
- The JAX kernels are used as they are on `feature/jax-three-planet`. Each
  `array_call` switches to JAX when handed JAX arrays.

## Approaches

### How periodic work (hourly radiation, the hourly slab) runs inside one compiled run

- **A. One scan over steps, periodic work done conditionally (chosen by
  Joy).** Each step is one call of a pure step function inside `lax.scan`.
  A component wrapped in `UpdateFrequencyWrapper(c, interval)` runs under
  `lax.cond(step % k == 0, ...)`, and its last outputs are held in the scan
  carry. The surface forcing is summed in the carry, and the slab steps under
  a `lax.cond` at the end of each coupling interval. Any interval that is a
  whole number of steps works, and each component can have its own. Each
  wrapper translates on its own. The step counter is the same in every
  column, so `vmap` over parameters keeps the branches real: the radiation is
  still skipped on most steps.
- **B. Nested scans, one per coupling interval.** An outer scan over hours
  computes the radiation once and steps the slab once. An inner scan covers
  the hour's steps. About as fast, and it gives a natural place to save memory
  for gradients. But every interval must nest inside the others, so adding a
  periodic component means restructuring the loops. Rejected.
- **Stepping the slab every atmospheric step.** Dropped. It changes the
  physics, so the result could never match the numba reference.

### How parameters become inputs

- **Extract each component's parameters, split as its JAX kernel already
  splits them (chosen; Joy: "parameters extracted out and made as inputs").**
  The JAX kernels already separate traced numbers from static settings:
  `SimCloudNumbers` and `SimCloudConstants` (`simcloud/kernels_jax.py`), the
  `OceanSwitches` in `CodronOcean`'s parameters (`codron_ocean/kernels_jax.py`),
  and Emanuel's `static_argnums` (`emanuel/kernel_jax.py`). The traced part
  becomes the builder's parameters. Nothing new is declared.
- A new per-component list of differentiable parameters, or reuse of
  `per_column_parameters`. Rejected: the first is a second list. The second
  is declared only by Emanuel and SimplePhysics, so Huang, Codron, SimCloud and
  the boundary layer would contribute nothing.

## Design

### The call

```python
model = climt.build_column_model(
    state, timestep=timedelta(minutes=10),
    tendency_components=[
        UpdateFrequencyWrapper(CorkShortwaveRadiation(optics="correlated_k", table=...), timedelta(hours=1)),
        UpdateFrequencyWrapper(CorkLongwaveRadiation(optics="correlated_k", table=...), timedelta(hours=1)),
        TimeDifferencingWrapper(HuangCondensation()),
        EmanuelConvectionPython(),
        DiagnosticAsTendency(SimCloud(use_omega=False)),
        TimeDifferencingWrapper(StableBoundaryLayer()),
    ],
    surface=CoupledSurface([Surface(CodronOcean(...), where="sea", fluxes="state",
                                    interval=timedelta(hours=1))]),
    backend="jax")

params = model.params                      # {label: {field: value}}, the constructors' values
final, record = model.run(n_steps, params=params, outputs=[...], output_every=6)
f = model.run_function(n_steps, outputs=[...], output_every=6)   # pure: f(state, params)
jax.grad(lambda p: loss(f(model.state, p)))(params)
```

- `backend` is `"numba"` (default, today's builder) or `"jax"`. (My call: one
  function with a keyword keeps "the same call" literal for the paper's code
  listing.)
- `model.run(...)` behaves as the numba model's does (advances `model.state`
  and `model.time`, returns the recorded outputs), so existing driver code
  works. `model.run_function(...)` returns the pure, jit-compiled function for
  `grad`, `vmap` and repeated calls.
- `model.to_state()` and `RunResult.to_xarray()` work as in the numba model.

### Parameters

- **What a parameter is:** a field of a component's parameter tuple that its
  JAX kernel takes as a traced value. Fields the kernel keeps static (Python
  control flow, hashable settings, and the physical constants SimCloud keeps
  static) stay compiled in. The kernels already make this split. Each demo
  component exposes it through one method, `jax_parameters()`, which returns
  the traced fields as a dict of floats. The builder calls it at build time.
  The method uses the kernel's own split, so it adds no second list.
- **Which components contribute:**
  - Emanuel: its traced `EmanuelParams` fields.
  - `HuangCondensation`: the traced `CondensationParams` fields.
  - `SimCloud`: `SimCloudNumbers`, `qcl_val` among them. Under clear-sky CORK
    nothing reads the in-cloud condensate, so the gradient with respect to
    `qcl_val` is zero in this demo. It is non-zero once clouds reach the
    radiation.
  - `CodronOcean`: `OceanParameters` without its `OceanSwitches`.
  - `StableBoundaryLayer`: see the refactor below.
- **`StableBoundaryLayer` needs a small refactor.** Its `_params` is a
  method that reads sympl's constants on every call. It becomes a tuple built
  at construction, as `HuangCondensation` and Emanuel already do. AGENTS.md
  asks for this ("read it with `get_constant` when the component is built").
  It changes nothing unless someone calls `set_constant` after building the
  component, and then it behaves like the other components. Its numba numbers
  do not change, and its existing tests prove that.
- **Keys:** `model.params` is keyed by a label per component: the class name
  of the component, unwrapped through any wrapper, with `_2`, `_3`, … for
  repeats in list order.
- **How they reach the kernel:** at trace time the builder calls each
  component through a shallow copy whose parameters hold the traced values.
  This is the copy-and-replace idea of `with_parameters`, but not that
  function: it accepts only `per_column_parameters`. A field the kernel cannot
  trace raises `CompileError` naming the component and the field.
- **Physical constants:** where a kernel traces one (L_v in
  `CondensationParams`, say), it comes along as an input. Its default is still
  read from sympl at construction, so the configuration rule is unchanged.
  Where a kernel keeps one static (SimCloud), it stays compiled in.

### Wrappers

Read from the component list, each translated on its own:

| In the list | What the builder does |
|---|---|
| `UpdateFrequencyWrapper(c, interval)` | `interval / timestep` must be a whole number k, else `CompileError`. `c` runs when `step % k == 0`, the step counted from the model's start: sympl's rule (first call, then every interval) for a run that starts at step 0. Between updates its tendencies and diagnostics are held in the carry. |
| `TimeDifferencingWrapper(s)` (s a Stepper) | A tendency component returning `(output − input) / dt` for each output, plus s's diagnostics. Its tendency enters the Adams–Bashforth history, as in sympl. It is not moved into the steppers group: that would change the numbers. |
| `DiagnosticAsTendency(d)` | A tendency component with no tendencies and d's diagnostics. |
| `ScalingWrapper`, anything else | `CompileError` naming it. |

Wrappers may nest (an `UpdateFrequencyWrapper` around a
`TimeDifferencingWrapper`). Each layer is translated in order.

### The surface

`surface=CoupledSurface([...])` is the list form (`_MultiSurface`,
`climt/_components/surfaces.py`). The builder supports **the demo's case
only**:
- one `Surface`, with `fluxes="state"` and an `interval`;
- `prescribed` fields allowed.

Anything else raises `CompileError` naming what it found: several surfaces,
`over=`, bulk or model fluxes, an interval that is not a whole number of steps.

What the builder reproduces, with `CoupledSurface`'s own rules:

- **Priming:** the builder calls `prime(state)` on the example state at build
  time, so the caller does not.
- **Surface humidity:** every call, `_MultiSurface` recomputes
  `surface_specific_humidity` with `SurfaceSpecificHumidity`, which the
  stable boundary layer's bulk fluxes read. `SurfaceSpecificHumidity` has no
  JAX path, so it gets one, following the condensible as the numba path does.
  This is a small port, added to this work.
- **The forcing:** the forcing it averages
  (`SurfaceForcingAccumulator.mean_units`) is summed in the carry.
- **The step:** at each coupling boundary (a multiple of the interval after
  midnight), the surface component (`CodronOcean`, through `_ColumnRunner` in
  the numba path) takes one step of length `interval` on the mean forcing,
  with each `prescribed` field at the middle of the interval and every other
  input as it is now.
- **What it writes:** its outputs, its diagnostics and `interface_residual`
  are written to the state. The per-surface `last_closure` becomes an output
  field.
- **A partial first interval:** a run that starts between boundaries steps its
  first interval with the mean of what it has, as `CoupledSurface` does.

The numba `CoupledSurface` is the reference, and its tests' cases are the JAX
surface's tests.

### Order within a step

The numba builder's order, with the surface added at the end:

1. diagnostic components;
2. tendency components (periodic ones under their `cond`), then Adams–Bashforth
   of order 1 to 4, history in the carry, lower order on the first steps;
3. steppers, in order;
4. prescribed quantities reset;
5. the surface: accumulate, and step at a boundary;
6. time advances.

This matches the three-planet driver's loop: step the physics, write the
diagnostics, advance the time, then call the surface.

### Outputs

`run` records the named `outputs` every `output_every` steps as stacked arrays.
`outputs` is required with `backend="jax"`, because recording the whole state
every step of a long scan costs memory.

### `build_gcm`

```python
gcm = climt.build_gcm(state, timestep=..., tendency_components=[...],
                      diagnostic_components=[...], surface=CoupledSurface(...),
                      dycore=dict(number_of_damped_levels=3, ...), backend="jax")
```

- The physics is the column builder's step function, minus its time stepping,
  run on the whole grid. The kernels are vectorised over columns.
- The dynamics is `gfs_dynamical_core.jax.stepper.advance_with_tendencies`
  inside the same `lax.scan`. The physics tendencies become its
  `PhysicsTendencies` (u, v, virtual temperature with the moisture
  correction, tracers), converted exactly as `GFSDynamicsJAX.array_call` does
  today. That conversion is factored into a pure helper in
  `gfs_dynamical_core`, as its SPPT design already plans. That change lands in
  the `gfs_dynamical_core` repository. climt depends on it through a tagged
  GitHub commit, installed from the local checkout in climt-dev. A PyPI
  release is not a prerequisite, because the trusted-publisher setup still
  blocks PyPI publishing.
- Steppers are refused in `build_gcm`. Wrap them in `TimeDifferencingWrapper`,
  as the numba GCM demo does with `GFSDynamicalCore`.
- `backend="jax"` is the only backend. A numba `build_gcm` is a non-goal.

### Correctness

- **JAX column against the numba column**, with the identical call, on each
  planet's demo column, in two tiers:
  - **The builder's logic.** The demo column with the two CORK components
    left out, so that every kernel's JAX path matches numba to round-off.
    Every state field must agree to rtol 1e-10 after 300 steps: at least two
    radiation-interval updates (of the remaining periodic components) and two
    surface steps. This is the main test. It isolates the builder's scheduling,
    time stepping, surface coupling and parameter handling from kernel
    differences.
  - **The whole demo column**, CORK included. The CORK JAX kernels match numba
    to rtol 1e-6 per call on the planets' tables (`tests/test_cork_jax_planets.py`,
    `tests/test_cork_sw_jax.py`), so after 300 steps every field must agree to
    rtol 1e-5. If the difference grows step by step instead of staying near
    the per-call level, report it rather than loosening the bound.
- **The numba column against the sympl loop** with the same components: rtol
  1e-10, so the numba builder's new wrapper and surface support is correct.
- **One `build_gcm` step against one sympl step** of `GFSDynamicsJAX` with the
  same physics, to rtol 1e-10. Over longer GCM runs, round-off agreement with
  the numba GCM (Fortran GFS, chaotic) is not expected. The check is
  statistical, against the numba CORK runs of the three-planet plan's Task 9
  (on `feature/aquaplanet-suite`): global-mean temperature profile and
  surface temperature over the last 10 % of the run. `build_gcm` is not gated
  on those runs. Its statistical check is a separate last task, done once they
  exist, with tolerances set with Joy then.
- **Gradients:** for each extracted parameter, a central finite difference of
  the 5-day quantity agrees with `jax.grad` to rtol 1e-4. Where both are zero
  to round-off (`qcl_val` under clear-sky CORK), the test checks that both
  are zero instead.
- **Refusals:** a test per `CompileError` above.

### Cost to measure and report

Compile time of the forward column step, of `run_function` for one day, and of
one gradient; run time per step against the numba builder. The November design
measured 834 s to compile `jax.grad` through Emanuel alone. If compile times
make the short-window gradient impractical, report it before working around it.

## Left to the builder

- Module layout (for example `climt/_core/column_model_jax.py`,
  `climt/_core/gcm_jax.py`), and how the step function is assembled from
  `compile_component`'s plans.
- How the carry is structured (a dict of arrays is fine).
- The parameter labels' exact format, within the rule above.
- The 5-day quantity used in the gradient demonstration.
- Whether `TimeDifferencingWrapper` support in the numba builder reuses the JAX
  translation table or its own code.
