# Review: JAX `build_column_model` and `build_gcm`

Reviewed 20 Dec 2026 by Claude (Opus 5.5). Covers Gemini's work on
`feature/jax-build` (8144062b..64cd3a4e), checked against the design
`docs/superpowers/specs/2026-12-20-jax-builders-design.md`, the plan
`2026-12-20-jax-builders.md` and the ledger in
`.superpowers/sdd/2026-12-20-jax-builders/`. Gemini's earlier whole-branch
review and its fix wave (64cd3a4e) are taken as read.

**Size.** The branch shows +11k lines against its merge base, but that count
includes the JAX ports branch it was built on, which is already in develop.
The commits unique to this branch add about 8.5k lines:

| Part | Lines added |
|---|---|
| Core builders | 3.3k |
| Tests | 3.1k |
| Specs, plans, user guide | 1.2k |
| Example driver and benchmarks | 0.65k |
| Component changes | 0.2k |

The largest single file is `surface_coupling.py` (1,031 lines). It is a second
implementation of the coupler (item 5).

**Verdict.** The column builder is sound. The wrapper translation, the
Adams–Bashforth ramp, the periodic components under `lax.cond`, the surface
window and the parameter plumbing all do what the design says, and the
column runs about 6–12 times faster than the numba builder. **Hold the merge**
on items 1–4:
- the GCM's pure function ignores its `state` argument for the dynamics;
- the column demo used for the docs, the benchmark table and the gradient
  check is the configuration develop has just shown to be unstable;
- the full suite has never finished on this branch;
- the GCM depends on `gfs_dynamical_core` commits that are not published.

I did not run tests: the Titan GCM demo is using about 4.5 cores. Everything
below comes from reading the code and the ledger.

## Must fix before merge

### 1. `JaxGCM.run_function(state, params)` runs the dynamics from the build-time state

The GFS prognostic fields (u, v, T, p_s, tracers) live only in
`carry["spec_state"]`. `gfs_step` reads the grid `air_temperature`,
`surface_air_pressure` and `tracers` only to convert the physics tendencies
to a virtual-temperature tendency (`pure_step._build_physics_tendencies`).
With `carry=None`, `run_fn` uses `initial_carry()`, which holds
`self._initial_spec_state`, the spectral state computed once in `build_jax_gcm`.

So `f = gcm.run_function(...)` followed by `f(gcm.state, p)` after any
`gcm.run(...)` gives two inconsistent states. The physics sees today's
state. The dynamics restarts from day 0 and overwrites the grid u, v, T, p_s
and q after the first step. The result is silently wrong. Also,
`jax.grad` with respect to the state's winds or temperature never reaches the
dynamics.

`gcm.run()` passes `self._carry`, so the demo is not affected. But the
design's headline API is "a pure `f(state, params)`", and this is the call a
calibration script would make.

Fix: when `carry` is None, build `spec_state` from the given `state` (export a
`grid_to_spectral` helper from `pure_step`; `gfs_setup` already does this
internally). If GFS's time scheme keeps two time levels in the spectral state,
so that a rebuild cannot continue a run exactly, require `carry` in
`JaxGCM.run_function` and expose it as `gcm.carry`. Add a test: one call of
`f(gcm.state, p, gcm.carry)` after a run equals one more `gcm.run` step.

### 2. The column demo puts `HuangCondensation` and `StableBoundaryLayer` inside Adams–Bashforth

`tests/column_demo_cases.py::demo_components` and the user-guide example
(`docs/user-guide/compiled_models_jax.qmd`, lines 49–62) both pass
`TimeDifferencingWrapper(HuangCondensation())` and
`TimeDifferencingWrapper(StableBoundaryLayer())` in `tendency_components`.
fdaecf21 (on develop, and the merge base of this branch) showed that this
grows a 2-Δt mode in the lowest levels: TRAPPIST-1e reached q = −2 g/kg on
day 32 at dt = 15 min. The column steppers must step themselves after the
Adams–Bashforth step.

`examples/aquaplanet/run.py::_make_jax_model` does unwrap them into
`steppers=`, so the 200-day column runs are fine. But these all used the
unstable configuration:
- the benchmark table in the plan log (5.65×, 11.9×, 5.92×);
- the 71-parameter gradient check;
- the CORK drift table;
- every JAX-vs-numba parity test.

They pass only because 300–720 steps at 10 min is too short to see the
mode.

Fix: move the two Steppers to `steppers=` in `demo_components` and in the
docs example. Rerun the benchmark and the gradient check, and update the plan
log. The wrapper rule itself (a time-differenced Stepper's tendency enters
the Adams–Bashforth history, as in sympl) is a correct translation and can
stay. The docs should say not to use it in a column, and why.

### 3. The full suite has never finished on this branch, and the branch no longer merges cleanly

The full-suite run during the GCM task was cancelled at 63 %. It showed
9 failures, which were never identified. The known baseline is 5 failed and
3 errors (`task-9-report.md`, "Full Test Suite"). It was not rerun after
that. Meanwhile develop gained ocean-ladder (6cde2144), and
`git merge-tree develop feature/jax-build` reports conflicts.

Fix: merge develop into the branch, then run the AGENTS.md suite command once
the demo has finished. Compare its failures with develop's.

### 4. The GCM depends on unpublished `gfs_dynamical_core` commits

`gcm_jax.py` imports `gfs_dynamical_core.jax.pure_step`, which exists only on
the local `feature/pure-step` branch (d61b174..d79523c, version 0.3.6). That
branch has not been pushed or tagged, and climt pins no
`gfs_dynamical_core` version. `tests/test_build_gcm_jax.py` imports
`gfs_dynamical_core.component_jax` at module top, before
`pytest.importorskip("jax")`. So anywhere without the local checkout,
collection fails instead of skipping.

Fix:
- push and tag `feature/pure-step`. This is waiting on your confirmation,
  according to the plan log.
- set climt's minimum `gfs_dynamical_core` version, through the tagged
  GitHub commit, as the design says.
- `importorskip` both `jax` and `gfs_dynamical_core.jax.pure_step` before
  any other import in the test module.

## Should fix

### 5. `RawSurface` is a second coupler

`surface_coupling.py` re-implements `_MultiSurface` and `CoupledSurface` on raw
arrays. It is the third copy of the layer closure (its comment: "mirroring
`_MultiSurface._closure` and `coupled_surface._layer_closure`"). It reaches into
private attributes: `surface._entries`, `_weights`, `_area_dims`,
`model._params` and `model._ocean_grid`. It also hard-codes CodronOcean's
closure fields (`sea_water_density`, `mixed_layer_depth`, `deep_layer_depth`).
`test_raw_surface_matches_coupled_surface` guards parity today, but every
future change to the coupler must now be made twice. That is the shortcut
AGENTS.md asks us not to leave for a later refactor.

Recommendation: open an issue to make `_MultiSurface.__call__` run through
`RawSurface` with `xp=np`, so that one coupler serves sympl and both builders.
Until then, name the parity test in both docstrings.

Smaller points in the same file:
- `RawSurface.build` calls `entry.model._ocean_grid(...)` on the user's model
  at build time, a side effect on an object the builder was only given.
- `carry["step_offset"]` is maintained but never read (`boundary()` uses
  `step_index`). Remove it.
- `_build_static_coord_inputs` in `column_model_jax.py` switches on
  `hasattr(component, "_ocean_grid")`: a CodronOcean special case in the
  generic builder. Give components a declared hook for host-side
  coordinates.

### 6. Parameters mix tunables with per-component copies of physical constants

`EmanuelConvectionPython.jax_parameters()` returns every float field of
`EmanuelParams`, including CPD and RD. The ledger's gradient check covers 71
parameters per planet, and CPD and RD are named among them. A gradient with
respect to `params["EmanuelConvectionPython"]["CPD"]` changes Emanuel's
c_p alone, which has no physical meaning. In a calibration it would give
the optimiser a knob that breaks "one value per constant".

Recommendation: split `model.params` into tunable parameters and constants
(for example `model.params` and `model.constants`), or leave constants out
unless asked for. A gradient with respect to a constant should then change it
for every component at once.

(Correction, same day: an earlier version of this item called
`SimCloud._NUMBER_FIELDS` a second list. It is the only one:
`SimCloudNumbers` is built from it in `simcloud/kernels_jax.py`.)

### 7. The column's pure function restarts the run's memory without saying so

`JaxColumnModel.run_function(state, params)` with `carry=None` does three
things the docs don't mention:
- it restarts Adams–Bashforth at order 1;
- it reruns every periodic component on its first step;
- it restarts the surface window at the build-time phase. The state carries
  no time, and `first_boundary_step` comes from the build-time `t0`. After a
  spin-up that is not a whole number of coupling intervals, the slab steps
  out of phase with the clock.

For a short-window gradient on a frozen state this is acceptable, but
document it, and make the carry public (`model.carry`) so that a continuation
does not have to read `model._carry`.

### 8. The GCM builder copies code from the column builder

- `_collect_gcm_raw` is `_collect_initial_raw` apart from the extraction of
  the GFS fields. Give `_collect_initial_raw` an `extra_names` argument and
  delete the copy.
- `JaxGCM.run_function`, `run`, `to_state` and the constructor's carry setup
  repeat `JaxColumnModel`'s line for line (about 150 lines). Only `_step`
  and `initial_carry` differ. Put the shared part in one base class.

### 9. `UpdateFrequencyWrapper` around a Stepper is accepted

On the steps it skips, the cached outputs are written back, which resets the
state to its value at the last update step. sympl does the same, so the
result matches the reference, but nobody wants it. Refuse it in `translate`
by name.

## Nits

- `_wrap_jax_trace_error` turns any exception into "failed under JAX tracing".
  A bug in a kernel will then look like missing JAX support. Wrap only the
  tracer errors, and let the rest propagate.
- The numba `surface=` docstring says the surface is called "before time
  advances". The sympl loop calls it after. The two agree because
  `boundary()` uses the end-of-step time, so say that.

## Checked and fine

- **Wrapper translation** (`schedule.py`):
  - an interval that is not a whole number of steps is refused, with the
    durations in the message;
  - bad nestings, `ScalingWrapper`, and a wrapper of the wrong kind for its
    group are refused by name;
  - labels are unique across the groups and the surface.
- **Adams–Bashforth:** the history shifts correctly. The order ramps through
  `lax.switch` on the history length, with sympl's weights (23/12, −4/3, 5/12
  at order 3).
- **Periodic components and the surface:**
  - both branch on the step counter, which is the same in every column, so
    `vmap` over parameters keeps the `cond` a real branch;
  - the window count is at least 1 at every boundary.
- **GCM:**
  - fields owned by GFS are refused as diagnostics, and pressures are
    refused as tendencies;
  - tendency unit plans use `tendency_units`;
  - tendencies of fields GFS does not step are applied with forward Euler;
  - the one-step test against sympl matches 53 of 55 fields to 1e-10, and the
    two shortwave heating fields to 1e-9 absolute.
- **CORK drift:** it does not grow over 300 steps (Earth 3.2e-10 → 5.0e-10).
- **Import isolation:** `import climt` stays free of JAX. Both builders are
  imported lazily.
- **Still open, as the design allows:** the statistical check of the GCM
  against the numba CORK runs. It waits for the numba reference files
  (`debug_data/aquaplanet/{planet}_gcm_cork.nc`).
