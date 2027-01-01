# climt: SPPT, box means and batched GCM runs — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Give climt's JAX GCM what ensembles of an aquaplanet need: reproducible SPPT noise, box means, 2 m temperature and humidity, and many members per call.

**Architecture:** SPPT is a keyword of `build_gcm`, like `surface=` and `dycore=`, and acts on the summed physics tendencies just before `gfs_step`. A wrapper would not do: it sees one component at a time, and one pattern must multiply the sum. Its pattern and key live in the model carry. Batching is `jax.vmap` over the existing pure run function, with one step counter shared by all members.

**Tech Stack:** climt `post-v1`, JAX (64-bit), `gfs_dynamical_core` 0.3.9 (from its `develop` branch until it is on PyPI), pytest.

**Spec:** the goal above. SecondBEST's water budget and the radiation sensitivity get their own plan.

## Global Constraints

- Branch from `origin/post-v1`; the pull request targets `post-v1`. Never `develop`. Ask the maintainer before merging.
- Follow climt's `AGENTS.md` (names, constants, one implementation per formula, docs with each change).
- `import climt` must not import JAX.
- Noise depends only on the key and the model time, never on the step counter or on the batch.
- With `stochastic=None`, results are bit-for-bit those of today.
- Tests use a 31 × 16 grid, 10 levels, `dt` = 30 min, and carry `@pytest.mark.jax`. No long run without the maintainer's agreement.

## Review Focus

- A run restarted from a checkpoint in the middle of a day: must equal the uninterrupted run (Task 2).
- Humidity near zero with a strong drying tendency and a large positive pattern: must not go negative because of SPPT (Task 2).
- A box across the date line, `lon=(350, 10)`: must be the 20° box, not the other 340° (Task 3).
- A checkpoint written without SPPT, restored into a model with it: must be refused with a message that says so (Task 2).
- Members whose clocks differ in one batch: each must get its own sunlight and noise (Task 5).

## Files

| File | Responsibility |
|---|---|
| `climt/_core/sppt.py` (new) | `SPPT` settings; no JAX |
| `climt/_core/sppt_jax.py` (new) | the pattern and its effect on tendencies |
| `climt/_core/gcm_jax.py` | carry the pattern, call it in `_step` |
| `climt/_core/column_model_jax.py` | `ensemble_run_function` on `_JaxScanModel` |
| `climt/_core/initialization.py` | register the two new diagnostics |
| `climt/io/steps.py`, `climt/io/__init__.py` | `BoxMean` |
| `examples/aquaplanet/run.py` | 2 m diagnostics and SPPT options |
| `benchmarks/jax_ensemble.py` (new) | cost per member |

---

### Task 1: The SPPT pattern

**Files:** Create `climt/_core/sppt.py`, `climt/_core/sppt_jax.py`. Modify `climt/__init__.py` (export `SPPT`). Test: `tests/test_sppt_jax.py`.

**Interfaces — Produces:**

```python
@dataclass(frozen=True)
class SPPT:                                    # climt.SPPT
    standard_deviation: float = 0.5
    decorrelation_time: timedelta = timedelta(hours=6)
    correlation_length_m: float = 500e3
    seed: int = 0
    surface_taper: tuple = (0.95, 0.85)        # p/ps where the factor is 0, then 1
    stratosphere_taper: tuple = (0.05, 0.10)

# sppt_jax.py; trans_config is the dycore's TransformConfig
def forcing_std(config, trans_config, dt) -> Array                      # (L,)
def initial_pattern(config, key, trans_config, dt) -> Array             # complex (L, 2L-1)
def next_pattern(pattern, config, key, time_seconds, trans_config, dt) -> Array
def pattern_on_grid(pattern, trans_config) -> Array                     # (lat, lon)
def vertical_taper(config, p_over_ps) -> Array                          # (mid_levels,)
```

Port the pattern from `gfs_dynamical_core/examples/stochastic_sppt/sppt.py`, with one change. The prototype's amplitude drifts with resolution because it sums over wavenumbers that the truncation removes, and because its constant was fitted at one grid. Use, for n = 1 … T (`trans_config.truncation`) and 0 elsewhere:

```
shape_n  = exp(-(length / radius)² n(n+1) / 4)
φ        = exp(-dt / decorrelation_time)
std_n    = σ · sqrt(1 - φ²) · sqrt(4π / Σ_n 2(2n+1) shape_n²) · shape_n
```

`enforce_triangular_truncation` imposes a real field, which drops the imaginary part of m = 0. So the m = 0 noise is multiplied by √2: then each of the 2n+1 coefficients has the variance 2, and σ is the standard deviation at every latitude. (Corrected after the review: the plan first had the weight 4n+1 and no √2, which is right in the global mean but gives 0.41 instead of 0.5 at 87 degrees.)

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("L", [16, 32, 48])
def test_pattern_has_the_requested_standard_deviation(L):
    # 200 independent initial patterns, Gauss-weighted area mean of r**2
    assert area_mean_variance(L, sigma=0.5, n=200) == pytest.approx(0.25, rel=0.03)

def test_stepping_keeps_variance_and_decorrelates():
    # 200 patterns, 12 steps of 30 min = 6 h
    assert variance_after == pytest.approx(0.25, rel=0.05)
    assert correlation_with_start == pytest.approx(np.exp(-1), abs=0.05)

def test_noise_depends_on_time_and_key_only():
    a = next_pattern(p, cfg, key, 7200.0, tc, 1800.0)
    assert_array_equal(a, next_pattern(p, cfg, key, 7200.0, tc, 1800.0))
    assert not np.array_equal(a, next_pattern(p, cfg, key, 9000.0, tc, 1800.0))
    assert not np.array_equal(a, next_pattern(p, cfg, other_key, 7200.0, tc, 1800.0))

def test_taper():
    assert_allclose(vertical_taper(SPPT(), [1.0, 0.95, 0.85, 0.5, 0.1, 0.05, 0.01]),
                    [0, 0, 1, 1, 1, 0, 0], atol=1e-12)

def test_settings_are_checked():
    for bad in (dict(standard_deviation=-1), dict(correlation_length_m=0),
                dict(decorrelation_time=timedelta(0))):
        with pytest.raises(ValueError): SPPT(**bad)
```

- [ ] **Step 2:** Run `pytest tests/test_sppt_jax.py -v`. Expected: import error.
- [ ] **Step 3: Implement.** The step's key is `jax.random.fold_in(key, uint32(floor(time_seconds + 0.5)))`, the model time in whole seconds; the initial pattern's is `fold_in(fold_in(key, 2**32 - 1), 0)`. (Corrected after the review: with `round(time_seconds / dt)` a clock half a step off whole steps gave neighbouring steps the same noise.)
- [ ] **Step 4:** Run the tests, and `pytest tests/test_jax_isolation.py`. Expected: PASS.
- [ ] **Step 5:** Commit `feat(sppt): a random pattern with the same amplitude on every grid`.

### Task 2: SPPT in `build_gcm`

**Files:** Modify `climt/__init__.py` (`build_gcm`), `climt/_core/gcm_jax.py`, `climt/_core/initialization.py`, `docs/user-guide/compiled_models_jax.qmd`. Test: `tests/test_build_gcm_sppt.py`.

**Interfaces — Consumes:** Task 1. **Produces:**

```python
climt.build_gcm(state, ..., stochastic: SPPT | None = None, backend="jax") -> JaxGCM
JaxGCM.reseed(carry, seed: int) -> carry     # new key, same pattern
carry["stochastic"]                          # {"pattern", "key"}, or None
```

New state fields, present only with SPPT, on (`lat`, `lon`):

- `tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation`, kg m^-2 s^-1
- `tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation`, W m^-2

In `_step`, after `gfs_tends`, with r the pattern on the grid, μ the taper and σ the standard deviation:

```
factor = 1 + clip(μ · clip(r, -3σ, 3σ), -0.9, 0.9)
```

It multiplies the tendencies of `air_temperature`, `eastward_wind`, `northward_wind` and `specific_humidity`; not of surface pressure or other tracers. For humidity the result is `maximum(factor · dq, minimum(dq, -q / dt))`: SPPT never dries the air below zero unless the physics did. The two diagnostics are the column integrals ∫(perturbed − unperturbed) dp/g, times c_p for enthalpy.

- [ ] **Step 1: Write the failing tests**

```python
def test_zero_amplitude_changes_nothing():         # 4 steps; assert_array_equal, every field
def test_none_adds_no_fields_and_no_carry():       # state keys as before; carry["stochastic"] is None
def test_same_seed_same_run_other_seed_other_run():
def test_restart_mid_day_is_bit_for_bit():         # 8 steps == 4 + checkpoint + restore + 4
def test_checkpoint_without_sppt_is_refused():     # ValueError, match="stochastic"
def test_reseed_keeps_the_pattern():               # pattern equal, key differs, runs part after 1 step
def test_humidity_tendency_never_dries_below_zero():
    # q = 1e-6, dq*dt = -0.9e-6, factor = 1.9  ->  q + dt*dq_new >= 0
def test_diagnostics_are_the_added_water_and_heat():
    # recomputed in numpy from the perturbed and unperturbed tendencies, rtol=1e-12
```

- [ ] **Step 2:** Run them. Expected: FAIL, unexpected keyword `stochastic`.
- [ ] **Step 3: Implement.** The refusal belongs in `JaxGCM.restore`, before the shapes are compared.
- [ ] **Step 4:** Run them with `tests/test_build_gcm_jax.py tests/test_jax_amip.py`. Expected: PASS.
- [ ] **Step 5: Document** in `compiled_models_jax.qmd`: the settings, and that SPPT does not conserve water or energy. It changes how much vapour condenses but not the rain that reaches the ground, and what evaporation adds but not the surface flux. The two diagnostics give the size.
- [ ] **Step 6:** Commit `feat(gcm): build_gcm(stochastic=SPPT(...)) perturbs heat, moisture and wind`.

### Task 3: `BoxMean`

**Files:** Modify `climt/io/steps.py`, `climt/io/__init__.py`, `docs/user-guide/output.qmd`. Test: `tests/test_io_transforms.py`.

**Interfaces — Produces:** `BoxMean(lat=(south, north), lon=(west, east))`, a `Transform` in degrees that drops `lat` and `lon`. `requires = ("latitude", "longitude")`.

A cell's weight is its overlap with the box: (difference of sin latitude) × (difference of longitude). Cell edges lie midway between centres, and at ±90° at the ends. Longitudes are taken modulo 360, and `west > east` crosses the date line.

- [ ] **Step 1: Write the failing tests** (NumPy and JAX, as in this file)

```python
def test_box_mean_of_a_constant_is_the_constant():
def test_box_mean_weights_partial_cells():
    # box covering all of one cell and half of its eastern neighbour, values 1 and 4 -> 2.0
def test_box_mean_of_the_whole_globe_uses_exact_areas():
    # sin(latitude)**2 on 48 Gauss latitudes: close to 1/3, abs=2e-3
def test_box_mean_crosses_the_date_line():        # lon=(350, 10) == mean of (350,360) and (0,10)
def test_box_mean_works_with_either_latitude_order():
def test_box_mean_nan_propagates_unless_skipped():
def test_box_mean_refuses_an_empty_or_inverted_box():   # ValueError for lat=(34, 25)
```

- [ ] **Step 2:** Run `pytest tests/test_io_transforms.py -k box -v`. Expected: import error.
- [ ] **Step 3: Implement**, reusing `_masked_mean`. `signature()` includes both ranges.
- [ ] **Step 4:** Run `pytest tests/test_io_transforms.py tests/test_io_plan_jax.py`. Expected: PASS.
- [ ] **Step 5:** Commit `feat(io): BoxMean, with cells weighted by their overlap`.

### Task 4: 2 m fields and SPPT on the aquaplanet

**Files:** Modify `examples/aquaplanet/run.py`, `examples/aquaplanet/README.md`. Test: `tests/test_aquaplanet_example.py`.

**Interfaces — Consumes:** Tasks 1–2. **Produces:** `_make_jax_model(..., stochastic=None)`, whose GCM state has `air_temperature_at_2m` and `specific_humidity_at_2m`; options `--sppt STD` (default 0, off) and `--sppt-seed N`, for `--mode gcm --backend jax` only.

Pass `SurfaceLayerDiagnostics(diagnostics=[])` in `diagnostic_components`: it reads the drag that `StableBoundaryLayer` reports, one step old. SPPT runs add `_sppt{STD}_n{N}` to the directory name.

- [ ] **Step 1: Write the failing tests**

```python
def test_jax_gcm_reports_2m_fields():
    # after 4 steps: finite, and T2m between the surface's and the lowest level's temperature
def test_sppt_needs_the_jax_gcm():        # ValueError for --mode column and for --backend numba
def test_sppt_run_has_its_own_directory():
```

- [ ] **Step 2:** Run them; expected FAIL. **Step 3:** Implement. **Step 4:** Run the whole file; expected PASS.
- [ ] **Step 5:** Commit `feat(aquaplanet): 2 m temperature and humidity, and SPPT`.

### Task 5: Many members in one call

**Files:** Modify `climt/_core/column_model_jax.py`, `docs/user-guide/compiled_models_jax.qmd`. Test: `tests/test_ensemble_run_function.py`.

**Interfaces — Produces:**

```python
_JaxScanModel.ensemble_run_function(n_steps, plan) -> f
f(states, params, carries) -> (states, carries, emitted)
```

Every array in `states` and `carries` has a leading member axis, except `carries["step_index"]`, which is one number for all: per-member counters would turn `lax.cond` into `select`, and radiation would run on every step. `params` are shared. `plan` is an in-memory `OutputPlan`; its running means start empty on each call, so `n_steps` must be a whole number of every output period, or `ValueError`. Members may have different `time_seconds`.

- [ ] **Step 1: Write the failing tests**

```python
def test_members_match_single_runs():
    # 3 members, different winds and seeds, 6 steps, SPPT on: rtol=1e-9 against run_function
def test_members_keep_their_own_clock():
    # two members with the same state, 12 h apart, with Instellation: different shortwave,
    # and each equals its single run
def test_radiation_is_still_conditional():
    # number of `cond` primitives in jax.make_jaxpr(f) == that of the single run
def test_counter_may_restart_at_a_day_boundary():
    # one day, then a second with step_index 1 or reset to 0: assert_array_equal
def test_part_of_an_output_period_is_refused():
```

- [ ] **Step 2:** Run them; expected FAIL, no such method.
- [ ] **Step 3: Implement** with `jax.vmap` over the function of `plan_run_function`: `in_axes` and `out_axes` are 0, but `None` for `step_index`; the plan's carries are created inside.
- [ ] **Step 4:** Run them with `tests/test_io_plan_jax.py tests/test_column_model_jax.py`. Expected: PASS.
- [ ] **Step 5:** Document with a short example. Commit `feat(jax): ensemble_run_function runs many members in one call`.

If `test_counter_may_restart_at_a_day_boundary` fails, stop and report: ensembles that run whole days rely on it.

### Task 6: What a member costs

**Files:** Create `benchmarks/jax_ensemble.py`. Result: `benchmarks/results/jax_ensemble.json`.

**Interfaces — Consumes:** Tasks 2, 4, 5. **Produces:** for the Earth aquaplanet at 79 × 40 and batches of 1, 2, 4 and 8: compile time, ms per member and step, simulated years per day, peak memory, and the size of one checkpoint. SPPT on and off for a batch of 1.

- [ ] **Step 1:** Write the script: `--batches 1 2 4 8 --steps 48 --out PATH`; discard the first call.
- [ ] **Step 2:** Check it with `--batches 1 --steps 2`. Expected: a JSON file with those keys.
- [ ] **Step 3:** Ask the maintainer before the full measurement.
- [ ] **Step 4:** Also run 10 days with SPPT and record the global mean of the two diagnostics beside precipitation and the net flux at the top. Add both numbers to the documentation of Task 2. Then pin the leak, as `AGENTS.md` asks: `test_size_of_the_sppt_water_leak` in `tests/test_build_gcm_sppt.py` runs 2 days on the 31 × 16 grid and bounds the global mean of the water diagnostic at twice the value measured there.
- [ ] **Step 5:** Commit `bench: cost of a member of a JAX GCM ensemble`.
