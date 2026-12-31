# Random rotational wind for the mid-latitudes — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Members of a JAX GCM ensemble part in the mid-latitudes, also where the physics tendencies that SPPT multiplies are small.

**Architecture:** A random streamfunction, made like SPPT's pattern, gives a wind tendency without divergence. It is added to the physics' wind tendencies before `gfs_step`, so the dynamical core does not change. This is backscatter (SKEB; Palmer et al. 2009, ECMWF Tech. Memo. 598) with a constant amplitude. Scaling by the square root of the dissipation comes later.

**Tech Stack:** as `2026-12-31-climt-sppt-ensembles.md`; the branch starts from that one.

**Spec:** SPPT may not be the best choice for the mid-latitudes; build the vorticity noise. Background: `docs/specs/wp5_stochastic_sppt_handoff.md` in `gfs_dynamical_core`, section WP6.

## Global Constraints

- `AGENTS.md` is binding. The pull request targets `post-v1`.
- `stochastic=None` and `stochastic=SPPT(...)` give the same bits as before this branch.
- Noise depends on (key, model time) only, as in SPPT. SPPT and this noise never share random numbers, also with equal seeds.
- `import climt` does not import JAX.

## Review Focus

- Both noises at once with the same seed: independent patterns (Task 1).
- A checkpoint written with other noise settings or another kind of noise: refused, by name (Task 1).
- Wind noise at the poles: finite, no divergence (Task 1).

### Task 1: `VorticityNoise`

**Files:** Create `climt/_core/vorticity_noise.py`, `climt/_core/vorticity_noise_jax.py`. Modify `climt/_core/gcm_jax.py`, `climt/_core/initialization.py`, exports, `HISTORY.rst`, `docs/user-guide/compiled_models_jax.qmd`. Move what both noises share out of `sppt_jax.py` instead of copying it. Test: `tests/test_vorticity_noise.py`.

**Interfaces — Produces:**

```python
climt.VorticityNoise(energy_input_rate=1e-5,            # m2 s-3
                     decorrelation_time=timedelta(hours=6), correlation_length_m=500e3, seed=0,
                     surface_taper=(0.95, 0.85), stratosphere_taper=(0.05, 0.10))
climt.build_gcm(..., stochastic=None | SPPT(...) | VorticityNoise(...) | (SPPT(...), VorticityNoise(...)))
JaxGCM.reseed(carry, seed)      # reseeds every noise the model has
```

With shape_n = exp(−(length/a)² n(n+1)/4) for n = 1 … truncation, each streamfunction coefficient is an AR(1) process whose stationary standard deviation is

    s · sqrt(4π / Σ 2(2n+1) n(n+1)/a² shape_n²) · shape_n,      s = sqrt(energy_input_rate / decorrelation_time).

The m = 0 noise is multiplied by √2, so that every coefficient has the same variance although the field is real (corrected after the review of the SPPT branch: the sum first had 4n+1, which made the noise too weak near the poles). Then s is the rms of the wind tendency at every grid point: 2.2e-5 m s⁻² (1.9 m/s per day) by default. A tendency f that keeps its correlation for a time τ feeds a freely moving wind at <f²>τ, which is `energy_input_rate`. After the taper the default is nominally 0.08 W m⁻² for the whole column (0.05 to 0.08 measured), a few per cent of the roughly 2 W m⁻² the atmosphere dissipates: my choice, to be tuned. A prototype gave the rms within 1 % for L = 16, 32, 48 and 64. It used truncation (2L−1)/3; use `trans_config.truncation`. The same pattern acts on all levels, times SPPT's kind of taper. SPPT multiplies the physics' tendencies first; this noise is added afterwards and is not multiplied.

Diagnostic: `tendency_of_atmosphere_kinetic_energy_content_due_to_stochastic_perturbation` (W m⁻²), the column integral of (u·f + f² dt/2).

- [ ] **Step 1: Write the failing tests**

```python
def test_rms_of_the_wind_tendency(L):                  # 16, 32, 48; within 3 %
def test_rms_is_the_same_at_every_latitude(L):         # 16, 32
def test_no_divergence():                              # through the dycore's own forward transform, 1e-12 relative
def test_vorticity_is_the_laplacian_of_the_streamfunction():   # sign and size
def test_autocorrelation_in_time():
def test_sppt_and_none_are_unchanged():                # bit for bit against stored values
def test_equal_seeds_give_independent_noises():
def test_restart_and_chunks_are_bit_for_bit():         # alone and with SPPT
def test_reseeded_member_parts_at_its_first_step():
def test_members_match_single_runs():                  # ensemble_run_function, tolerances of the SPPT test
def test_zero_rate_changes_nothing():
def test_energy_diagnostic_matches_the_change_of_the_added_wind():
def test_wrong_checkpoint_is_refused_by_name():
```

- [ ] **Steps 2–4:** FAIL, implement, PASS, with `test_sppt_jax.py test_build_gcm_sppt.py test_ensemble_run_function.py test_build_gcm_jax.py test_jax_isolation.py test_quantity_names.py`.
- [ ] **Step 5:** Commit `feat(gcm): VorticityNoise, random rotational wind for build_gcm`.

### Task 2: The aquaplanet and the comparison

**Files:** Modify `examples/aquaplanet/run.py` and its README. Create `examples/aquaplanet/clone_spread.py`. Test: `tests/test_aquaplanet_example.py`.

`run.py --vorticity-noise RATE` with `--noise-seed`; it may be combined with `--sppt`.

`clone_spread.py --checkpoint FILE --members 16 --days 14 --method {sppt,vorticity,pressure}` clones one state and writes, every day, 2 m temperature and 500 hPa geopotential height (or the level nearest to it) of each member, and the spread between members, averaged over 40–50° N and over boxes of about 1000 km, for daily and running 7-day means. `pressure` is a one-off perturbation of the spherical harmonics of ln(surface pressure), amplitude ε = 3e-3 as in AI+RES (arXiv 2510.27066, section S4.5), with no noise afterwards; say in the docstring how the amplitude is applied. (Settled after the review, from PlaSim's code: uniform numbers in ±ε/(2√2) on each real number of PlaSim's coefficients with m > 0, so ε·sqrt(T(T+1)/24) at a grid point, 0.015 at T24.) The ensemble can be cut into batches, and a stopped run resumes. A checkpoint made without noise must be usable for all three methods.

- [ ] **Step 1: Write the failing tests** on 31 × 16, 10 levels

```python
def test_members_start_equal_and_part(method):         # 3 members, 6 steps; `pressure` differs from the start
def test_batches_do_not_change_results():
def test_vorticity_noise_flag_reaches_the_model():
```

- [ ] **Steps 2–4:** FAIL, implement, PASS. Do not run the comparison: it needs the maintainer's agreement.
- [ ] **Step 5:** Commit `feat(aquaplanet): how fast do clones part, by kind of noise`.
