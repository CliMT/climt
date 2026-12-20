# Review: JAX ports for the three-planet slab demo

Reviewed 20 Dec 2026 by Claude (Opus 5.5). Covers Gemini's work on
`feature/jax-three-planet` (96858436..5c24188e), against
`2026-12-20-jax-ports-three-planet.md`, the design
`docs/superpowers/specs/2026-12-19-jax-ports-three-planet-design.md`, and the
ledger at `.superpowers/sdd/2026-12-20-jax-ports-three-planet/progress.md`.
Gemini merged `refactor/huang-everywhere` at the start of the Codron task;
that branch has its own review next to its plan, and its first finding applies
here too.

**Verdict:** the JAX ports themselves are good. All eight tasks are done.
Every port is checked against NumPy across every option the design names, at
the specified tolerances, with gradient checks against finite differences and
jit-against-eager checks. The refusals name the class and the option.
`import climt` stays JAX-free. I re-ran the 207 new and touched tests: all
pass. **Hold the merge** until the energy leak in `HuangCondensation` is fixed
(item 1). The JAX port mirrors it faithfully, so it now exists twice.

## Must fix before merge

### 1. `HuangCondensation` creates energy whenever it makes ice (both kernels)

`huang_condensation_jax` (`climt/_components/simcloud/condensation_jax.py`)
copies `_condensation_kernel` line for line. Both warm the layer by
`Lv + (1 − f_liq) Lf` and drop the ice out without melting it, so the system
gains `Lf` per kilogram of ice. On page 9 of the tour this is −9.63 W m⁻² at
the TOA in a converged column (details and fix options in
`2026-12-20-huang-condensation-everywhere-review.md`). Matching NumPy was
the right test for this port, but the thing it matches is wrong. In the
three-planet demo nearly all condensate on the TRAPPIST-1e night side and in
Titan's upper troposphere is ice, so the leak will be larger there than on
Earth. Fix both kernels in one change, add the column-energy test to both the
NumPy and JAX test files, and keep the parity test.

## Should fix

### 2. The new night-side outputs exist only in this worktree

`debug_data/` is untracked. The ten Huang reruns are in
`.worktrees/jax-three-planet/debug_data/stable_boundary_layer/`. The earlier
Bolton outputs are intact in the main checkout's
`debug_data/stable_boundary_layer/`. Gemini's ledger says there was nothing to
archive, which is true of this worktree but not of the repo. Before removing
the worktree, copy the new files into the main checkout under a
`v3_huang/` subfolder (or swap them: old files to `v3_bolton/`, as the plan
intended), and say which in the README.

## Checked and fine

- **Tridiagonal solver.**
  - It batches on the last axis. I checked n = 1, 2 and 3 by hand against
    a dense solve, to 1e-16; the tests do not cover n = 2.
  - Parity with the numba solver, a finite-difference gradient check, and
    `import climt` still JAX-free.
- **CORK optics.**
  - 5-, 6- and 7-D tables work, and the axis checks match the grids.
  - Out-of-grid clamping is tested.
  - The LW refusal keeps its message.
  - Titan and TRAPPIST-1e LW match NumPy.
- **CORK SW.**
  - The delta-Eddington and Meador–Weaver terms and the adding scans match
    the numba kernel term by term.
  - Night columns are computed with mu0 = 1 and multiplied by zero. That
    gives exactly zero flux and a finite, zero gradient, and it is tested.
  - Per-column `earth_sun_factor` is the plan's ruling. It differs from
    NumPy, which reads column 0, only when the factor varies across columns.
  - The refusals cover Parmentier, `diagnostics_level`, non-premixed,
    multi-gas or ESFT tables, 7-D tables and continuum tables. Bond-albedo
    feedback is used only on the Parmentier path, so refusing Parmentier
    covers it.
- **`HuangCondensation` on JAX.**
  - Every branch goes through `jnp.where` with safe denominators.
  - The q_sat grid covers the −100 °C floor, the ramp edges, the `denom < 1`
    branch and Titan.
  - Gradients are finite at the branch points.
- **Stable boundary layer on JAX.**
  - Parity holds over planet × flux mode × diffused quantity × stable
    function, at 1e-10/1e-12.
  - The stability functions use safe square roots. The calm, neutral column
    has finite gradients under both stable functions. This is tested, and it
    relies on the positive `s_min` and `gust` floors that the component
    already requires.
  - The JAX section is on the manual page.
- **The night-side reruns.** I checked the README's attribution, because
  these columns have almost no water cycle. The surface latent flux is
  3×10⁻⁶ W m⁻², and q stays below 10⁻⁵ kg/kg. So the condensation scheme
  seemed unlikely to move the surface by half a kelvin, and the leak cannot.
  It would need about 0.1 mm day⁻¹ of steady ice formation. I reran the
  long-tail 5 m/s column on this branch with `GridScaleCondensation`. It
  reproduces the old run's 175.46 K exactly (last 100 days), against 175.94 K
  with Huang. So the README is right: the switch did it, and nothing else
  merged here moved the result. In the Huang run the lowest five levels are
  drier: 1.6×10⁻⁸ against 1.7–2.8×10⁻⁸ kg/kg, because ice saturation is
  below Bolton's liquid curve at 176 K. The surface also gets 0.56 W m⁻² more
  downwelling longwave, which at about 0.85 K per W m⁻² is the 0.47 K.
  - I have not tested whether the drier air causes the extra longwave or
    only goes with it. The air above is also 0.5 K warmer.
  - The ice curve is the physically right one at these temperatures, so the
    new numbers are the better ones.
  - The rerun script and its output are in the session scratchpad, not the
    repo.
- **Emanuel on Titan and the Codron freezing floor.** Both match NumPy, and
  Emanuel is shown to convect on Titan.
- **Codron surface humidity from Huang.** It uses the Huang helpers on the
  NumPy path and `huang_q_sat_and_slope_jax` on the JAX path. `q_sat_jax` is
  gone. On Titan humidity is now > 0.01 kg/kg (it was near zero), JAX matches
  NumPy, and the manual table row is updated.
- **Gemini's rulings.**
  - Earth Codron humidity within 2 %, not 1 %, of Buck: correct.
    `calculate_q_sat` uses `T − 273.0` and an enhancement factor, which gives
    1.56 % at 290 K. Huang against Bolton is 0.13 %, and the test also pins
    Codron to `huang_q_sat` at 1e-12.
  - `planet("earth")` does not reset the profile stack: harmless while every
    test uses the context manager.
  - The `1e-30` Meador–Weaver guard is kept, matching numba.
  - `has_jax_kernel = True` on the three new ports.
- **Suite.** The ledger reports 1903 passed. The only failures are the known
  environmental ones (`numba_stats`, PyPA `build`). The library files are
  flake8-clean under the plan's settings.

## Deferred minors

Gemini's five, agreed:

- `compute_tau_jax(has_cont=True, ndim=5)` would crash. The table builder
  prevents that combination.
- The `exp(log grid)` round-trip in clamping can differ from the grid edge by
  1 ULP.
- Codron's 300 K off-sea stand-in.
- `molar_mass_ratio("h2o")` is read for 5-D tables, where it is unused.
- Docstring polish.

Two more:

- `CorkSWTable.ndim` and `CorkLWTable.ndim` are Python ints, read with `if`.
  That works because the components close over the table. It would fail if
  `build_gcm` ever passed a table as a jitted argument, for example to
  differentiate with respect to k. Mark `ndim` static when that design
  happens.
- `CodronOcean` now caches `huang_condensation_params()` at construction.
  This is the same pattern as `HuangCondensation`, but it means a
  `CodronOcean` built before `load_atmospheric_properties("titan")` keeps
  Earth's saturation curve. Worth one line in its docstring.

## Follow-up, 20 Dec: item 1 fixed

Joy chose to melt the falling ice on the way down. The NumPy kernel was fixed
on `refactor/huang-everywhere` (the follow-up section of
`2026-12-20-huang-condensation-everywhere-review.md` there describes the scheme
and its tests) and merged here (346212cc, ba414422). `huang_condensation_jax` was
rewritten to match (3258ab61, 1c7243f4). It is now one
`lax.scan(..., reverse=True)` over levels, carrying the falling ice: each level
melts, then condenses, and the lowest level melts what is left. The parity test
with the NumPy kernel is kept. The new `test_column_keeps_lv_times_precipitation`
requires each planet's column to gain exactly L_v × precipitation. It failed
on the old kernel for Earth and TRAPPIST-1e; Titan's test column makes no ice,
so it passed there before and after. After the fix, the Huang, SimCloud,
Codron, isolation and dispatch tests here pass (67).

The TRAPPIST-1e night-side column (item 2's table) is unchanged by the fix:
175.9351 K with melting against 175.9352 K without.

Still open here: merge `refactor/huang-everywhere` once more for its page 12
update, and item 2 (the night-side outputs live only in this worktree's
`debug_data/`).
