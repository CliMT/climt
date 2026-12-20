# Review: HuangCondensation in every example, script, benchmark and the tour

Reviewed 20 Dec 2026 by Claude (Opus 5.5). Covers Gemini's work on
`refactor/huang-everywhere` (713a3827..d159496b) and the one commit on
`feature/ocean-ladder` (3957cc87), against
`2026-12-20-huang-condensation-everywhere.md` and the ledger at
`.superpowers/sdd/2026-12-20-huang-condensation-everywhere/progress.md`.

**Verdict:** the mechanical work is done well. The plan's four tasks are all
there, the helpers are clean, the AMIP default is extracted and tested, and
the tour pages are consistent with their regenerated files. **Do not merge yet.**
The switch exposed an energy leak in `HuangCondensation` itself. Gemini wrote
it into page 9 and pinned it in a test; it should have been stopped and
reported. The same leak is now the AMIP default on Giri's branch.

## Must fix before merge

### 1. `HuangCondensation` creates energy whenever it makes ice

`_condensation_kernel` (`climt/_components/simcloud/condensation.py`) warms a
layer by `L = Lv + (1 − f_liq) Lf` per kilogram condensed, then drops the
condensate out of the column as precipitation. Nothing ever melts that ice.
The surface gets the water back through evaporation at `Lv` only, so each
kilogram of ice leaves `Lf` = 3.34×10⁵ J behind in the climate system. The
old `GridScaleCondensation` released `Lv` only and conserved energy.

Page 9 shows it. With nothing but this component condensing, the converged
column sits at a TOA imbalance of −9.63 W m⁻² while its surface stops moving.
That is a steady source with no sink. The numbers fit: 9.63 W m⁻² / `Lf` is
2.9×10⁻⁵ kg m⁻² s⁻¹, i.e. 2.5 mm day⁻¹ of ice, which is 80 % of the column's
3.13 mm day⁻¹ of precipitation. That share is plausible, because this column
condenses mostly above 792 hPa, where T is below T_max = 268.15 K. The extra
energy is what moved the converged surface from 284.0 K to 287.3 K and the
Bowen ratio from 0.28 to 0.18.

Gemini's ruling was to document it and keep the physics, on the grounds that
the plan froze existing NumPy numerics. That plan rule protects existing
results from unplanned changes. It does not license writing a conservation
bug into a teaching page. AGENTS.md asks for conservation tests, and the
standing rule is no energy leak between surface and atmosphere. What it
changed:

- Page 9 now explains the −9.63 W m⁻² as a feature. It says the column lands
  "close to Earth's mean surface temperature" and that the Bowen ratio lands
  "inside the real range — though for a simplified reason". Both are
  artefacts of the leak.
- `test_page9_latent_flux_exceeds_sensible_over_a_saturated_surface` used to
  assert |TOA| < 0.5 W m⁻². It now asserts −11 < TOA < −8, so the test fails if
  the bug is fixed.
- Page 12 is barely touched: Emanuel does almost all the raining, and the
  component adds +0.01 W m⁻² there.
- The AMIP runs (see 2), the JAX port on `feature/jax-three-planet`, and the
  three-planet demo all carry the same leak. The demo will be worst: on the
  TRAPPIST-1e night side and in Titan's upper troposphere nearly all
  condensate is ice.

**The fix is a physics choice, so Joy decides.** Options, cheapest first:

1. Heat with `Lv` only and keep Huang's mixed-phase saturation. This
   conserves energy but loses the fusion warming aloft.
2. Keep `Lv + (1 − f_liq) Lf` aloft, and melt the ice on the way down. Carry
   the column's ice downward and take `Lf` × melt from each layer warmer than
   T_max, with any remainder taken from the lowest layer. This conserves
   energy inside the atmosphere and is what real models do. **(Recommended.)**
3. As option 2, but hand unmelted ice to the surface as snowfall. This needs
   plumbing that no current surface has.

Whichever is chosen: fix the NumPy and JAX kernels together, and add a
column-energy test. Over one step the change in column enthalpy should equal
`Lv` × precipitation, to round-off. Then restore page 9's |TOA| < 0.5 test,
regenerate the page 9 numbers, and re-measure page 12, which should hardly
move.

### 2. The ocean-ladder commit makes the leaking scheme Giri's default

Commit 3957cc87 on `feature/ocean-ladder` switches `amip_runs.py --clouds
simcloud` to `HuangCondensation` by default. Much large-scale condensation
in the mid-latitudes and the upper troposphere forms below T_max, so the AMIP
atmosphere gains a spurious heat source. I have not measured its size. The frozen-atmosphere ladder diagnoses a q-flux
from that atmosphere, so the source ends up inside the q-flux. Either revert
3957cc87 (`git revert`, local only), or keep it and fix item 1 first. Giri
should hear about both the default change and the leak before using that
branch for new runs.

## Should fix

### 3. Pages 9 and 12 will break in the browser if the docs are published before a release

Both pages pin `climt==0.31.0` for Pyodide. That release has no
`HuangCondensation` and no `huang_condensation_params`, and
`stepping.SurfaceHumidity.__init__` now imports the latter. Gemini deferred
this as "expected until the next release". That is right as long as nobody
publishes in between. Note it on the release checklist: cut a release before
the next `quarto publish`, or preview with the unreleased wheel.

## Checked and fine

- **`huang_condensation_params()` / `huang_q_sat()`.** Both factor out
  exactly what `HuangCondensation._update_constants` and
  `_huang_q_sat_and_slope` did. Tests compare element-wise for equality,
  check the params match the component's, and check Titan's value.
- **The AMIP default.** `condensation_component(clouds, condensation)` is a
  faithful extraction, with tests on both branches.
- **The tour.** Page 9 and 12 numbers match the regenerated `.npz`
  provenance. `_data/README.md` was updated, the fallback PNGs were redrawn,
  and the `huang2018simple` bib entry is correct (DOI checked earlier against
  OpenAlex).
- **Gemini's rulings.**
  - The `references.bib` brace fix: a real pre-existing syntax error.
  - `SurfaceHumidity` caches its params, like the component it mirrors.
  - The supersaturation tolerance went from 1 + 1e-4 to 1 + 3e-4, which
    covers 0.016 % left by the one-step linearisation across the T_max kink.
    Acceptable.
  - The test file on both branches: harmless.
- **`codron_aquaplanet.py --days 1` fails with `KeyError
  'surface_downward_eastward_stress'`.** Gemini reports the script was already
  broken on the base branch. That is plausible: `refactor/condensible-sympl`
  renamed the surface stress, and I did not check further. It needs a fix
  before anyone runs that script.
- **Tests.** The ledger's full suite: 1784 passed. The only failures are the
  known environmental ones (missing `numba_stats` and PyPA `build`). I re-ran
  the helper, AMIP and touched-component tests on the merged JAX branch:
  green. I did not re-run the 8-minute tour suite.

## Deferred minors (Gemini's list, agreed)

- Stale pre-Huang numbers in a few page-9 test docstrings
  (`tests/test_modelling_tour.py` around 1659, 1857, 1910–1940).
- `12-moist-rce.qmd:469` names `HuangCondensation` in a historical sentence.
- `test_matches_scalar_function` pre-broadcasts its inputs, so it does not
  test broadcasting of distinct shapes.
