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

## Follow-up, 20 Dec: the fix (Joy chose option 2, melting on the way down)

**What changed.** `_condensation_kernel` now walks each column from the top
down, carrying the ice that falls out of the layers above. Each layer first
melts what it can of the falling ice. It melts
min(ice, c_p (T − T_freeze) Δp / (g L_f)) kilograms per square metre and cools by
L_f g × melt / (c_p Δp), never below T_freeze. Only then does it condense at its
cooled temperature, adding (1 − f_liq) of what it condenses to the falling
ice. Whatever ice reaches the ground is melted by the lowest layer. So the
column gains exactly L_v × precipitation, as `GridScaleCondensation` did, and
keeps Huang's mixed-phase saturation and fusion warming aloft.
`CondensationParams` gained `T_freeze` (the condensible's freezing point, 273.15 K
for water; 273.0 K from sympl on the ocean-ladder branch).

Melting before condensing, not after, was a measured choice. With melting
last, a saturated layer that melts ice is cooled after its adjustment and is
left supersaturated: page 9's day-30 column peaked at 100.1 % relative
humidity. With melting first it peaks at 100.0 %.

**Commits.** `refactor/huang-everywhere`: 34568bc1 (melting), 46003653 (melt
before condensing), b82bd027 (AMIP README), 7c474672 (page 9). The JAX kernel on
`feature/jax-three-planet`: 3258ab61 and 1c7243f4, one `lax.scan` from the top
over levels, after merging this branch (346212cc, ba414422).
`feature/ocean-ladder`: fb32d794, the same kernel on that branch's water-only
`condensation.py`, with a HISTORY line warning that earlier
`--condensation huang` runs carried the spurious heat. That branch is two
commits ahead of origin (Gemini's 3957cc87 and fb32d794) and is not pushed.

**Tests.** `test_huang_condensation_conserves_water_and_energy` (two columns: ice
melting in the air, and ice reaching the ground) requires Σ c_p ΔT Δp/g =
L_v × precipitation to 1e-10. Three more tests pin the melting itself: ice
melts in warm air below, a saturated melting layer is left saturated, and
melting stops at T_freeze. All failed on the old kernel, and the saturated-layer
test failed on the melt-after order. The JAX branch has the same energy test
over all three planets (`test_column_keeps_lv_times_precipitation`). It failed
on the old kernel for Earth and TRAPPIST-1e; Titan's test column makes no ice.

**Page 9.** Converged (1000 days, dt 1 h): TOA −0.22 W m⁻² (was −9.63),
surface 282.35 K (was 287.3), Bowen ratio 0.37 (was 0.18; 0.28 under Bolton),
precipitation 2.50 mm day⁻¹. The page's explanation of the imbalance as fusion
heat is gone, and its test is back to |TOA| < 0.5. Every number the page quotes,
the converged profile and the headline figure were re-measured. The Bowen
ratio now lands above the real range, and the page says so.
`test_page9_condensation_removes_the_supersaturation` keeps Gemini's 1 + 3e-4
bound, now with a comment. A step warming across the T_max = 268.15 K kink
leaves 1.6e-4 of the excess, because the adjustment is linearised.

**Page 12.** Both moist equilibria were regenerated (base 277.98 K, 327 300 steps,
settled TOA −0.556; 2×CO₂ 198 700 steps), and every measurement was re-run.
The condensation's share of the column enthalpy goes from +0.01 to +0.00 W m⁻²,
and the "+0.01 from ice fusion heat" text is gone from the page and from
`_data/README.md`. Elsewhere numbers moved in the second decimal: the settled
warming stays +2.04 K, and the humidity feedback in the cell is −1.71 W m⁻² per K
(was −1.81; the eleven-day mean stays −1.77). One change is not small: at a
20-minute step the TOA residual is now +0.00 W m⁻² (was −0.73), because there
the grid-scale condensation does a third of the raining.

**Night side** (JAX branch review, item 1 there): the TRAPPIST-1e night-side
column is unchanged, at 175.9351 K against 175.9352 K, so its table stands.

**Item 2 is resolved** by the fix on `feature/ocean-ladder`. Giri still needs
to hear that earlier `--condensation huang` runs carried the leak.
