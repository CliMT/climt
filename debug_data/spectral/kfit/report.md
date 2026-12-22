# Why the Earth CORK LW table was 5 W m⁻² too opaque, and the fix (23 Dec 2026)

Branch `claude/earth-cork-kfit-a8856a`. Nothing shipped is replaced: the shipped Earth table and PR #238 are untouched.

## The picture

The table stores k(g) at grid nodes in T and ln p, and the runtime interpolated **k itself** linearly between them. But k is convex along both axes:
- along p, k ∝ pⁿ (line wings n ≈ 1, line centres n ≈ −1);
- along T, line strengths go as exp(−E″/k_B T).

A straight line between two points of a convex curve lies above it. So linear-in-k interpolation always overestimates k between nodes, and the column is always too opaque. For k ∝ p on decade nodes, at mid-decade:
- linear gives (1 + 10)/2 = 5.5;
- the truth is √10 ≈ 3.16;
- so k is 1.74× too large.

Interpolating ln k instead is exact for a power law in p, and close to exact in T over a 20 K step. The X_H₂O and CO₂ axes were already ln-k.

- **Null:** the same 8-g, decoupled-continuum fit, evaluated at each layer's exact state with no interpolation. This misses line-by-line by only +0.06 W m⁻² OLR on the moist RCE column and −0.24 on MLS. So the fit is fine; the error enters between the nodes.
- **Payoff:** OLR too low by about 5 W m⁻², surface down too high by 3–4, in a moist column. The fixed table should remove the warm bias of moist RCE against RRTMG that comes from this (see the RCE section).

## Tests (all on the line-by-line reference's own layers, D = 1.66)

Labels: **tested** means a one-change counterfactual. Numbers are CORK minus line-by-line, W m⁻², written OLR / surface down. The columns are RRTMG's moist RCE column at day 200 and McClatchey MLS.

1. **Linear-in-k interpolation in T and ln p is the cause (tested three ways).**
   - **Axis by axis.** Exact κ at the two nodes that bracket a layer on one axis, the other axes at the layer's own values. On the rebuilt table's grid (RCE):
     - p linear: −3.6 OLR;
     - T linear: −1.1;
     - with ln-k instead: +0.5 (p) and +0.2 (T).
     - X_H₂O (already ln-k) −0.1, CO₂ −0.03. The clamp of X at the lowest node (10⁻⁶) costs −0.4 at TOA.
     - MLS is the same to 0.1.
   - **Rule swap on the shipped rebuilt table**, same nodes, only the rule changed: −5.15 / +2.85 becomes +0.13 / +0.50 (RCE) and +0.21 / +1.77 (MLS).
   - **Finer grid, linear rule kept** (T every 20 K, p every quarter decade): the error falls to −1.0, as interpolation error should when the spacing shrinks.
2. **Not the cause (tested):**
   - 8 against 64 g-points: ≤ 0.15.
   - The decoupled H₂O continuum: coupling it per g is +1.0 OLR, with the wrong sign to explain the bias.
   - The CO₂ axis: −0.03, so CO₂ does not need to sit on a node.
   - The band layout: the exact-state rung is already +0.06.
3. **The old shipped table matched line-by-line by compensation (tested).** Its old line list is 4.3 W m⁻² too transparent; linear-in-k makes it 4.4 too opaque. Read with ln-k, the old table is +5.6 too transparent. So the rule cannot be switched for every table; it must travel with the table (below).

## The fix

1. **Runtime (climt).** A table may carry the global attribute `k_interpolation = "log"`. Then k is blended as exp(Σ w ln k) over the four (T, ln p) corners, falling back to the linear blend where any corner is ≤ 0.
   - It is the same in the numba 7-D kernel, the Python path and JAX.
   - Tables without the attribute (every shipped table) are bit-for-bit unchanged.
   - Tests: `tests/test_cork_k_interpolation.py`.
2. **Builder.** The recipe key `k_interpolation` writes the attribute. Decoupled κ may be float32 (`kappa_dtype`), accumulated in float64, to fit the bigger grid in memory.
3. **Earth recipe** (`earth_hifi_lw.toml`). Each change is a measured counterfactual:
   - `k_interpolation = "log"`.
   - T every 20 K from 150 to 330 K. The Planck fraction is linear in T on the table grid. On 60 K steps it is off by up to 300 % in the cold 1800–3250 band, and that adds +1.4 to surface down.
   - Half-decade p nodes, which remove the ln-k overshoot of +0.5.
   - X_H₂O down to 10⁻⁸ and quarter decades from 10⁻³·⁵ to 10⁻¹, which removes the −0.4 clamp.
   - 17 bands instead of 14 (new edges at 420, 560 and 750 cm⁻¹). This halves the sum of |per-band error| below 800 cm⁻¹ (RCE TOA 1.6 → 0.75, surface 2.4 → 1.1). It is a real gain, not more cancellation.

## Result

| table | RCE OLR | RCE surface down | MLS OLR | MLS surface down |
|---|---|---|---|---|
| rebuilt (5bb4ba02) | −5.08 | +3.82 | −5.19 | +2.77 |
| old (09b45e66, develop) | −0.10 | +0.38 | −1.84 | +0.42 |
| **fixed** (this branch) | **−0.02** | **+0.10** | **−0.31** | **+0.48** |

These are climt's own `CorkLongwaveRadiation` on each column (`kfit_component_check.py`). They reproduce the brief's numbers for old and rebuilt to 0.01. Line-by-line: RCE 253.78 / 210.48, MLS 291.11 / 344.01.

What is left (tested in the exact state, so it is fit, not interpolation):
- 1800–3250 cm⁻¹ is +0.9 to +1.0 high;
- 1250–1400 is −0.5 to −0.8;
- the two partly cancel.

The decoupled continuum's surface floor is +0.2 to +0.5. Line-by-line itself is uncertain by about 2 W m⁻² (χ factor, CO₂ cut-off), so going further is not worth it now.

## Moist RCE against RRTMG, 500 days

`rce_moist_cork_vs_rrtmg.py --days 500 --table <table>`, 5-minute step, run from this branch (its runtime reads the attribute). The old table was rerun here as a control. It reproduces the other session's baseline (RRTMG 278.31 K against 278.30, old +1.03 K against +1.03), so all four rows compare like with like.

| LW at day 500 | T_s (K) | T_s − RRTMG | OLR | column water (kg m⁻²) |
|---|---|---|---|---|
| RRTMG | 278.31 | — | 244.01 | 1.43 |
| rebuilt table (other session) | 281.49 | +3.19 | 242.92 | 2.46 |
| old table | 279.33 | +1.03 | 243.62 | 1.72 |
| **fixed table** | **278.93** | **+0.62** | 243.37 | 1.64 |

The runs are not yet in equilibrium: OLR is 3–4 W m⁻² above the 240 of prescribed SW. Only final states were saved, so I cannot extrapolate the way the other session did.

The +0.6 K that is left is the gap between the two references, not a fit error (supported, not tested). On the frozen RCE column:
- the fixed table is within 0.02 W m⁻² of line-by-line;
- line-by-line is itself 1.0 W m⁻² more opaque than RRTMG (253.78 against 254.76);
- at the rebuilt table's rate (3.2 K for 5.1 W m⁻²), 1.0 W m⁻² is about 0.6 K.

That 1 W m⁻² is within the line-by-line's own uncertainty of about 2 W m⁻². Which reference is right is a line-list and line-shape question, not a CORK one.

**The upper troposphere is 6–7 K warmer than RRTMG with the fixed table** (90–160 hPa: 164–175 K against 156–168 K). With the old table it was within 1 K. As a result, the convective tropopause the script reports moves one level down (196 against 157 hPa). This follows line-by-line, not a new error (supported). LW heating on the frozen RCE column, minus line-by-line (`kfit_heating_check.py`, `heating_<case>.csv`):
- **Fixed table:** within 0.025 K/day at 2–530 hPa on RCE, and within 0.08 at 20–1010 hPa on MLS. The old table reaches 0.23 on MLS.
- The exception is the top two MLS layers (2.4 hPa, 264 K: +1.0 K/day; 10 hPa: −0.15), where the old table is also off by +0.65 / +0.42.
- **Old and rebuilt tables:** cool 0.06–0.10 K/day too much at 23–160 hPa on the RCE column.
- **RRTMG** (same column, its own run's heating): cools 0.03–0.04 K/day more than line-by-line at 23–120 hPa, and 0.08–0.20 at 196–238 hPa.

In this weakly convecting layer, 0.1 K/day is worth several kelvin. So the old table agreed with RRTMG up there by sharing its extra cooling, and the fixed table departs from both by following line-by-line. RRTMG's heating comes from its run's own layers; the layers do not match near the surface, so the bottom rows are not comparable. Upper-level heating was not part of the brief's acceptance test (TOA and surface fluxes), but it should be checked before shipping.

## Trade-offs before shipping (Joy's call)

- **Size.** 17 bands × 19 T × 11 p × 15 X × 10 CO₂ × 8 g, 17 MB against 4.4 MB. Most of the T nodes are for the Planck fraction: with ln-k, k alone was fine on 60 K steps (+0.2). A separate, finer T grid for the Planck fraction would make the table about half the size, but it needs a format change. Not done.
- **Cost.** 17 bands are 1.2× the LW work of 14.
- **Other planets.** Their tables have the same linear rule. Whether `k_interpolation = "log"` helps them is untested; each needs its own line-by-line check, because, as the old Earth table shows, a table can be right by compensation.

## Files

Scripts in `scripts/experiments/spectral/`:
- `earth_kfit_ladder.py` (ladder of nulls);
- `kfit_axis_attribution.py`;
- `kfit_grid_spacing.py`;
- `kfit_interp.py`;
- `kfit_component_check.py`;
- `kfit_heating_check.py`.

Results in this folder:
- `ladder_<case>.csv` (fixed, 17 bands) and `ladder_<case>_14band.csv` (old and rebuilt, with the rule swaps);
- `axes_*.csv`;
- `grid_spacing.csv`;
- `component_check.csv` and `heating_<case>.csv`;
- the RCE npz and logs.

The fixed table itself is `spectral_build/kfit_fixed/earth_low_res_lw.nc` (not committed; rebuild with `python -m scripts.spectral build scripts/spectral/recipes/cork/earth_hifi_lw.toml`, about 90 min).
