# O₃, CH₄ and N₂O in the Earth LW tables (23 Dec 2026)

No shipped table is replaced. Errors are table minus line-by-line, W m⁻², on the moist RCE and MLS
columns, given as RCE / MLS. The tables with 14 × 3 and 17 × 8 are in `spectral_build/kfit_gases/`.

## The picture

A minor gas's lines fall at random with respect to those of H₂O and CO₂. Adding its strong
lines to their strong lines (same g) wastes its absorption where the band is already opaque, so the
band is too transparent (+3.8 / +2.9 in OLR). Spreading it evenly over each g-interval makes it
grey, so it absorbs too much (−14.0 / −12.4). Random overlap, with the sums re-sorted and averaged
back onto the table's g-points, gives +0.8 / +0.05 in the exact state.

**Null:** with all three gases at zero, the fluxes equal those of the table without them, exactly.

## The small table (14 bands × 3 g, 1.42 MB)

| | RCE | MLS |
|---|---|---|
| OLR | +1.10 | +0.31 |
| surface down | +0.03 | +0.15 |
| largest forcing error (2×CO₂, 2×CH₄, 2×N₂O, each gas removed) | 0.42 | 0.42 |

- Overcast clouds: the cloud radiative effect at the top is off by 0.2 (low), 0.4 (cirrus) and
  1.0 / 1.2 (deep).
- Weak point: at 2 hPa in the MLS column it heats 2.5 K/day too much. Of this, 0.9 is from ozone at
  980–1080 cm⁻¹; the rest was there before the gases (three g-points for the CO₂ band centre).

## The 17-band table: a cancellation the gases remove

OLR is off by +1.63 / +1.48 with the gases and by 0.00 / −0.13 without. By band:

| band, cm⁻¹ | without the gases | with them |
|---|---|---|
| 1250–1400 | −0.54 / −0.77 | +0.46 / +0.06 |
| 1800–3250 | +0.91 / +1.05 | +0.89 / +1.16 |

The gases hardly touch the second row. So its error is not missing absorption: eight g-points are
too few for one band this wide, and the good total without the gases was partly luck.

Layouts screened in the exact state, eight g-points, all gases (17-band reference: +1.28 / +1.22):

| layout | OLR | surface down | N₂O forcing |
|---|---|---|---|
| **18 bands: 1250, 1320, 1400, 1800, 2100, 3250** | +0.75 / +0.51 | +0.04 / +0.17 | −0.14 / −0.12 |
| same, without the edge at 350 (17 bands) | −0.03 / −0.22 | +0.34 / +0.18 | −0.14 / −0.12 |
| same, without the edge at 500 (17 bands) | +0.48 / +0.27 | +0.73 / +0.19 | −0.14 / −0.13 |
| same, without the edge at 1180 (17 bands) | +0.72 / +0.43 | +0.29 / +0.97 | −0.12 / −0.11 |

Dropping the 350 edge gives the smallest OLR error, but by the same kind of luck: the small table,
which also has one band over 250–420, errs by −0.8 / −1.1 there. It also raises the lower-tropospheric
heating error from 0.09 to 0.32 K/day (RCE). So the 18-band layout is the one built, at 6 % more g-points.

## The 18-band table as built (18 bands × 8 g, 18.7 MB)

| | 17 bands | **18 bands** |
|---|---|---|
| OLR | +1.63 / +1.48 | **+0.99 / +0.69** |
| surface down | −0.34 / +0.04 | +0.29 / +0.30 |
| N₂O forcing | −0.31 / −0.37 | −0.15 / −0.13 |
| ozone forcing | −0.54 / −0.68 | −0.54 / −0.68 |
| 2×CO₂, 2×CH₄, 2×N₂O forcing, largest error | 0.09 | 0.11 |
| cloud radiative effect at the top, deep overcast | +1.65 / +1.80 | +0.99 / +1.05 |
| same, low liquid cloud | +0.82 / +0.22 | +0.45 / +0.17 |
| same, thin cirrus | +0.33 / +0.35 | +0.22 / +0.24 |

- Without the gases the 18-band OLR errs by −0.20 / −0.45, so part of the +0.99 / +0.69 comes from the
  gases (+1.2 / +1.1 on adding them). The largest part is ozone's (its forcing error, above), which the
  new edges do not touch.
- 1800–3250 cm⁻¹ now errs by +0.57 / +0.44 (was +0.89 / +1.16).
- The largest heating error above 550 hPa is 0.08 K/day (RCE) and 1.24 K/day (MLS, near the model top).
- Cloud optics: `spectral_build/cloud_optics/earth_high_res18_cloud_optics.nc`, not shipped. Its bands
  equal the table's, and the bands it shares with the 17-band file have the same coefficients.
- Run time, 64 cloudy columns, numba, busy machine: 9.3 ms (small), 24.5 (17 bands), 23.8 (18 bands).
  One clear column without numba: 16 ms (small), 48 ms (18 bands).

Per band: `gas_error_by_band_hr18.txt`. Summary lines: `gas_tables_eval_hr18.txt`.

## N₂O against RRTMG

N₂O alone lowers OLR by 3.70 line-by-line and 4.95 in RRTMG (RCE column). The gap comes from setting
CH₄ to zero, a state far from the present-day air. OLR change on adding N₂O:

| other gases | line-by-line | RRTMG |
|---|---|---|
| no CH₄ | −3.70 / −2.54 | −4.95 / −3.04 |
| CH₄ 1.79 ppm | −2.82 / −2.07 | −2.18 / −1.67 |

Ozone makes no difference (RRTMG −4.92 with it, −4.95 without). Taking CH₄ away strengthens N₂O by
31 % line-by-line and by 127 % in RRTMG. So the "alone" row is not a test of our N₂O lines. With CH₄
present, RRTMG's N₂O is 0.6 / 0.4 weaker than line-by-line, and 2×N₂O agrees within 0.1.
Which part of RRTMG's band treatment does this was not looked into.

## Run time

The gases add, per call on 64 columns with numba, about 5 ms to 13 (small) and 14 ms to 26 (17-band),
after the overlap kernel was rewritten (before: 11 and 23). The machine was busy, so compare the pairs, not the
absolute times. Without numba, one column costs 16.7 against 16.1 ms (small) and 50 against 47 (17-band).

## 500-day moist RCE with the gases in both schemes (small table)

SW 240 W m⁻², CO₂ 376 ppm, ozone at climt's default profile, CH₄ 1.79 ppm, N₂O 0.32 ppm.

| | RRTMG T_s | CORK T_s | difference |
|---|---|---|---|
| gases at zero | 278.31 K | 278.81 K | +0.50 K |
| gases on | 284.03 K | 284.26 K | **+0.23 K** |
| warming by the gases | 5.72 K | 5.45 K | −0.27 K |

- Troposphere below 280 hPa: CORK is 0.3–0.6 K warmer (0.5–0.7 without the gases).
- Above 240 hPa CORK is 2.5–6 K warmer. Without the gases it was up to 8 K warmer at 40–200 hPa and
  3.5 K colder at 2.4 hPa. The shortwave has no ozone heating here, so this stratosphere is far colder
  than the real one (RRTMG 147 K at 2.4 hPa) and tests the longwave well outside its usual range.
- Final-step OLR: 240.23 (CORK), 242.26 (RRTMG). RRTMG's is 2.3 above the 240 absorbed. Whether that is
  a single-step fluctuation or a column not yet in balance was not checked, so 0.23 K is not
  known to be better than 0.50 K by more than that uncertainty.
