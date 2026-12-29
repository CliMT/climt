# Earth LW table: rebuilt vs old on the moist RCE column, against line-by-line (22 Dec 2026)

Why: the other session found moist RCE warmer against RRTMG with the rebuilt Earth table (surface +2.2 K) than with the old one (+0.7 K), and Joy kept the old table (51f8a2db on feature/implicit-surface-coupling). This note asks which table is right, using line-by-line from the shared engine on the same column.

Column: RRTMG's moist RCE column at day 200 (not yet in equilibrium: OLR 255 W m⁻² against 240 W m⁻² of prescribed surface SW; equilibrium takes about 427 days) from `debug_data/spectral_task10_rce/rce_moist_old_table.npz` (main checkout): T_s 283.55 K, 30 layers, q from RRTMG's run, CO₂ 376 ppm. Written as `columns_earth_rce.npz`. Line-by-line: `lbl_column.py --case earth_rce --recipe earth_hifi_lw [variant]`. CORK: the old table is 09b45e66 (develop) and the rebuilt one 5bb4ba02, both run on the same state.

| | OLR (W m⁻²) | surface down (W m⁻²) |
|---|---|---|
| RRTMG (the run's final step) | 254.76 | — |
| LBL, new recipe (all isotopologues, Voigt, CO₂ cut 100 cm⁻¹, no χ) | 253.78 | 210.48 |
| LBL, CO₂ cut 25 | 255.96 | 208.97 |
| LBL, Perrin–Hartmann χ on CO₂ | 256.12 | 208.81 |
| LBL, isotopologue 1 only | 255.62 | 209.14 |
| LBL, old settings (iso 1, cut 25, linepyline width and q conversion) | 258.05 | 207.50 |
| CORK old table | 253.68 | 210.86 |
| CORK rebuilt table | 248.70 | 214.30 |

Findings:

1. **The new line data are not the problem (tested).** The new recipe's line-by-line answer is within 1 W m⁻² of RRTMG on this column (253.8 against 254.8). The old settings are 3.3 W m⁻² more transparent than RRTMG.
2. **The new lines are right, and they make the table about 4.3 W m⁻² more opaque. That removes the error that was cancelling a k-fit bias of 4–5 W m⁻² present in both tables (identity).**
   - Rebuilt minus old CORK: 248.70 − 253.68 = −4.98 W m⁻² OLR.
   - Of that, the change of the line-by-line truth (new recipe minus old settings) is 253.78 − 258.05 = −4.27, about 86 %.
   - The change of fit bias is only −0.71: rebuilt CORK minus its own line-by-line is −5.08, and old CORK minus the old-settings line-by-line is −4.37.
   - So the old table matches the truth because its fit bias cancels the transparency of its old line list. On the Earth MLS column (report, section 2) it does the same: old table −1.8, rebuilt −5.2 W m⁻² OLR against the new line-by-line. (Wording corrected on 22 Dec after the other session's review.)
3. **Where the rebuilt table's fit bias sits** (TOA up, CORK minus new LBL, W m⁻²):
   - the CO₂ wing bands: 500–630 cm⁻¹ −1.20, 700–800 −1.32, 630–700 −0.26;
   - 350–500 −1.10 (H₂O rotation);
   - 800–980 −0.68;
   - 1250–1400 −0.72.

   The 1800–3250 band is +1.1 high in both tables. The old table's per-band errors reach ±1.6 W m⁻², and they cancel in the sum.
4. **The decision to keep the old table is right for now.** On both Earth columns it is closer to the best line-by-line answer, by about 3–5 W m⁻² of OLR, though by compensation.
   - The fix belongs in the Earth table's fit, which the rebuild did not change: 14 bands, 8 g-points, decoupled H₂O continuum on a log-X axis, runtime CO₂ axis.
   - Candidates (untested): the decoupled continuum's overlap with the CO₂ wing bands at moist X_H₂O nodes; the CO₂-axis interpolation at 376 ppm; the g-point fit in the wing bands.
5. **The truth itself is uncertain by about 2 W m⁻²:** a χ factor or a 25 cm⁻¹ CO₂ cut-off raises the line-by-line OLR by 2.2–2.3. RRTMG lies between the Voigt-100 and χ answers.
