# A small default Earth LW table for CORK, with clouds (23 Dec 2026)

Branch `claude/earth-cork-kfit-a8856a`. No shipped table is replaced and PR #238 is untouched.
Joy decides the default. The proposal: the 17-band × 8-g table becomes `earth_high_res_lw`, and
the 14-band × 3-g table below becomes the default, keeping the name `earth_low_res_lw`.

## The picture

Run time goes as bands × g: the k lookup and the two-stream run once per g-point per layer.
Download size goes as bands × g × (number of T, p, H2O and CO2 nodes). Three separate things limit
the accuracy of a small table, and each was measured on its own:

1. **The band and g layout.** Measured in the exact state: κ at each layer's own state, no table.
2. **Interpolation between coarser grid nodes.** Measured one axis at a time.
3. **Clouds.** CORK adds one band-mean cloud optical depth to every g-point. Measured against
   line-by-line with three overcast clouds, and by splitting the window band with everything else
   fixed.

- **Null:** the 17 × 8 table through the real component, −0.02 / +0.10 W m⁻² (RCE) and
  −0.31 / +0.48 (MLS), OLR / surface down. All numbers below are CORK minus line-by-line.
- **Payoff:** a table that costs half as much without numba (Pyodide) and is 3× smaller than the
  shipped one, at line-by-line accuracy of about 0.7 W m⁻². The test that could have failed is the
  500-day moist RCE against RRTMG (end of this note).

## Trade-off

The references are line-by-line on the same layers, D = 1.66, for the moist RCE and McClatchey MLS
columns. Cloud cases are overcast:
- low liquid: 800–900 hPa, 20 g m⁻², r = 12 µm;
- thin cirrus: 200–300 hPa, 5 g m⁻², DE = 50 µm;
- deep: liquid 600–950 hPa at 200 g m⁻², plus ice 200–550 hPa at 100 g m⁻².

The cloud reference adds SOCRATES's monochromatic absorption at every wavenumber.

| table | bands × g | .nc / .npz MB | ms per column, numba / no numba | worst clear broadband error | 2×CO₂ TOA forcing error, RCE / MLS | worst cloud radiative effect error (cloudy − clear) | same, low cloud, MLS surface |
|---|---|---|---|---|---|---|---|
| shipped `earth_low_res_lw` | 14 × 8 = 112 | 4.36 / 4.07 | 1.9 / 31 | −5.2 (MLS OLR) | +0.15 / −0.15 | −4.4 | −2.0 |
| `earth_high_res_lw` (17-band fix) | 17 × 8 = 136 | 17.3 / 16.1 | 2.4 / 47 | +0.48 (MLS surface) | −0.01 / −0.03 | −0.74 | −0.33 |
| small36_fine | 12 × 3 = 36 | 1.18 / 1.10 | 1.7 / 14 | −0.69 (MLS OLR) | +0.25 / +0.07 | +1.19 | +1.19 |
| **small42_fine (recommended)** | **14 × 3 = 42** | **1.38 / 1.28** | **1.9 / 16** | **−0.67 (MLS OLR)** | **+0.23 / +0.08** | **+0.39** | **+0.05** |

Notes on the columns:
- Broadband and forcing errors are through the real component (`kfit_component_check.py`), in W m⁻².
- The line-by-line 2×CO₂ forcing is 5.51 (RCE) and 3.32 W m⁻² (MLS), instantaneous at TOA. The
  other session's 5.12 (RRTMG) and 4.83 (old table) are on another column and cannot be compared
  directly. On these columns the old table is within ±0.15.
- Cloud radiative effect errors are through the tables (`kfit_clouds.py table`).
- Times are for one 30-level column with clouds in the state (`kfit_timing.py`), clear for small36.
  The no-numba time is `NUMBA_DISABLE_JIT=1`, as on Pyodide. On 64 columns it is 31, 47 and
  15.7 ms per column (old, 17-band, small42), so it scales with the number of columns.
- With numba, one column is overhead-bound (about 1.7 ms whatever the table). On 64 columns it is
  6.1, 11.3 and 4.6 ms per call.
- CorkCloudOptics adds 0.9 ms per call, whatever the table, numba or not (it is NumPy).
- ln k costs +18 % of the no-numba time: small42 forced to linear k is 13.7 ms against 16.1.

Other checks of small42_fine:
- **Per-band errors.** The sums of |per-band error| are the same as the 17-band table's: 2.4 / 3.4
  (RCE) and 2.8 / 1.2 (MLS), against 2.4 / 3.4 and 2.8 / 1.4. So it does not buy its broadband
  accuracy with more cancellation. Its largest band error is 250–420 cm⁻¹ at TOA: −0.8 (RCE) and
  −1.1 W m⁻² (MLS).
- **Heating.**
  - 90–160 hPa: within 0.03 (RCE) and 0.07 K/day (MLS).
  - Below 550 hPa: within 0.34 K/day (−0.34 at 583 hPa, RCE), against 0.06 for the 17-band table.
  - Weak point: the warm MLS stratopause. At 2.4 hPa the error is +1.6 K/day (17-band table +1.0),
    and at 10 hPa +0.8 (−0.15). It is the same in the exact state, so it comes from three g-points
    for the CO₂ band centre, not from the grids. The RCE column's cold top does not show it.

## What each limit cost, and what fixed it

**1. Layout (exact state).** A greedy merge from 26 bands, with swap refinement, gave a frontier:

| cost | layout | worst broadband error, W m⁻² |
|---|---|---|
| 24 | 8 bands × 3 g | 1.1 |
| 36 | 12 bands, 2 + 1 split g | 0.5 |
| 40 | 10 bands × 4 Gauss–Legendre g | 0.9 |
| 52–56 | 13–14 bands × 4 g | 0.5 |

- The "2 + 1 split" puts two Gauss–Legendre nodes on g < 0.9 and one on the strong-line tail.
- A Planck fraction per g-point (own or one reference ordering) cut the per-band sums but moved
  broadband OLR by −0.9. Not adopted.
- A transmission-matched k per g-point was better at TOA and worse at the surface. Not adopted.

**2. Grids (tested).** The first small tables used 60 K steps in T and half decades in H₂O. They
were 1 W m⁻² worse at the MLS surface through the table than in the exact state (small42: +1.19
against +0.12). Interpolating one axis at a time, with ln k and everything else exact, gives that
axis's share:

    MLS surface:  T +0.47,  H₂O +0.66,  CO₂ +0.12,  p −0.05   (sum +1.2)

ln k is still curved in T, and in ln X_H₂O, over those steps in a moist boundary layer. The fix:
- T: 20–40 K over 160–360 K, giving 9 nodes;
- H₂O: quarter decades over 10⁻³ to 3 × 10⁻²;
- CO₂: one node fewer, 10 to 10⁴ ppm.

That cuts the four shares to +0.08 / +0.12 / +0.12 / −0.05, and the built table's MLS surface error
to +0.02 through the component (+0.34 in the harness, which also runs 0.3 above the component
at the MLS surface for the 17-band table). It costs 40 % more bytes (0.98 → 1.38 MB).

**3. Clouds (tested).** With one 800–1250 cm⁻¹ window band (small36), the low liquid cloud's surface
radiative effect in the MLS column is too large by 1.2 W m⁻². Splitting the window at 980 and 1080
cm⁻¹, with nothing else changed, brings it to:
- +0.05 through the table (small42);
- +0.24 in the exact state, against +1.33 unsplit.

The thin cirrus (optically thin) and the deep cloud (black) barely notice. Only the semi-transparent
cloud does.

This is not a general rule about the window. The table-optimizer session's best clear-sky layout
(10 bands × 4 Gauss–Legendre g, one 800–1250 band) has an MLS low-cloud surface error of only +0.11.
Splitting its window at 980 makes that error −1.1. Its deep cloud is 1.3 W m⁻² off at TOA, where
small42 is 0.4 (`clouds_screen_optimizer.json`, exact state).

So no single mechanism was found. How a layout handles a semi-transparent cloud depends on its g
quadrature and its neighbouring bands, and a clear-sky score does not see it. A layout search
should score the three cloud cases too. Splitting the window is what fixes the 3-g layout here,
nothing more general.

One guess, untested: liquid absorption falls from 72 to 49 m² kg⁻¹ across 800–1250 cm⁻¹ (band
mean 57), and CORK adds the band mean to every g-point. So the cloud's error depends on how that
mean meets the gas's g-points in each layout.

**Overlap (tested, not a table property).** For half cover the error is +8 to +12 W m⁻² at the
surface for every layout, the 17-band one included. The same cloud in one layer gives ±0.1. So the
cause is CorkCloudOptics's per-layer emissivity scaling. Across the three layers of one cloud it
acts as random overlap: the transmission is Π(1 − f ε_i), where one contiguous cloud with maximum
overlap transmits (1 − f) + f Π(1 − ε_i). The first is smaller, so the effective cover is too
large. This is the known "scaling, no McICA" limit. A partly cloudy deep layer will be too opaque
whatever table is used.

## 500-day moist RCE against RRTMG

Same script and settings as the earlier runs: `rce_moist_cork_vs_rrtmg.py --days 500`, no O₃.
RRTMG gives T_s = 278.31 K.

| CORK table | T_s − RRTMG | OLR | tropopause | surface q |
|---|---|---|---|---|
| shipped (old) | +1.03 K | | | |
| 17-band fix | +0.62 K | 243.37 | 196 hPa, 179.4 K | 1.339 g/kg |
| **small42_fine** | **+0.50 K** | 243.25 | 196 hPa, 178.7 K | 1.271 g/kg |

RRTMG has OLR 244.01, its tropopause at 157 hPa and 167.6 K, and surface q 1.261 g/kg.

The small table lands where the 17-band one does, so the cheaper layout costs nothing in the
equilibrium. The remaining +0.5 K is consistent with line-by-line being about 1 W m⁻² more opaque
than RRTMG on this column (the earlier finding). Like the 17-band run, the diagnosed tropopause is
lower and warmer than RRTMG's.

The process exited with a segfault (code 139) after saving its final state and figures, at
interpreter teardown. The summary is in `rce_small42_fine_500d_summary.txt`.

## Cloud optics per band layout

- `scripts/cork_cloud_optics/build_table.py` takes `--longwave-table`, `--shortwave-table`, `--name`
  and `--out`. The defaults rebuild the shipped `earth_cloud_optics` exactly (every array equal, checked).
- `CorkCloudOptics(table=...)` takes a shipped name or a `.npz` / `.nc` path. New files:
  - `earth_high_res_cloud_optics` (17 bands);
  - `earth_small42_cloud_optics` (to become the default's file if small42 is shipped).
  `earth_cloud_optics` stays the default.
- Band mismatch, following AGENTS.md (no component reads another's attributes):
  - `CorkLongwaveRadiation` reports its edges as diagnostics, `longwave_band_lower_wavenumber` and
    `longwave_band_upper_wavenumber`.
  - `get_default_state` fills them from a component's `longwave_band_wavenumber_limits`, as it
    already does for band counts.
  - `CorkCloudOptics` reads them and raises `ValueError` if they differ from its table's, also at
    an equal band count. NaN (no radiation in the list) is not checked; traced values under
    `jax.jit` are not either.
  - The edges' default comes from its own init component, so saved states (the tour equilibria)
    are not affected.
- Known limits, not fixed:
  - absorption only in the LW, no scattering;
  - overlap by scaling with cloud fraction, no McICA (see above);
  - ice absorption below 400 cm⁻¹ is about 2× GA9's for small crystals;
  - the SW is not rebuilt.

## Assumes 14 bands or the current table (not changed)

- **Docs and tour.**
  - docs/modelling-tour pages 01, 03, 04, 05, 06 (lines 524, 543), 07 (323), 09 (38–49, 146),
    11 (150), 12;
  - `_data/README.md` (72, 85);
  - `_tour/tables.py` (14-band FALLBACK);
  - docs/radiative-transfer/performance.qmd (line 17: 14 bands, 8 g, 52.9 µs per column).
- **Notebooks.** examples/cork_vs_rrtmg.ipynb, k_distribution_demo.ipynb,
  spectral_radiation_anatomy.ipynb.
- **Data and scripts.**
  - climt/_data/cork/correlated_k/MANIFEST.md;
  - scripts/generate_tour_equilibria.py, generate_tour_spectrum_table.py;
  - benchmarks;
  - the cloud optics default `earth_cloud_optics` (14-band edges).
- **Tests.**
  - test_cork_lw.py 228–237 (14 bands);
  - test_modelling_tour.py (LOW_RES, line 184 `14 if FALLBACK else 56`);
  - test_default_state_band_count.py;
  - test_pure_wheel_build.py 84–85 (ships earth_low_res_lw.nc/.npz);
  - test_correlated_k_npz.py, test_jax_dispatch.py, test_rrtmg_comparison.py,
    test_cork_diffusivity.py, test_cork_lw_jax_integration.py;
  - tests/spectral/cork/test_cork_front_end.py.

Shipping small42 under the old name changes every tour number that depends on the LW. The tour
equilibria must be regenerated then. (On this branch, as at its base b2655093, 16 tour tests and
the pure-wheel build already fail: the shipped equilibria are stale.)

## Merging with feature/jax-amip

The cloud optics commits were cherry-picked, not merged. A trial merge of feature/jax-amip conflicts
in `cork/lw/kernels_jax.py` and `cork/optics/correlated_k_jax.py`, because of the ln-k and
Planck-grid changes here.

## Files

Scripts:
- `scripts/experiments/spectral/kfit_screen.py` (layouts, tables);
- `kfit_clouds.py` (cloudy reference);
- `kfit_axis_attribution.py --grid small|small_a|small_b`;
- `kfit_build_small.py`, `kfit_timing.py`, `kfit_component_check.py` (now also 2×CO₂).

Recipes: `kfit_recipes/earth_lw_small{36,40,42,56}{,_fine}.toml` and `earth_high_res_lw.toml`.
Tables (not committed, rebuildable): `spectral_build/kfit_small/`, `spectral_build/kfit_fixed/`.

Results in `debug_data/spectral/kfit/`:
- small_tables_eval.txt (coarse grids);
- small_fine_tables_eval.{txt,json};
- clouds_screen.json, clouds_screen_optimizer.json, clouds_tables{,_hr}.json, clouds_fine_tables.{txt,json};
- axes_earth_{mls,rce}_small.{csv,log};
- timing_*.csv, component_check.csv;
- rce_small42_fine_500d_summary.txt, rce_moist_small42_fine_500d.npz.
