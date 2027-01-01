# Earth CORK tables: a small default, a high-resolution option, clouds and the missing gases

Branch `claude/earth-cork-kfit-a8856a`. Joy, 23 Dec 2026: CORK should run in a browser with reasonable accuracy and low cost, so the small table becomes the default and the 17-band one the high-resolution option; both should take clouds; and the gases the Earth tables lack should be added.

## Why the missing gases come before choosing the small table

The Earth LW table holds H₂O and CO₂; the SW table holds H₂O only. Neither has O₃, CH₄, N₂O or O₂. The JAX AMIP work measured the cost on six saved AMIP states (`scripts/experiments/cork_vs_rrtmg_amip_states.py` on `feature/jax-amip`). RRTMG was run with all gases, then with O₃, CH₄ and N₂O set to zero. Global means, zero minus all:

| | clear | cloudy |
|---|---|---|
| OLR (W m⁻²) | +11.8 | +10.0 |
| absorbed SW at the top (W m⁻²) | −4.4 | −5.8 |
| net SW at the surface (W m⁻²) | +5.3 | +4.4 |

- For comparison, the k-interpolation bias just fixed was about 5 W m⁻². CORK's OLR on the same states is 9.5 (clear) and 9.8 (cloudy) above RRTMG with all gases, and 2.7 (clear) and 0.5 (cloudy) below RRTMG with H₂O and CO₂ only. So the missing gases account for the LW gap, and the rest is small.
- Clear-sky SW heating falls from 5.1 to 0.5 K/day at 2.5 hPa and from 1.6 to 0.3 at 11 hPa. CORK has none there. An Earth run cannot hold a realistic stratosphere without ozone in the shortwave as well as the longwave.
- These numbers use RRTMG for the gases and the old LW table for CORK. They set the priority; the acceptance test is line-by-line.

What stays valid without these gases: every H₂O + CO₂ comparison made so far (line-by-line, and moist RCE against RRTMG with ozone at zero).

## Decisions

1. **The gases are runtime inputs, not baked in.** O₃, CH₄ and N₂O come from the state (`mole_fraction_of_ozone_in_air`, `..._methane_...`, `..._nitrous_oxide_...`, all in the registry). Ozone varies with height, so it cannot be baked in. For CH₄ and N₂O, a runtime amount keeps zero and doubling experiments possible, and AGENTS.md treats a gas amount as a state quantity.
2. **They are stored apart from the main k array.** Each has k(band, g, T, p) with no H₂O or CO₂ axis, only in the bands where it absorbs. The H₂O and CO₂ axes multiply the main array by 50–150, so the minor gases add little to the download, and the interpolation is bilinear. **The running H₂O + CO₂ builds stay valid if their band edges do.**
3. **Tables without these gases behave bit for bit as now,** and do not ask for the new inputs.
4. **At zero amount, a table with the gases gives the same fluxes as one without.** This is the reduction test.

The 1 Jun 2026 plan (`2026-06-01-cork-ozone-lw.md`, never executed) proposed the same additive ozone. This plan replaces it, with the shared line-by-line engine in place of linepyline.

## Risk: how the gases overlap within a band

Adding a minor gas's own k-distribution to the main one on the same g-points assumes that its strong lines sit where H₂O and CO₂ are strong. That is false in general, and it makes the band too transparent. Test these against line-by-line, per band, before building:

- (a) same-g addition of the gas's own k-distribution;
- (b) the minor gas averaged over the wavenumbers that fall in each g-point of the H₂O + CO₂ ordering, at a reference H₂O and CO₂;
- (c) in a band where the minor gas dominates (ozone at 980–1080 cm⁻¹), ordering by that gas.

If (b) depends strongly on the reference H₂O (likely for CH₄ and N₂O at 1180–1400 cm⁻¹), give that one band an H₂O axis, not the whole table.

### Overlap rule, as measured (23 Dec 2026)

None of (a), (b) and (c) is used. OLR error of the 14 × 3 layout with all three gases, W m⁻², RCE / MLS:

| rule | OLR error |
|---|---|
| (a) same g | +3.8 / +2.9 |
| (b) mean over each g-interval | −14.0 / −12.4 |
| (c) ordered by the minor gas, in every band | −47 (RCE) |
| **random overlap, sums re-sorted and averaged back onto the g-points** | **+0.8 / +0.05** |

The last is the rule SOCRATES uses. It takes each gas's lines as falling at random with respect to the others'. No band needs an H₂O axis for its minor gas.

### The high-resolution table gets 18 bands

With the gases, the 17-band table erred by +1.6 / +1.5 W m⁻² in OLR. An error of about +1 in the wide 1800–3250 cm⁻¹ band was there already, hidden by −0.5 to −0.8 at 1250–1400, which CH₄ and N₂O remove. The new edges above 1250 are 1320, 1400, 1800, 2100 and 3250 (`earth_high_res18_lw_gases.toml`).

## Tasks

### 1. Longwave gases in the line-by-line reference
- [x] Add O₃, CH₄ and N₂O lines (HITRAN, same profile, 100 cm⁻¹ cut) to `lbl_column.py`. (Done in `kfit_gases.py`.)
- [x] Run both Earth columns with ozone from `init_ozone`, CH₄ and N₂O at the values of the AMIP states: each gas alone, then all three. Compare each gas's change in OLR and surface down with RRTMG's.

### 2. Band layout of the small table, with gases and clouds included
- [x] Repeat the band and g-point screen with the three gases and the cloudy cases. Keep the 980 and 1080 cm⁻¹ edges, so ozone's 9.6 µm band is not diluted into the window.
- [x] Choose the overlap rule per band (see the risk above). **Random overlap in every band; see "Overlap rule, as measured".**
- [ ] Target, not yet confirmed by Joy: bands × g at or below about 40, under 1 MB with the gases, about 1 W m⁻² against line-by-line at the top and the surface on both columns.

### 3. Format, builder and runtime
- [x] Optional table variables for the minor gases; builder recipe keys; the component asks for a gas only if its table has it.
- [x] numba, Python and JAX paths. The JAX kernel refuses more than one gas today, and gives every gas the column air mass; the new path must use each gas's own amount.
- [x] Tests: old tables unchanged; the reduction test; gas doubling has the right sign; numba, Python and JAX agree.

### 4. Longwave clouds
- [x] Cherry-pick `066268ca`, `a5eab095`, `a7ca1362` from `feature/jax-amip`. Build cloud optics for both band layouts, let the user choose the file, and raise an error when its bands differ from the radiation's.
- [x] Check a low liquid cloud, a thin cirrus and an overcast deep cloud against a line-by-line column with spectrally resolved cloud absorption.

### 5. Build and check the longwave tables
- [x] Build the small and the 17-band table with the gases, and the 18-band one that replaces it.
- [x] For both: fluxes and per-band errors, heating rates to the model top, 2×CO₂, 2×CH₄ and zero-ozone forcing, all against line-by-line.
- [x] 500-day moist RCE for the small table with O₃, CH₄ and N₂O at zero in both schemes, so it compares with the earlier runs. (climt's defaults for CH₄ and N₂O are already zero, so the earlier runs were like for like.) (+0.50 K. A second run has the gases on in both schemes.)
- [x] Run time per call on the numpy path and with numba, cloud optics included.
- [x] **Stop: report to Joy.** Joy, 23 Dec 2026: the small table becomes the default, the 18-band one ships as the high-resolution option, and the shortwave work goes ahead.

### 5b. Ship the longwave tables (wired and committed; one check open)
- [x] `earth_lw` (14 bands × 3 g) is what `CorkLongwaveRadiation(optics="correlated_k")` uses when no table is named; `earth_high_res_lw` (18 × 8, `.npz` only, 17 MB) is the high-resolution one. `earth_low_res_lw` is unchanged, because the tour pages and the AMIP runs name it.
- [x] Cloud optics: `earth_default_cloud_optics` (the new default), `earth_high_res_cloud_optics` (now 18 bands), `earth_cloud_optics` (for `earth_low_res_lw`).
- [ ] **New test failure from this change:** `tests/spectral/cork/test_cork_front_end.py::test_every_linepyline_table_has_a_recipe`. It wants every shipped `.nc` to have a recipe in `scripts/spectral/recipes/cork/` whose stem is in the table's `source`. The two recipes are still in `scripts/experiments/spectral/kfit_recipes/` (`earth_lw_small42_gases.toml`, `earth_high_res18_lw_gases.toml`). Move them there under the shipped names and add them to the test's cases; `earth_lw.nc`'s `source` says `spectral:earth_lw_small42_fine`.
- [ ] Full suite: four failures are also on 023a97c7 (`test_seven_recipes`, the Emanuel Fortran parity with detrainment, two in `test_spectrum_table.py`). `test_modelling_tour.py` had at least four failures and was still running when the work paused; they have not been compared with 023a97c7. `test_pure_wheel_build.py` had not started. Output: `/private/tmp/claude-501/s/421395297952/scratchpad/suite/c.txt` (rerun both files if it is gone).
- [ ] Merge `origin/develop` (394 commits ahead) into this branch before changing the shortwave component: develop has a JAX shortwave (463917c8). Conflicts in 10 files, among them the longwave component, its JAX kernels, and the cloud optics. After the merge, `examples/amip/run.py` must pass `table="earth_cloud_optics"` to `CorkCloudOptics`, or it raises, because it pairs the default clouds with `earth_low_res_lw`.
- [ ] The 17 MB table goes into the wheel that browsers download (tracked package data were 29 MB before). Tell Joy; a download on demand, as for the SOCRATES files, would avoid it.

### 5c. The longwave response to each gas (24 Dec 2026)
- **Found:** doubled CH₄ added too much downward flux at the surface with `earth_lw`: 0.80 / 0.51 / 0.40 W m⁻² on the RCE / MLS / tropical columns, line by line 0.61 / 0.28 / 0.21.
- **Cause (`lw_gas_splits.py`):** the band 1080–1250 cm⁻¹. CH₄ absorbs only at its top, and random overlap spreads it over the whole band. More g-points don't help (3 g 0.40, 8 g 0.42, line by line 0.20 in that band).
- **Fix:** the edge moves from 1250 to 1210, and each band has its own g split, chosen on the RCE and MLS columns; the tropical column had no part in the choice. `earth_low_res_lw` has the same bands and splits, so one cloud table still fits both.

Built tables against line by line, W m⁻², old → new:

| | RCE | MLS | tropical |
|---|---|---|---|
| `earth_lw`, OLR today | +1.10 → +0.54 | +0.31 → −0.28 | +0.63 → +0.18 |
| `earth_lw`, surface today | +0.03 → +0.50 | +0.15 → −0.02 | +0.88 → +0.43 |
| 2×CH₄, surface | +0.19 → +0.04 | +0.23 → +0.07 | +0.19 → +0.04 |
| 2×CH₄, OLR | 0.00 → −0.01 | −0.11 → −0.20 | −0.11 → −0.22 |
| `earth_low_res_lw`, OLR | +0.32 → −0.06 | −0.52 → −0.33 | −0.45 → −0.11 |
| `earth_low_res_lw`, surface | +0.15 → +0.38 | +0.34 → −0.17 | +1.10 → +0.52 |

What got worse: the RCE surface flux, the OLR response to doubled CH₄ on two columns, and the effect of removing CH₄ altogether (OLR error on the RCE column +0.16 → +0.53, MLS +0.05 → +0.37). Heating rates are as good or better.

### 6. Shortwave (after the longwave report)
The shipped SW table is H₂O only, 3 bands from 3250 to 30000 cm⁻¹, rebinned from Chaverot's tables. Ozone's main heating is in the ultraviolet, above 30000 cm⁻¹, which the table does not cover.

State when paused, 23 Dec 2026:
- [x] Line-by-line reference written: `scripts/experiments/spectral/sw_lbl.py` (CORK's own two-stream solver at each wavenumber; H₂O, CO₂, O₃, O₂, CH₄, Rayleigh; 2000–57000 cm⁻¹; Lean's solar spectrum). Absorption of all five gases on both columns is cached in `spectral_build/sw_lbl/` (gitignored, 2.8 GB when complete).
- [ ] Next: `python scripts/experiments/spectral/sw_lbl.py flux`. **It has never been run**, so no shortwave flux exists yet. Check it against RRTMG on both columns and halve `DNU` on one case before trusting it.
- Data are in `~/github/other_libs/socrates_2511/data`: `gases/O3_110nm-1100nm.xsc` (read and spot-checked: 1.3e-17 cm² at 255 nm, 5.2e-21 at 602 nm), `gases/jpl_o2.xsc`, `solar/lean_12`. Not on disk: O₂ collision-induced absorption.
- Design ideas, none tested: H₂O on the main axis; CO₂, O₃, O₂ (and CH₄) as minor gases with random overlap, as in the longwave; k-distributions weighted by the solar spectrum, since the builder weights all wavenumbers equally; band-mean Rayleigh from `sources.rayleigh_air`.

Results, 23 Dec 2026 (branch merged with `origin/develop` first; the shortwave JAX kernel now follows a table's `k_interpolation`, which it ignored):
- [x] `sw_lbl.py flux` run on both columns, and checked with `sw_lbl_check.py`. Halving the grid spacing (MLS column) moves the fluxes by at most 0.022 W m⁻² and the heating by 0.007 K/day. Against RRTMG, for a zenith cosine of 0.25, 0.5 and 1 and albedo 0.15: 1.7–2.9 W m⁻² less leaves the top, 0.3–3.0 less reaches the surface, absorption differs by −1.3 to +1.5.
- **Explained, 24 Dec (`sw_co2_overlap.py`):** CO₂ seemed to absorb about twice as much as in RRTMG (RCE column, zenith cosine 0.5: 4.76 against 2.31 W m⁻²). The error is in RRTMG's atmosphere without CO₂, not in the reference.
  - "CO₂ absorbs" is the absorption with every gas minus that without CO₂. With every gas the two agree (99.20 and 99.37). Without CO₂, RRTMG absorbs more (97.06 against 94.44). With CO₂ alone they agree to 2 % (9.04 and 9.17), and SOCRATES's GA9 gives 4.72 for the difference.
  - 1.5 of the 2.45 is in RRTMG's band 820–2600 cm⁻¹ and 0.7 in 6150–7700. In the first, RRTMG adds water's and CO₂'s optical depth at the same g-point, each ordered by its own strength, with one sunlight per g-point (`taumol29`). So water's strongest absorption (6.3 µm) gets the sunlight of CO₂'s (4.3 µm), and takes it when CO₂ is gone.
  - Test: the line-by-line k(g) of water and CO₂ with that overlap and that sunlight absorb 3.52 with CO₂ and 3.52 without in 820–2600 cm⁻¹; RRTMG 3.54 and 3.51; the true spectra 3.83 and 2.32. On the two moister columns the same surrogate also removes CO₂'s effect, but absorbs 0.7–0.8 less than RRTMG. The 6150–7700 part is only shown to vanish when the gases are aligned; RRTMG's own treatment there (a table in the ratio of the two gases) was not taken apart.
  - Line wings (Voigt cut at 25 cm⁻¹, or the Perrin–Hartmann factor) change the 4.75 by 0.4. O₃ absorbs 11–14 % more than in RRTMG, and CH₄ 1.3 to 2.2 times as much; neither was looked into.
- **Mended 24 Dec (below); found with it: `earth_sw` absorbed about twice too much when CO₂ was doubled.** Extra absorption by the air, W m⁻², zenith cosine 0.5:

  | | line by line | SOCRATES GA9 | RRTMG | `earth_sw` |
  |---|---|---|---|---|
  | RCE | 1.37 | 1.30 | 0.88 | 2.43 |
  | MLS | 1.04 | 1.02 | 0.56 | 2.09 |
  | moist tropical | 0.97 | 0.97 | 0.51 | 2.06 |

  All of the excess is in the band 3250–7700 cm⁻¹ (2.35 against 1.18 in the RCE column). The layout was chosen at present-day CO₂, where the total is right.

  **Cause (`sw_co2_band.py`): resort-and-rebin on few g-points,** not random overlap in a wide band, as first guessed here. Extra absorption in that band on doubling CO₂ (RCE / MLS / tropical): line by line 1.18 / 0.89 / 0.84; random overlap with 32 g 0.90 / 0.71 / 0.66; with 6 g 2.37 / 2.03 / 2.02; water and CO₂ sorted together, 6 g, 0.86 / 0.73 / 0.66.

  **Fix:** CO₂ is an axis of the main k (`co2_vmr_grid`, 6 nodes, 10–10000 ppm), as in `earth_lw`, with new g splits per band (`sw_co2_layouts.py`). `earth_low_res_sw` was rebuilt the same way with 3 g. The built tables against line by line, W m⁻² (three columns, three sun angles; absorption gained at zenith cosine 0.5 in the order RCE / MLS / tropical):

  | | worst clear | worst cloudy | 2×CO₂ | worst heating below / above 100 hPa, clear, K/day |
  |---|---|---|---|---|
  | line by line | | | 1.40 / 1.06 / 0.99 | |
  | `earth_sw` (7 × 6) | 1.1 | 4.9 | 1.26 / 0.97 / 0.98 | 0.46 / 0.89 |
  | `earth_low_res_sw` (7 × 3) | 3.3 | 5.5 | 0.89 / 0.99 / 0.95 | 1.48 / 1.39 |

  With 3 g, errors of up to 10 W m⁻² in single bands cancel (3250–7700 against 7700–12850). On the six AMIP snapshots (global means; top / surface / air; `cork_earth_sw_amip_states.py`):

  | | clear | cloudy |
  |---|---|---|
  | RRTMG | 293.0 / 221.7 / 71.3 | 253.6 / 179.0 / 74.6 |
  | `earth_sw` | 293.7 / 221.4 / 72.4 | 255.4 / 180.8 / 74.6 |
  | `earth_low_res_sw` | 293.5 / 221.2 / 72.3 | 254.9 / 180.7 / 74.2 |

  Joy, 24 Dec: `earth_sw` is to be the default unless the small table is comparable. In the global means it is, and it costs a sixth of the time in JAX and half in numba, so `earth_low_res_sw` is the default. Its zonal-mean heating differs from RRTMG's by up to 0.24 K/day (`earth_sw` 0.17).
- [x] Band screen at the exact layer states (`sw_kfit_screen.py`), with H₂O as the main gas and CO₂, O₃, O₂ and CH₄ added by the runtime's random overlap. With every candidate band and 8 g the worst flux error is 1.2 W m⁻², so the overlap rule and band-mean Rayleigh hold. Weighting by wavenumber instead of sunlight heats the stratosphere up to 15 K/day too much when one band spans the UV.
- [x] Layout search (`sw_kfit_layouts.py`). Worst error over the two columns and three sun angles; clear sky; the same columns choose and measure:

  | bands × g | g-points | top up | surface down | absorbed |
  |---|---|---|---|---|
  | 7 × 4, split per band | 28 | 1.4 | 1.9 | 3.0 |
  | **7 × 6, split per band** | **42** | **1.2** | **1.6** | **1.1** |
  | 10 × 6, split per band | 60 | 0.4 | 1.2 | 1.0 |
  | 7 × 6, one split for all | 42 | 0.7 | 2.6 | 2.1 |
  | 12 × 3, split per band | 36 | 3.2 | 8.5 | 9.6 |

  7 × 6: edges 2000, 3250, 7700, 12850, 22650, 30000, 34000, 57000; splits (g, nodes below) 0.8/3, 0.5/3, 0.9/4, 0.9/2, 0.5/3, 0.95/4, 0.9/4. Not yet tested: clouds, a third column, interpolation in T, p and H₂O.
- What a 7 × 6 table needs in code: minor gases in the shortwave component (NumPy, numba, JAX), a `g_split` per band, sunlight-weighted k and Rayleigh in the builder, O₃ and O₂ cross-sections as an absorption source, a finer solar spectrum, and cloud optics for the new bands.

Built table, 23 Dec 2026 (`sw_table_check.py`; through the components, against line-by-line; RCE, MLS and a moist tropical column that played no part in the band choice):
- [x] Clear sky, zenith cosine 0.25, 0.5, 1: flux and absorption errors at most 1.5 W m⁻²; heating within 0.6 K/day below 100 hPa and 1.05 K/day between 1 and 100 hPa. The reference on the tropical column is within 3.8 W m⁻² of RRTMG.
- [x] Overcast, zenith cosine 0.25 and 1: at most 4.6 W m⁻² for 60 g m⁻² of 12 µm droplets, 3.6 for 20 g m⁻² of ice.
- **Rejected:** the thin average of the droplets' single-scattering albedo. In 3250–7700 cm⁻¹ droplets absorb strongly near 3 µm and weakly elsewhere, and one mean lets the whole band absorb: +29 to +38 W m⁻² for the 60 g m⁻² cloud with the sun overhead. With line-by-line gases and only the cloud averaged (`sw_cloud_average.py`), the error is +37 on the RCE column, so the k table is not to blame. SOCRATES's thick average gives +1.6. Splitting the band at 4000 cm⁻¹ and keeping the thin average leaves +9. Weighting by the sunlight that the vapour above lets through also works for low cloud (+2.7) but not for cloud at 480 hPa (+20).
- Remaining: with the thick average, a 200 g m⁻² liquid cloud still absorbs 13 W m⁻² too much (6 with a split at 4000 cm⁻¹).
- [x] `earth_default_cloud_optics` and `earth_high_res_cloud_optics` had the thin average in 3250–8000 cm⁻¹: +43 W m⁻² for the same cloud. Joy, 23 Dec: correct them. Both now use the thick average, for ice too: from 2 to 150 g m⁻² of ice it errs by at most 5.5 W m⁻² in absorption, the thin one by up to 35 (SOCRATES's own recipes average ice thin).
  Six AMIP snapshots (`cork_vs_rrtmg_amip_states.py`), global means in W m⁻²:

  | | thin | thick | RRTMG |
  |---|---|---|---|
  | shortwave cloud effect, top | −38.7 | −40.2 | −39.4 |
  | shortwave cloud effect, surface | −44.2 | −42.0 | −42.8 |
  | extra absorption by the cloudy air | 5.5 | 1.8 | 3.4 |

  So RRTMG lies between the two. The comparison also contains CORK's cloud-fraction scaling and `earth_low_res_sw`'s missing gases, so it does not rank the averages; the line-by-line test does.
- After the docs freeze: `docs/user-guide/cork_clouds.qmd` still says the table uses the thin average, and quotes −38.7.

- [x] Write an Earth SW recipe on the shared engine: H₂O, CO₂, O₃ and O₂, with at least one band above 30000 cm⁻¹. Ozone's UV and visible cross-sections are smooth, so one value per band may do; test that against a resolved column.
- [x] Use a finer solar spectrum. `sun.npz` has 26 points, too coarse to split the UV.
- [x] New SW bands need their own cloud optics.
- [x] Check absorbed SW at the top, surface SW and heating rates against a resolved column, then on the AMIP states against RRTMG. Six snapshots (`cork_earth_sw_amip_states.py`), global means in W m⁻²; "air" is what the atmosphere absorbs:

  | | clear: top | surface | air | cloudy: top | surface | air |
  |---|---|---|---|---|---|---|
  | RRTMG | 293.0 | 221.7 | 71.3 | 253.6 | 179.0 | 74.6 |
  | `earth_sw`, `earth_sw_cloud_optics` | 293.6 | 221.3 | 72.3 | 255.2 | 180.7 | 74.5 |
  | `earth_low_res_sw`, `earth_default_cloud_optics` | 287.3 | 233.3 | 54.0 | 247.1 | 191.3 | 55.8 |

  Global-mean heating is within 0.1 K/day of RRTMG at every level (`earth_low_res_sw`: 5 K/day too little at 2.5 hPa). With every cloudy layer overcast, `earth_sw` is within 0.4 W m⁻² at the top and the surface, so most of the 1.7–1.8 left with partial cloud is CORK's cloud-fraction scaling. Largest zonal-mean difference: 1.0 clear, 3.7 cloudy (surface).
- [ ] **Stop: report to Joy.**

## Not in this plan
- Halocarbons and O₂ in the longwave: 0.4 W m⁻² of clear-sky OLR in the same RRTMG test.
- Longwave cloud scattering and sampled cloud overlap.
- Replacing `earth_low_res_lw`, the tour pages, and PR #238.

## Joy's decisions and state, 23 Dec 2026 (supersedes the pause note where they differ)

- **No docs work or docs tests until the climt v1 release** (Joy). `tests/test_modelling_tour.py` and
  `tests/test_spectrum_table.py` are skipped; the tour pages still quote the old `earth_low_res_lw`.
- `earth_low_res_lw` is now the H₂O + CO₂ table (14 × 3); `earth_hifi_lw.toml` is kept as a
  recipe with no shipped table (`name = "earth_hifi_lw"`). Giri told in climt-paper-tasks#46.
  Full suite: only the four known failures, the wheel build, and linepyline's missing
  `numba_stats` in climt-dev.

- **`earth_high_res_lw` is downloaded on first use** (done). Release tag `cork-tables-v1`,
  cache `~/.cache/climt/cork`, code `climt/_core/release_files.py` (shared with SOCRATES) and
  `RELEASE_TABLES` in `optics/correlated_k.py`. **The release is not made yet**, so the
  download fails anywhere but on a machine with the file in its cache. The file is
  `spectral_build/release/earth_high_res_lw.npz`; compress it with
  `scripts/socrates_spectral_files/package_release_assets.py` and upload the `.xz`. Done 23 Dec 2026: https://github.com/CliMT/climt/releases/tag/cork-tables-v1 (not marked latest); a fresh download passes the checksum.
- **Recipes moved** to `scripts/spectral/recipes/cork/{earth_lw,earth_high_res_lw}.toml` (done).
- **Replace `earth_low_res_lw` if the new table is faster** (Joy; not done). Measured, 64 and
  2048 clear columns, 1 and 8 threads, ms per call:

  | | old | small, H2O+CO2 | `earth_lw` (with gases) |
  |---|---|---|---|
  | numba, 2048, 1 / 8 threads | 660 / 163 | 480 / 109 | 571 / 187 |
  | numba, 64, 1 / 8 threads | 17.6 / 5.5 | 14.2 / 4.4 | 16.6 / 6.6 |
  | JAX, 2048 | 171-177 | 103-104 | 338-339 |
  | JAX, 64 | 5.8-5.9 | 4.1 | 5.8-5.9 |

  So the like-for-like table, `spectral_build/kfit_small/earth_lw_small42_fine.nc`, qualifies;
  `earth_lw` does not. Steps:
  - [x] Copy it over `earth_low_res_lw.{nc,npz}` (source attribute, sha256 in MANIFEST); move
    `kfit_recipes/earth_lw_small42_fine.toml` to `recipes/cork/earth_low_res_lw.toml`. Keep
    `earth_hifi_lw.toml`: `test_cork_front_end.py` compares it with the old driver and
    `generate_tour_spectrum_table.py` reads it.
  - [x] Its bands are `earth_lw`'s, so `earth_default_cloud_optics` fits both: remove
    `earth_cloud_optics` and its uses. `examples/amip/run.py` on develop then needs no `table=`.
  - [ ] (after v1) `tests/test_spectrum_table.py` needs the tour's 56-band spectrum table to refine
    `earth_low_res_lw`'s bands: rebuild it for the new edges.
  - [ ] (after v1) Rerun `scripts/generate_tour_equilibria.py` (dry, moist, moist 2xCO2) and correct the
    numbers on the tour pages. 15 tour tests already fail on 023a97c7: the pages were not
    regenerated when the table was rebuilt (67882520).
  - [x] Tell Giri: AMIP longwave results move (the old table's OLR is up to 5.2 W m-2 too low).
- Wheel tests need the `build` package, which climt-dev lacks. With it, 3 pass and
  `test_wheel_metadata` fails on `cython` in the `dev` extra of `pyproject.toml`, not changed here.
