# SOCRATES spectral-file builder: validation (Task 9, pass 1)

Date: 14 Dec 2026. Files compared: `earth_ga9_lw`, `earth_ga9_sw`, `trappist1e_lw17`, `trappist1e_sw42` (rows added 14 Dec, 14:32) and `mars_sw42`. `mars_lw17` was still building, so its rows say **pending**. To fill them in, see "Running the pending rows" at the end.

## The core finding

Where our files miss the targets, the cause is mostly the absorption data or line settings that the recipe was given. One part of the Earth LW miss, about 1.4 of 8.0 W m⁻² at the surface, comes from the k-distribution method itself. That method is Ccorr_k's reuse of line weights for the H₂O self continuum (`-lw`), which we port faithfully (§1a).

- Our k-terms reproduce line-by-line (LBL) transmission from their own line data. The RMS error in band-mean transmission is ≤ 0.009 in every line band tested. The exception is the Earth LW band-5 self continuum: RMS 0.011 at 296 K and 0.013 at 260 K, largest error 0.033 and 0.041, with absorptance 9 % low at weak paths (§1a).
- The overlap check passes below 0.1 p_s in every file.
- Each miss traced so far disappears when one absorber is replaced by the reference file's version of it, by swapping k-terms or removing a continuum:

| miss | cause | status |
|---|---|---|
| Earth LW surface down −8.0 W m⁻² | H₂O self continuum, two parts: (1) data, MT_CKD 4.3 (the spec's choice) is weaker than GA9's CAVIAR in the window, about −6.6 W m⁻²; (2) our fit, the self continuum reuses H₂O's g-interval weights (Ccorr_k `-lw`), which puts the band-5 band-mean k 9 % below MT_CKD, about −1.4 W m⁻² | (1) **tested** (counterfactual); (2) mechanism **tested** (weight ladder, `contfit`), flux share **supported** (scaled-file counterfactual) |
| Earth LW upper-stratosphere cooling 3.5 K/day weak at 1 hPa (+10 K in RE) | CO₂ band 4 (590–750 cm⁻¹): linepyline's line data hold only the main isotopologue | **tested**: rebuilding band 4 with all 12 isotopologues closes 87 % of the band-4 cooling gap; the rest (≤ 13 %) is GA9's Wenyi scaling and other line-data differences |
| TRAPPIST 1 bar CO₂ (Ben2, Hab2): OLR +5.6 / +4.5, surface down −9.0 / −3.8 W m⁻² | CO₂ line k-terms in the bands either side of 15 µm. Ours follow Giri's script (100 cm⁻¹ line cut-off), while Giri's compiled file matches a ~300 cm⁻¹ cut-off | **tested** (swap + LBL at both cut-offs); why Giri's compiled file differs from his script is **suspected** |
| RE troposphere miss on the dry TRAPPIST Ben1 column (Ben2's miss is the cut-off, row above), with heating errors ≤ 0.015 K/day | weak radiative damping: the equilibrium shift is −J⁻¹ ΔH | **tested** (the linear response reproduces the full Ben1 RE shift to 0.07 K, and every column's to ≤ 0.6 K) |

Conventions used in every comparison:

- Both files use SOCRATES's default overlap, `k_eqv_scl`. Exact random overlap (`ip_overlap_random`) of the same file is the reference for the overlap check.
- Each column passes its own `r_gas` and `c_p`: air 287.05 / 1004, CO₂ 188.9 / 840.
- The TRAPPIST N₂ columns (Ben1, Hab1) use N₂ values, 296.8 / 1039, following r_gas = R*/M̄. The brief lists only the air and CO₂ values, so this is an extension.
- Spec targets stated at 10 hPa and 100 hPa are applied at 0.01 p_s and 0.1 p_s.
- "10 % of the exact value" is taken of max(|exact|, 0.1 K/day), so that bands with near-zero heating do not count.
- Ours-vs-reference differences under exact random overlap equal the `k_eqv_scl` ones to ≤ 0.05 W m⁻² (`compare_fluxes.json`), so only `k_eqv_scl` is tabulated.

Scripts are in this directory. Output goes to `debug_data/socrates_spectral/task9/` (json and logs) and to `debug_data/socrates_spectral/figures/`.

## 1. Clear-sky fluxes on the standard columns (`compare_fluxes.py`)

Targets (spec): TOA and surface net flux within 2 W m⁻² (LW) or 2 % (SW) of the reference, and heating rate within 0.3 K/day below 0.01 p_s.

| file | column | TOA up ours / ref | Δ TOA net | Δ sfc down | Δ sfc net | HR max abs Δ below 0.01 ps (K/day) | HR RMS Δ | flux target | HR target |
|---|---|---|---|---|---|---|---|---|---|
| earth_ga9_lw | earth_mls | 283.73 / 282.53 | -1.21 | -7.96 | -8.05 | 0.31 (997 hPa) | 0.77 | **no** | **no** |
| earth_ga9_sw | earth_mls | 88.16 / 88.03 | -0.13 | +0.59 | +0.41 | 0.08 (14.3 hPa) | 0.10 | yes | yes |
| trappist1e_lw17 | trappist_ben1 | 224.91 / 225.52 | +0.61 | +1.30 | +1.30 | 0.01 (312 hPa) | 0.01 | yes | yes |
| trappist1e_lw17 | trappist_ben2 | 160.48 / 154.85 | -5.63 | -9.03 | -9.03 | 0.08 (984 hPa) | 0.03 | **no** | yes |
| trappist1e_lw17 | trappist_hab1 | 194.74 / 195.43 | +0.69 | +0.91 | +0.91 | 0.02 (696 hPa) | 0.01 | yes | yes |
| trappist1e_lw17 | trappist_hab2 | 139.88 / 135.41 | -4.47 | -3.82 | -3.82 | 0.03 (952 hPa) | 0.01 | **no** | yes |
| trappist1e_sw42 | trappist_ben1 | 53.11 / 53.11 | -0.00 | +0.00 | +0.00 | 0.00 (38 hPa) | 0.00 | yes | yes |
| trappist1e_sw42 | trappist_ben2 | 39.27 / 39.27 | +0.00 | -0.00 | -0.00 | 0.00 (69.8 hPa) | 0.06 | yes | yes |
| trappist1e_sw42 | trappist_hab1 | 40.52 / 40.39 | -0.13 | +0.36 | +0.27 | 0.01 (984 hPa) | 0.01 | yes | yes |
| trappist1e_sw42 | trappist_hab2 | 31.05 / 30.98 | -0.07 | +0.19 | +0.14 | 0.01 (984 hPa) | 0.06 | yes | yes |
| mars_lw17 | mars_dry, mars_wet | pending — file not built yet | | | | | | | |
| mars_sw42 | mars_dry | 36.70 / 36.60 | -0.10 | +0.31 | +0.23 | 0.77 (0.0738 hPa) | 18.64 | yes | **no** |
| mars_sw42 | mars_wet | 36.63 / 36.53 | -0.09 | +0.31 | +0.23 | 0.77 (0.0738 hPa) | 18.64 | yes | **no** |

Earth against RRTMG uses the same gases. N₂O and CFCs are zero, and the surface emissivity is 1:

| file | column | file − RRTMG | Δ TOA net | Δ sfc net | Δ sfc down | HR max abs Δ below 0.01 ps | HR RMS Δ |
|---|---|---|---|---|---|---|---|
| earth_ga9_lw | earth_mls | ours | -2.09 | -7.83 | -7.85 | 0.41 (11.6 hPa) | 1.04 |
| earth_ga9_lw | earth_mls | ref | -0.88 | +0.22 | +0.11 | 0.18 (284 hPa) | 0.30 |
| earth_ga9_sw | earth_mls | ours | -0.05 | +0.43 | +0.62 | 0.08 (11.6 hPa) | 0.14 |
| earth_ga9_sw | earth_mls | ref | +0.09 | +0.02 | +0.03 | 0.04 (51.2 hPa) | 0.06 |

GA9 and RRTMG agree in the surface downward flux (+0.11 W m⁻²); their TOA net differs by 0.88 W m⁻². The Earth LW surface miss is ours alone.

Figures: `fluxes_<recipe>_<column>.png`. Each shows heating rates, the ours − reference difference, the worst overlap band, and the per-band TOA and surface differences.

### 1a. Earth LW surface: the H₂O self continuum (data tested; fit share supported)

99 % of the surface deficit (−7.9 of −7.96 W m⁻²) is in GA9 bands 5–7 (800–1330 cm⁻¹): −5.4, −1.4 and −1.1 W m⁻².

- **The self continuum causes it (tested).** Remove the H₂O self continuum from bands 2–8 of *both* files (`compare_kdist.py nocontinuum`). The ours − ref surface-down difference goes from −7.96 to +2.43 W m⁻², and band 5 goes from −5.37 to +1.40. The self continuum adds 26.3 W m⁻² to the surface downward flux in our file and 36.6 W m⁻² in GA9.
- **Band-mean k** (`selfcont`, 296 K; ratio to the Planck-weighted MT_CKD 4.3 mean over the same band grid):

  | band | ours / MT_CKD | GA9 (CAVIAR) / MT_CKD |
  |---|---|---|
  | 5 | 0.91 | 1.15 |
  | 6 | 0.99 | 1.41 |
  | 7 | 1.01 | 0.99 |

  At 260 K: ours 0.90 and GA9 1.22 in band 5; ours 0.98 and GA9 1.33 in band 6.

Two things separate us from GA9 in band 5: GA9's continuum data are 15 % stronger, and our file is 9 % below its own data.

- **Why our band 5 is 9 % below MT_CKD (tested).** In band 5 at 296 K, our transmission misses the line-by-line MT_CKD by up to 0.033, and the weak-path absorptance is 9 % low: 0.0085 against 0.0094 at u = 10⁻² kg² m⁻⁵ (`compare_kdist.py transmission … --lbl`). `compare_kdist.py contfit` splits the band-mean k (m⁵ kg⁻²) into steps:
  - MT_CKD mean: 0.941.
  - Grey k per g-interval with each interval's own Planck weight: 0.935, so the grey fit loses 0.6 %.
  - The same k with the weights of the H₂O line fit: 0.855. This is the file.

  The recipe sets `use_line_weights_of = "H2O"`, as Giri's `-lw` scripts do. The fit re-sorts the continuum k, cuts it at H₂O's interval indices, and writes H₂O's weights, as Fortran `ck_fit_k` does (corr_k_single.f90). SOCRATES then adds continuum slot j to H₂O's term j with H₂O's weight (radiance_calc.F90:1484–1500). The weight of a slot's own continuum points differs from H₂O's weight. Here the weak slots get too much weight: slots 1–2 (k 0.36 and 0.53) carry 0.40 of the weight against a true 0.31.
- **How much flux that costs (supported).** Our band-5 lookup was scaled at each temperature to the MT_CKD band mean (×1.05–1.14, slots kept). The surface-down difference to GA9 goes from −7.96 to −6.58 W m⁻², and band 5 from −5.37 to −3.99. So about 1.4 W m⁻² of the deficit is our fit and about 6.6 W m⁻² is the choice of continuum data. The scaling fixes the band mean, not the slot weights, so 1.4 is an estimate.

The choice of MT_CKD (spec, confirmed by Joy on 14 Dec 2026) is a **data choice, not a builder error**. The −1.4 W m⁻² from weight reuse is **not a coding error either**: it is what Ccorr_k's `-lw` does, and it applies to every recipe whose H₂O self continuum reuses the H₂O weights: all six (`use_line_weights_of = "H2O"` in earth_ga9_lw.toml:69, earth_ga9_sw.toml:85, trappist1e_lw17.toml:54, trappist1e_sw42.toml:49, mars_lw17.toml:54, mars_sw42.toml:70; also earth_ga9_lw_iso). Giri's TRAPPIST and Mars scripts pass the same `-lw` flag (recipe comments at trappist1e_lw17.toml:51, trappist1e_sw42.toml:46, mars_lw17.toml:51, mars_sw42.toml:67); that his compiled files used it is **supported**, not checked (cf. §1d). GA9 itself stores CAVIAR self in legacy block 9, without `-lw`. Whether to keep this behaviour is an open decision.

> **Known bias of the Earth LW file (H₂O self continuum).** Against GA9 (CAVIAR), our Earth LW file gives about 8 W m⁻² less downward longwave at the surface of a mid-latitude summer column, and its radiative equilibrium surface is about 2.6 K colder. About 6.6 W m⁻² comes from MT_CKD 4.3 being weaker than CAVIAR in the window (tested by counterfactual). About 1.4 W m⁻² comes from the self continuum reusing the H₂O g-interval weights, which puts band 5's band-mean k 9 % below MT_CKD (mechanism tested; flux share from a scaled-file counterfactual). RRTMG gives the same surface-down deficit, −7.9 W m⁻², so the file is low against both established schemes. Why RRTMG's continuum is stronger than MT_CKD 4.3 in the window was not checked. The bias is largest for moist, warm columns.

The remaining +2.4 W m⁻² is what is left once the self continuum is removed from both files. It comes from the foreign continuum (MT_CKD vs CAVIAR) and the lines; these were not separated.

### 1b. Earth LW upper stratosphere: CO₂ band 4 and the missing isotopologues (tested)

Above 10 hPa our file cools less than GA9: by 3.5 K/day in total at 1.1 hPa, and by up to 4.26 K/day in band 4 alone (the largest band-4 difference over levels above 0.01 p_s, not the value at 1.1 hPa). These differences lie outside the spec's heating target, which applies below 10 hPa, but they set the RE stratosphere (§3).

- **Knockout of CO₂.** Mean band-4 CO₂ cooling above 10 hPa:

  | file | cooling |
  |---|---|
  | ours | −5.93 K/day |
  | GA9 | −7.36 K/day |

  Ours is 19 % weaker.
- **Swap of k-terms.** Our file with GA9's band-4 CO₂ terms: the band-4 heating difference falls from 4.26 to 0.04 K/day. So the band-4 CO₂ terms carry the whole difference.
- **Our terms reproduce our lines.** At 100 Pa and 260 K, our band-4 transmission matches the line-by-line transmission from the same lines with RMS 0.0004.
- **Rebuild with all isotopologues (the counterfactual).** linepyline's CO₂ lines are isotopologue 1 only. `earth_ga9_lw_iso` takes band-4 CO₂ lines from HITRAN 2024 with all 12 isotopologues, through `source_by_band`. The extra isotopologues add 1.6 % of the band intensity. Every other fit is identical to `earth_ga9_lw`; the cache shows only CO₂ band 4 refitted. The rebuilt terms match the all-isotopologue line-by-line transmission with RMS 0.0006.

  | quantity | ours (main isotopologue) | ours (all isotopologues) | GA9 |
  |---|---|---|---|
  | band-4 CO₂ cooling, mean above 10 hPa | −5.93 K/day | −7.17 K/day | −7.36 K/day |
  | band-4 heating difference vs GA9, max above 0.01 p_s | 4.26 K/day | 0.59 K/day | – |
  | total heating difference vs GA9 at 1.1 hPa | 3.52 K/day | 0.38 K/day | – |

  The isotopologues close 87 % of the band-4 cooling gap.
- **What is left.** At most 0.19 K/day mean, 13 % of the gap. GA9 uses its own tabulated scaling in this band (`ip_scale_wenyi`, `scale_absorb.F90:238-257`), and line mixing and HITRAN version differences may also contribute. These were not separated.

  Figure: `kdist_lbl_checks.png`, last two panels.

### 1c. Earth SW (meets the targets)

The band-1 (UV) heating difference at 1.1 hPa is 0.39 K/day, against about 12 K/day of O₃ heating there. Swapping band-1 terms from GA9 into our file splits it:

| swap | difference left |
|---|---|
| O₃ | 0.10 K/day |
| O₂ | 0.30 K/day |
| O₃ + O₂ | 0.00 K/day |

So about 0.29 K/day comes from our O₃ cross-section terms and 0.10 K/day from our O₂ UV lines. GA9's single band-1 O₂ term absorbs nothing (knockout: 0.000 K/day). Both causes are **tested by swap**. Within O₃, the cross-section data (ser_bdm) and resolution (0.005 vs 0.01 cm⁻¹) were not separated.

The earlier Task 8 figure (1.19 K/day at 336 Pa) came from a column with a higher top.

### 1d. TRAPPIST 1 bar CO₂: line cut-off (tested; the reason for Giri's file is suspected)

On Ben1 and Hab1 (400 ppm CO₂ in N₂) every target is met. On Ben2 (1 bar CO₂) the deficit sits in bands 4, 5, 6, 8 and 9 (400–570 and 750–1110 cm⁻¹), the far wings of the 15 µm band.

- **Swap (tested).** Our file with Giri's CO₂ line terms in bands 2–6, 8 and 9:

  | | TOA up | surface down |
  |---|---|---|
  | before | +5.63 W m⁻² | −9.03 W m⁻² |
  | after | +0.15 W m⁻² | −0.11 W m⁻² |

  Swapping the CO₂–CO₂ CIA terms in bands 1–9 changes nothing.
- **LBL at 1 bar, 260 K, gas fraction 1** (RMS error in band-mean transmission over 10⁻³–10⁵ kg m⁻²):

  | band | ours vs LBL, 100 cm⁻¹ cut-off | Giri vs LBL, 300 cm⁻¹ cut-off | Giri vs LBL, 100 cm⁻¹ cut-off |
  |---|---|---|---|
  | 5 | 0.009 | 0.004 | 0.13 |
  | 8 | 0.005 | 0.004 | 0.025 |

  The earlier weak-band results (bands 2–4, same tool) agree. Ours vs LBL at 100 cm⁻¹ is ≤ 0.002 RMS. Giri vs LBL at 100 cm⁻¹ is 0.004–0.13. Giri's band 3 matches a 300 cm⁻¹ LBL to 0.007.
- **Not the line list.** Giri's `co2_hitran.par` and linepyline give the same lines in every window tested: isotopologue 1 only, identical counts and summed intensity.
- **Not the chi factor.** LBL without the chi factor (`--no-chi`) matches ours as well.

Our file follows Giri's *script*: `-c 10000.0` m⁻¹ = 100 cm⁻¹. Ccorr_k truncates each line at `line_cutoff` (`corr_k_single.f90:2077-2131`), so Ccorr_k with that script would also give a 100 cm⁻¹ file.

Giri's *compiled* file also differs from his script in its continuum grid (31 T in the `_k` vs `pt_cia_1bar`, 13 T). The **suspicion** is that the compiled file was built with other settings, a cut-off of about 300 cm⁻¹ among them; this is not tested.

**Decision (Joy, 14 Dec 2026): keep the script's 100 cm⁻¹ cut-off.** The TRAPPIST and Mars recipes are unchanged, and the Ben2/Hab2 misses against Giri's compiled file are expected.

### 1e. CH₄ max path (Earth LW, open item from Task 8)

Our recipe's CH₄ max path, 5 × 10⁻³ kg m⁻², is below the present-day column of about 10⁻² kg m⁻². The CH₄ knockout shows no effect from this:

| | TOA up | surface down |
|---|---|---|
| ours | −2.22 | +1.16 W m⁻² |
| GA9 | −2.10 | +0.87 W m⁻² |
| RRTMG | −2.03 | +0.74 W m⁻² |

The differences are ≤ 0.3 W m⁻², so no refit is needed for flux accuracy.

### 1f. Mars SW upper atmosphere: CO₂ isotopologues again (tested)

Mars SW meets the flux target: TOA up 36.70 against 36.60, surface down 145.51 against 145.20 W m⁻². The heating target is missed in the upper atmosphere. Our file heats 0.67–0.76 times as much as the reference above about 0.01 hPa (361 against 477 K/day in the top layer at 1.2 × 10⁻⁴ hPa) and 0.78–0.88 times as much between 0.2 and 6 hPa. That gives 0.77 K/day at 0.074 hPa, just below 0.01 p_s, and up to 116 K/day above it. The deficit is in the CO₂ near-infrared bands 29 (2.0 µm), 34 (2.7 µm) and 38 (4.3 µm). The fluxes barely change because these bands carry 3.2 % of the sunlight.

- **Our CO₂ terms cause it (tested).** Our file with the reference's CO₂ terms in bands 29, 34 and 38 (`compare_kdist.py swap`) cuts the largest heating difference from 115.7 to 1.5 K/day, and each band's own difference above 0.01 p_s from 2.4, 34.3 and 82.3 K/day to 0.0.
- **The missing CO₂ isotopologues are why (tested).** At 1 Pa, 150 K, pure CO₂ (`transmission --lbl`), our terms match line-by-line from our line data (RMS 0.0006), which hold the main isotopologue only. The reference's terms match line-by-line from a HITRAN file with all 12 isotopologues (RMS 0.0015, 0.0054 and 0.0005 in bands 38, 34 and 29), and ours miss it (0.040, 0.070, 0.031). In band 38 at 0.1 kg m⁻², 1 − T is 0.0047 for ours and 0.0084 for both the reference and the all-isotopologue line-by-line. The main isotopologue has 32.5k of the 119k lines in that window. Same cause as Earth band 4 (§1b).
- **Why the top (supported).** Bands of the minor isotopologues sit beside the main bands. They absorb sunlight that the saturated main-band lines do not reach, and at the small absorber paths of the top layers they absorb strongly.
- **The comparison is fair (tested).** Both files have the same solar fractions (within 2 × 10⁻¹⁰), the same lookup grid (61 p from 1 to 10⁶ Pa, 13 T, gas fractions 0.9 and 1) and the same column. The reference also has SO₂ (bands 37, 38, 41, 42 and the UV), which our recipe leaves out; the Mars columns contain no SO₂, so it adds no optical depth here.
- **Grid checks (tested).** A 10× finer line-by-line grid gives the same transmission, so 0.005 cm⁻¹ resolves the Doppler cores at 1 Pa. SOCRATES clamps ln p to the lookup grid (inter_pt_lookup.F90:158), so the 12 layers above 1 Pa use k at 1 Pa. Line-by-line at 0.01 Pa absorbs about 20 % less than at 1 Pa (band 38, 0.1 kg m⁻²), so *both* files overstate the heating above 1 Pa. This is shared and is not part of the difference.

So the miss comes from the recipe's line data, not from a builder defect or the comparison. The fix is to give CO₂ in mars_sw42 an all-isotopologue HITRAN `.par` (`source`, or `source_by_band` for bands 29, 34 and 38) and refit CO₂ only, as Decision 2 did for Earth.

## 2. Default overlap vs exact random overlap (`compare_fluxes.py`)

Target (plan): the worst band heating error of `k_eqv_scl` against exact random overlap is ≤ 0.1 K/day below 0.1 p_s, and ≤ 10 % of the exact value above it. The `random_resort` columns are random overlap with resorting but no rebinning (the harness cannot set `n_esft_red`; ledger ruling).

| file | column | which | k_eqv_scl below 0.1 ps (K/day, band) | k_eqv_scl above (%, band) | random_resort below | random_resort above | target met (k_eqv_scl) |
|---|---|---|---|---|---|---|---|
| earth_ga9_lw | earth_mls | ours | 0.013 (b4) | 65 (b7, 2.6 hPa) | 0.009 (b4) | 8 (b3, 14 hPa) | **no** |
| earth_ga9_lw | earth_mls | ref | 0.012 (b4) | 64 (b7, 2.6 hPa) | 0.038 (b1) | 42 (b1, 2.6 hPa) | **no** |
| earth_ga9_sw | earth_mls | ours | 0.000 (b5) | 0 (b5, 97 hPa) | 0.021 (b3) | 15 (b3, 97 hPa) | yes |
| earth_ga9_sw | earth_mls | ref | 0.000 (b5) | 0 (b5, 97 hPa) | 0.069 (b6) | 75 (b6, 33 hPa) | yes |
| trappist1e_lw17 | trappist_ben1 | ours | 0.008 (b1) | 5 (b1, 95 hPa) | 0.001 (b1) | 0 (b1, 95 hPa) | yes |
| trappist1e_lw17 | trappist_ben1 | ref | 0.007 (b1) | 2 (b1, 95 hPa) | 0.001 (b1) | 0 (b1, 95 hPa) | yes |
| trappist1e_lw17 | trappist_ben2 | ours | 0.035 (b1) | 44 (b1, 95 hPa) | 0.002 (b1) | 1 (b1, 95 hPa) | **no** |
| trappist1e_lw17 | trappist_ben2 | ref | 0.035 (b1) | 44 (b1, 95 hPa) | 0.002 (b1) | 1 (b1, 95 hPa) | **no** |
| trappist1e_lw17 | trappist_hab1 | ours | 0.016 (b6) | 2 (b1, 95 hPa) | 0.006 (b1) | 1 (b1, 95 hPa) | yes |
| trappist1e_lw17 | trappist_hab1 | ref | 0.016 (b6) | 1 (b1, 95 hPa) | 0.004 (b1) | 1 (b1, 95 hPa) | yes |
| trappist1e_lw17 | trappist_hab2 | ours | 0.017 (b12) | 24 (b1, 70 hPa) | 0.012 (b1) | 4 (b1, 70 hPa) | **no** |
| trappist1e_lw17 | trappist_hab2 | ref | 0.017 (b12) | 24 (b1, 70 hPa) | 0.011 (b1) | 4 (b1, 70 hPa) | **no** |
| trappist1e_sw42 | trappist_ben1 | ours | 0.001 (b38) | 0 (b38, 95 hPa) | 0.002 (b38) | 13 (b38, 21 hPa) | yes |
| trappist1e_sw42 | trappist_ben1 | ref | 0.001 (b38) | 0 (b38, 95 hPa) | 0.005 (b38) | 12 (b38, 21 hPa) | yes |
| trappist1e_sw42 | trappist_ben2 | ours | 0.002 (b25) | 0 (b20, 95 hPa) | 0.008 (b25) | 21 (b38, 1.8 hPa) | yes |
| trappist1e_sw42 | trappist_ben2 | ref | 0.002 (b25) | 0 (b20, 95 hPa) | 0.073 (b25) | 24 (b38, 3.3 hPa) | yes |
| trappist1e_sw42 | trappist_hab1 | ours | 0.001 (b29) | 0 (b38, 95 hPa) | 0.003 (b38) | 13 (b38, 21 hPa) | yes |
| trappist1e_sw42 | trappist_hab1 | ref | 0.001 (b29) | 0 (b29, 95 hPa) | 0.005 (b38) | 12 (b38, 21 hPa) | yes |
| trappist1e_sw42 | trappist_hab2 | ours | 0.002 (b25) | 0 (b20, 95 hPa) | 0.008 (b25) | 21 (b38, 1.8 hPa) | yes |
| trappist1e_sw42 | trappist_hab2 | ref | 0.002 (b25) | 0 (b20, 95 hPa) | 0.073 (b25) | 24 (b38, 3.3 hPa) | yes |
| mars_lw17 | all | pending — file not built yet | | | | | |
| mars_sw42 | mars_dry | ours | 0.001 (b22) | 0 (b20, 0.48 hPa) | 0.000 (b22) | 3 (b22, 0.0053 hPa) | yes |
| mars_sw42 | mars_dry | ref | 0.001 (b22) | 0 (b22, 0.48 hPa) | 0.003 (b28) | 96 (b22, 0.035 hPa) | yes |
| mars_sw42 | mars_wet | ours | 0.001 (b22) | 0 (b20, 0.48 hPa) | 0.003 (b34) | 3 (b22, 0.0053 hPa) | yes |
| mars_sw42 | mars_wet | ref | 0.001 (b22) | 0 (b22, 0.48 hPa) | 0.019 (b34) | 96 (b22, 0.035 hPa) | yes |

- **Below 0.1 p_s.** Every file meets the target. The worst error is 0.035 K/day.
- **Above 0.1 p_s.** The misses are Earth LW band 7, TRAPPIST Ben2 and Hab2 band 1, and the reference files fail the same way.
  - The errors are small in absolute terms: 0.069 of −0.106 K/day for Earth, and 0.044 of −0.100 and 0.024 of −0.101 K/day for TRAPPIST.
  - For TRAPPIST band 1 the error is identical to 0.001 K/day in our file and Giri's (reordered) file. It is where `k_eqv_scl` treats the CO₂–CO₂ CIA as grey under CO₂.
  - So the miss is a property of `k_eqv_scl` on these bands, not of our files. Meeting it would need a different default overlap, which the global constraints rule out.
- **Earth SW.** `k_eqv_scl` is within 0.0005 K/day of exact random overlap in both files, while total fluxes differ by up to 0.1 W m⁻². Resorting without rebinning is *worse* than `k_eqv_scl` in the SW, by up to 0.07 K/day and 1.5 W m⁻² at the surface.

The TRAPPIST LW reference is Giri's file with block 4 reordered (bands 6–9 and 17 CO₂ first). Its k-terms are Giri's: the file is byte-identical to `rebuilt/sp_lw_17_trappist1e`. See `docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md`.

## 3. Radiative equilibrium (`radiative_equilibrium.py`)

Targets (spec): surface temperature within 2 K and tropospheric (p > 0.2 p_s) temperatures within 3 K of the reference-file equilibrium. Earth is also compared with RRTMG.

Setup:

- 50 layers, fixed q(p) and the column's O₃, and a slab surface.
- The same cos_zen, solar_irrad and albedo in every scheme; surface emissivity is 1.
- Converged when max |dT/dt| < 10⁻³ K/day over layers and surface. Every run converged, with a final max of 1–8 × 10⁻⁴ K/day.

The TRAPPIST runs pair each of our files with Giri's other file, so `ours_lw+ref_sw` tests our LW file alone and `ref_lw+ours_sw` our SW file alone.

| column | scheme | Ts (K) | OLR / absorbed SW (W m-2) | Ts − Ts(base) (K) | troposphere max abs ΔT (K) | above max abs ΔT (K) | base | target met |
|---|---|---|---|---|---|---|---|---|
| earth_mls | ours | 319.80 | 251.9 / 251.9 | -2.63 | 2.05 | 10.48 | ref (322.43 K) | **no** |
| earth_mls | rrtmg | 322.39 | 252.2 / 252.2 | -0.04 | 2.19 | 4.29 | ref (322.43 K) | yes |
| earth_mls | ours_lw+ref_sw | 319.72 | 252.1 / 252.1 | -2.71 | 2.01 | 8.85 | ref (322.43 K) | **no** |
| earth_mls | ref_lw+ours_sw | 322.52 | 252.0 / 252.0 | +0.09 | 0.97 | 2.46 | ref (322.43 K) | yes |
| earth_mls | ref | 322.43 | 252.1 / 252.1 | +0.04 | 2.19 | 4.29 | rrtmg (322.39 K) | yes |
| earth_mls | ours | 319.80 | 251.9 / 251.9 | -2.59 | 2.70 | 13.14 | rrtmg (322.39 K) | **no** |
| mars_dry | ref_lw+ours_sw | 215.92 | 110.5 / 110.5 | +0.06 | 2.55 | 7.91 | ref (215.86 K) | yes |
| mars_wet | ref_lw+ours_sw | 216.40 | 110.6 / 110.6 | +0.06 | 2.56 | 7.92 | ref (216.34 K) | yes |
| mars_dry, mars_wet | ours, ours_lw+ref_sw | pending — mars_lw17 not built yet | | | | | | |
| trappist_ben1 | ours_lw+ref_sw | 243.24 | 171.8 / 171.8 | +0.39 | 3.23 | 2.85 | ref (242.85 K) | **no** |
| trappist_ben1 | ours | 243.24 | 171.8 / 171.8 | +0.39 | 3.24 | 2.87 | ref (242.85 K) | **no** |
| trappist_ben1 | ref_lw+ours_sw | 242.85 | 171.8 / 171.8 | -0.00 | 0.01 | 0.26 | ref (242.85 K) | yes |
| trappist_ben2 | ours_lw+ref_sw | 263.74 | 185.8 / 185.8 | -3.96 | 2.63 | 2.31 | ref (267.70 K) | **no** |
| trappist_ben2 | ours | 263.73 | 185.8 / 185.8 | -3.96 | 2.63 | 2.31 | ref (267.70 K) | **no** |
| trappist_ben2 | ref_lw+ours_sw | 267.69 | 185.8 / 185.8 | -0.00 | 0.00 | 0.09 | ref (267.70 K) | yes |
| trappist_hab1 | ours_lw+ref_sw | 264.80 | 184.5 / 184.5 | +0.54 | 2.69 | 2.81 | ref (264.25 K) | yes |
| trappist_hab1 | ours | 264.82 | 184.3 / 184.3 | +0.57 | 2.80 | 2.88 | ref (264.25 K) | yes |
| trappist_hab1 | ref_lw+ours_sw | 264.27 | 184.3 / 184.3 | +0.02 | 0.30 | 0.22 | ref (264.25 K) | yes |
| trappist_hab2 | ours_lw+ref_sw | 303.29 | 194.4 / 194.4 | -4.82 | 5.01 | 1.01 | ref (308.11 K) | **no** |
| trappist_hab2 | ours | 303.29 | 194.4 / 194.4 | -4.82 | 5.06 | 1.01 | ref (308.11 K) | **no** |
| trappist_hab2 | ref_lw+ours_sw | 308.11 | 194.5 / 194.5 | +0.00 | 0.07 | 0.09 | ref (308.11 K) | yes |

**Earth.** The whole miss comes from our LW file: `ours_lw+ref_sw` gives −2.71 K at the surface, while `ref_lw+ours_sw` gives +0.09 K. The colder surface is the weaker self continuum (§1a).

**Mars (SW file only, until mars_lw17 is built).** `ref_lw+ours_sw` meets both targets: Ts +0.06 K, and 2.55 K at most in p > 0.2 p_s. The atmosphere is colder throughout: −7.9 K near 0.003 hPa, −2.7 K at 1 hPa, −0.2 K at 6 hPa. That is the expected response to the 25–33 % weaker CO₂ near-infrared heating of §1f (supported; no linear-response run). The 2.55 K at 1.32 hPa sits at the top of the p > 0.2 p_s range, 1.22 hPa, so it is that same upper-air deficit reaching down. Every Mars run converged (final max |dT/dt| ≤ 5.8 × 10⁻⁴ K/day).

**TRAPPIST SW (built 14 Dec).** Our SW file alone (`ref_lw+ours_sw`) meets both targets on all four columns: Ts within 0.02 K, ΔT at most 0.30 K anywhere (Hab1). Its fluxes match Giri's to ≤ 0.36 W m⁻² at the surface (Hab1), and its heating rates to ≤ 0.011 K/day below 0.01 p_s and ≤ 0.31 K/day above (Ben2, Hab2, 0.12 hPa). So `ours` and `ours_lw+ref_sw` agree to 0.03 K in Ts: every TRAPPIST RE miss is the LW file's CO₂ cut-off (§1d) or, on Ben1, weak damping (row above).

The stratosphere was +10.5 K warmer than GA9's at 1.4 hPa because CO₂ band 4 cooled too little (§1b). With band 4 rebuilt from all isotopologues (schemes `iso` and `iso_lw+ref_sw`):
- At 1.4 hPa the difference is +2.9 K.
- From 4 to 20 hPa it is within ±0.5 K.
- At 1.1 hPa the heating difference at GA9's equilibrium falls from 2.6 to 0.9 K/day.
- The surface temperature is −2.48 K, still a miss from the self continuum.

The iso rows below are hand-written from re_earth_mls.json (schemes `iso`, `iso_lw+ref_sw`), against GA9; `--tables` prints them against both bases.

| scheme | Ts − Ts(GA9) | troposphere max abs ΔT | above max abs ΔT |
|---|---|---|---|
| iso | −2.48 K | 1.80 K | 2.97 K (120 hPa) |
| iso_lw+ref_sw | −2.56 K | 1.81 K | 2.57 K (120 hPa) |

Above 50 hPa the `iso` stratosphere is closer to GA9's than RRTMG's is (RRTMG − GA9 is −2 to −4 K). Our SW file passes on its own.

**Why small heating errors give large RE errors (tested).** At the base scheme's equilibrium x_b, its tendency H_b(x_b) is zero, while the other scheme's is ΔH = H_s(x_b). To first order the other scheme's equilibrium is

  x_s − x_b ≈ −J⁻¹ ΔH,

where J = ∂H_b/∂x is the base scheme's radiative damping matrix. Each diagonal entry gives a damping time −1/J_kk.

| column | predicted vs full RE run | largest ΔH in the troposphere | damping times |
|---|---|---|---|
| Earth | within 0.07 K | 0.144 K/day (surface 0.166) | 2–18 days (surface 11) |
| Ben1 | within 0.07 K | 0.015 K/day (surface 0.028) | 16–34 days (surface 16) |
| Hab1 | within 0.09 K | 0.029 K/day (surface 0.018) | 4–45 days (surface 15) |
| Hab2 | within 0.18 K | 0.100 K/day (surface 0.078) | 1–10 days (surface 13) |
| Ben2 | within 0.57 K | 0.067 K/day (surface 0.191) | 3–9 days (surface 16) |

`radiative_equilibrium.py --explain` prints this per layer (`task9/re_explain.log`). In the dry Ben1 troposphere these heating errors are far inside the 0.3 K/day flux target, yet they move the troposphere by 3.2 K. On weakly absorbing columns the 3 K RE target is therefore about 20× stricter than the heating-rate target. Ben1's miss (3.23 K against 3 K) is of that kind.

Ben2 and Hab2 miss through the CO₂ line cut-off of §1d: the surface is 4–5 K colder because the back-radiation is 9 and 4 W m⁻² lower.

**Numerics.** The solver is a pseudo-transient continuation: implicit Euler, (I/Δt − J) Δx = H, with Δt growing as the residual falls. It replaces explicit stepping of ΔT = −(g/c_p) ∂F_net/∂p · Δt. The equilibrium is the same, and the stopping test uses the true tendency. Explicit stepping would need about 10⁵ steps; this converges in 9–13 Newton-like steps.

## 4. k-term counts (`compare_kdist.py terms`)

Spec target: within a factor of about 1.5 of the reference.

| file | total terms, ours / ref | pairs within a factor 1.5 | target |
|---|---|---|---|
| TRAPPIST LW | 1489 / 1474 | 82 of 85 (band, absorber) pairs | met except CO₂ in bands 2–4 |
| TRAPPIST SW | 3446 / 3386 | 168 of 170 | met except H₂O and its self continuum in band 37 |
| Earth LW (GA9) | 645 / 166 | none of 18 | **missed** |
| Earth SW (GA9) | 480 / 97 | 1 of 17 | **missed** |
| Mars SW (DSA, Sun) | 3274 / 1078 | 6 of 110 | **missed** |

The pair counts exclude (band, absorber) pairs where one file has no terms for that absorber, so a gas present in only one file is not counted as a miss.

- **TRAPPIST LW.** CO₂ in bands 2–4 has 1/5, 1/3 and 16/10 terms. This is the cut-off difference of §1d: our weak-band k with a 100 cm⁻¹ cut-off needs only one grey term.
- **TRAPPIST SW.** Only band 37 H₂O and H₂O–H₂O fall outside the factor 1.5, at 22/8 terms each. The next-worst pairs are within it: band 38 CO₂ 64/87, band 25 H₂O 25/19.
- **Earth (GA9).** GA9 used pressure-binned (`-b`) or fixed-number (`-n`) ranking, so the spec's premise "same tolerance, same max path" does not hold. The spec's non-goal expects different term values, but the same fluxes. The cost is runtime: 4–5× the terms.
- **Mars SW.** About 3× the reference's terms overall. Worst pairs: band 37 CO₂ 1/12, band 12 CO₂ 9/1, band 39 CO₂–CO₂ 12/2, band 5 H₂O 5/1, band 32 CO₂ 34/8. The reference's build script is not public, so a different ranking or term-count option, as with GA9, is **suspected**. The term values differ, but the fluxes still meet the target (§1). The CO₂ near-infrared miss is line data, not term count: the swap and line-by-line tests of §1f show it.

## 5. Where we miss, in one place

| target | result | cause | status |
|---|---|---|---|
| LW flux within 2 W m⁻² | **miss**: Earth (sfc net −8.1), TRAPPIST Ben2 (−9.0), Hab2 (−3.8) | Earth: self continuum, about −6.6 from the data (MT_CKD vs CAVIAR) and about −1.4 from reused H₂O g-interval weights (band 5 k 9 % below MT_CKD); TRAPPIST: CO₂ line cut-off | data and cut-off: tested; weight reuse: mechanism tested, flux share supported |
| SW flux within 2 % | met (Earth, Mars, TRAPPIST) | | |
| HR within 0.3 K/day below 0.01 p_s | **miss**: by 0.01 at Earth LW's lowest layer (0.31); Mars SW 0.77 at 0.074 hPa | Earth: self continuum; Mars: missing CO₂ isotopologues in bands 29/34/38 (§1f) | tested (Earth counterfactual; Mars swap + all-isotopologue LBL) |
| HR above 0.01 p_s (no target) | Earth LW 3.5 K/day at 1 hPa (0.38 with band-4 CO₂ from all isotopologues); Mars SW 116 K/day at 1.2 × 10⁻⁴ hPa (ours 0.67–0.76 × the reference) | missing CO₂ isotopologues: Earth 87 % of the band-4 gap, the rest GA9's Wenyi scaling and other line-data differences; Mars: swapping bands 29/34/38 leaves 1.5 K/day | Earth tested (rebuild); Mars tested (swap + LBL), rebuild not run |
| Overlap below 0.1 p_s | met everywhere (≤ 0.035 K/day) | | |
| Overlap above 0.1 p_s, 10 % | **miss** in Earth LW b7 and TRAPPIST Ben2/Hab2 b1, equally in the reference files | `k_eqv_scl` with CIA/weak bands | tested (identical in the reference) |
| RE Ts within 2 K | **miss**: Earth −2.6, Ben2 −4.0, Hab2 −4.8 | the same flux misses | supported (flux swaps attribute the shift: ours_lw+ref_sw vs ref_lw+ours_sw; the linear response only shows the shift is linear in ΔH) |
| RE troposphere within 3 K | **miss**: Ben1 3.2, Hab2 5.0 | Ben1: weak damping of ≤ 0.015 K/day errors; Hab2: cut-off | Ben1 tested (linear response); Hab2 supported (flux swap, §1d) |
| k-terms within ×1.5 | met for TRAPPIST except LW CO₂ b2–4 and SW H₂O b37; **miss** for GA9 and Mars SW (3274 / 1078) | different ranking (GA9; Mars SW suspected, script not public); cut-off (TRAPPIST) | GA9: by construction; Mars SW: suspected |

## Decisions (Joy, 14 Dec 2026)

1. **CO₂ line cut-off for the TRAPPIST and Mars recipes: keep Giri's script value, 100 cm⁻¹.** The Ben2/Hab2 differences against Giri's compiled file (§1d) are expected.
2. **CO₂ isotopologues: use a full-isotopologue HITRAN `.par` for CO₂.** Done for Earth LW band 4 in `earth_ga9_lw_iso`; it closes 87 % of the gap (§1b). Still open: whether to make it the default Earth LW file, and whether to use it in CO₂ bands 3, 5 and 6 and in the other planets' recipes. Those need a fetch covering their windows and a refit of those (band, CO₂) fits only.
3. **H₂O self continuum: MT_CKD 4.3 stays.** The Earth LW surface bias is recorded as a known bias in §1a.
4. **Open (not yet decided): H₂O self-continuum weight reuse (`use_line_weights_of`, Ccorr_k `-lw`).** It costs about 1.4 W m⁻² at the Earth surface (§1a) and is in all six recipes and in Giri's TRAPPIST/Mars scripts (`-lw`; his compiled files presumably, not checked). Options: keep it (Fortran behaviour); drop `-lw` so the continuum picks its own intervals (changes how `k_eqv_scl` treats it); or cut the continuum at cumulative-weight boundaries (departs from Fortran). Neither alternative is tested.

## Running the pending rows

Once a pending `_k` file exists, run these from the repository root in zsh or bash. They use efficiency cores, one thread and the `climt-dev` env. `P` is a shell function, so its environment assignments apply in both shells. A string in `$P` would not work: zsh does not split it into words, and bash does not treat `NUMBA_NUM_THREADS=1` produced by an expansion as an assignment. A recipe or column whose file is not built yet prints "pending build" and is skipped.

```
P(){ NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background env PYTHONPATH=$PWD conda run -n climt-dev python scripts/experiments/socrates_spectral/"$@"; }
P compare_fluxes.py --recipes trappist1e_sw42 mars_lw17
P radiative_equilibrium.py --column mars_dry --scheme ref ours ours_lw+ref_sw ref_lw+ours_sw
P radiative_equilibrium.py --column mars_wet --scheme ref ours ours_lw+ref_sw ref_lw+ours_sw
for c in trappist_ben1 trappist_ben2 trappist_hab1 trappist_hab2; do
  P radiative_equilibrium.py --column $c --scheme ours ref_lw+ours_sw; done
P compare_kdist.py terms trappist1e_sw42 mars_lw17
P compare_fluxes.py --tables; P radiative_equilibrium.py --tables
```

Results accumulate in `task9/compare_fluxes.json` and `task9/re_<column>.json`. The `--tables` output replaces the tables above. Mars RE must also be checked against the 1-column flux rows, since Mars SW is compared with SOCRATES's Sun-weighted `sp_sw_42_dsa_mars_sun_so2`.
