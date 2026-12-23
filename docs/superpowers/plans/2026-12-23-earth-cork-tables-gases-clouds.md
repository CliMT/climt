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

## Tasks

### 1. Longwave gases in the line-by-line reference
- [ ] Add O₃, CH₄ and N₂O lines (HITRAN, same profile, 100 cm⁻¹ cut) to `lbl_column.py`.
- [ ] Run both Earth columns with ozone from `init_ozone`, CH₄ and N₂O at the values of the AMIP states: each gas alone, then all three. Compare each gas's change in OLR and surface down with RRTMG's.

### 2. Band layout of the small table, with gases and clouds included
- [ ] Repeat the band and g-point screen with the three gases and the cloudy cases. Keep the 980 and 1080 cm⁻¹ edges, so ozone's 9.6 µm band is not diluted into the window.
- [ ] Choose the overlap rule per band (see the risk above).
- [ ] Target, not yet confirmed by Joy: bands × g at or below about 40, under 1 MB with the gases, about 1 W m⁻² against line-by-line at the top and the surface on both columns.

### 3. Format, builder and runtime
- [ ] Optional table variables for the minor gases; builder recipe keys; the component asks for a gas only if its table has it.
- [ ] numba, Python and JAX paths. The JAX kernel refuses more than one gas today, and gives every gas the column air mass; the new path must use each gas's own amount.
- [ ] Tests: old tables unchanged; the reduction test; gas doubling has the right sign; numba, Python and JAX agree.

### 4. Longwave clouds
- [ ] Cherry-pick `066268ca`, `a5eab095`, `a7ca1362` from `feature/jax-amip`. Build cloud optics for both band layouts, let the user choose the file, and raise an error when its bands differ from the radiation's.
- [ ] Check a low liquid cloud, a thin cirrus and an overcast deep cloud against a line-by-line column with spectrally resolved cloud absorption.

### 5. Build and check the longwave tables
- [ ] Build the small and the 17-band table with the gases.
- [ ] For both: fluxes and per-band errors, heating rates to the model top, 2×CO₂, 2×CH₄ and zero-ozone forcing, all against line-by-line.
- [ ] 500-day moist RCE for the small table with O₃, CH₄ and N₂O at zero in both schemes, so it compares with the earlier runs. (climt's defaults for CH₄ and N₂O are already zero, so the earlier runs were like for like.)
- [ ] Run time per call on the numpy path and with numba, cloud optics included.
- [ ] **Stop: report to Joy.** Joy chooses the default. No shipped table changes before that.

### 6. Shortwave (after the longwave report)
The shipped SW table is H₂O only, 3 bands from 3250 to 30000 cm⁻¹, rebinned from Chaverot's tables. Ozone's main heating is in the ultraviolet, above 30000 cm⁻¹, which the table does not cover.
- [ ] Write an Earth SW recipe on the shared engine: H₂O, CO₂, O₃ and O₂, with at least one band above 30000 cm⁻¹. Ozone's UV and visible cross-sections are smooth, so one value per band may do; test that against a resolved column.
- [ ] Use a finer solar spectrum. `sun.npz` has 26 points, too coarse to split the UV.
- [ ] New SW bands need their own cloud optics.
- [ ] Check absorbed SW at the top, surface SW and heating rates against a resolved column, then on the AMIP states against RRTMG.
- [ ] **Stop: report to Joy.**

## Not in this plan
- Halocarbons and O₂ in the longwave: 0.4 W m⁻² of clear-sky OLR in the same RRTMG test.
- Longwave cloud scattering and sampled cloud overlap.
- Replacing shipped tables, the tour pages, and PR #238.
