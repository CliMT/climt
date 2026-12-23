# Review: SOCRATES spectral-file builder design & implementation plan

Reviewed documents (in `.claude/worktrees/socrates-spectral`, branch `worktree-socrates-spectral`):
- Spec: `docs/superpowers/specs/2026-12-13-socrates-spectral-builder-design.md`
- Plan: `docs/superpowers/plans/2026-12-13-socrates-spectral-builder.md`
- Existing prototypes: `scripts/socrates_spectral/harness/{soc_harness.f90,harness.py,build_harness_prototype.sh}` and `scripts/experiments/socrates_spectral/lbl_spike.py`

Verified against SOCRATES 25.11 Fortran source, GA9 and Mars reference spectral files, and Giri's THAI build scripts & spectral files in git ref `pr211`, plus the `linepyline` package source in the `linepyline` conda environment.

## Overall assessment

The core decision — porting `prep_spec` + `Ccorr_k` cleanly to Python/numba with TOML recipes, bypassing `linepyline`'s racy numba kernel while reusing its HITRAN 2024 / HAPI / MT_CKD 4.3 data, and validating against stock SOCRATES RUNES — is the right architecture. The task decomposition, explicit non-goals/anti-goals, and review-focus edge cases (transparent bands, zero-k mapping, band exclusions, CIA clamping, verbatim unknown blocks) are well thought through.

However, checking the spec, plan, and prototypes against the actual SOCRATES 25.11 source, reference spectral files, and `linepyline` turned up **five blockers** (a heap-corruption bug in the harness, six missing spectral-file format features that break GA9/Mars round-trip, a Mars SW reference-file mismatch, boundary bugs in the generalized two-grid LBL kernel, and a misstated Block 3 Rayleigh API) and **several concrete algorithmic/validation gaps** that should be resolved before implementation.

---

## Blockers (fix in the spec/plan before building)

### 1. Harness `set_spectrum` reload corrupts heap memory and inherits unsafe SOCRATES defaults (`Task 1`, `soc_harness.f90`, `harness.py`)

- **Heap corruption on reload (`soc_harness.f90:19-23`):** `h_set_spectrum` calls `set_spectrum(spectrum_name='lw'/'sw', spectral_file=path, l_all_gases=.true.)` on every `column_fluxes()` call without deallocating the previous spectrum. In SOCRATES (`socrates_set_spectrum.F90:111-124`), reusing a named slot in `spectrum_array` calls `read_spectrum(spectral_file, spec)` without calling `deallocate_spectrum(spec)`, and `def_spectrum.F90` guards every allocation with `IF (.NOT. ALLOCATED(...))`. Loading GA9 (9 LW / 6 SW bands) and then Giri's TRAPPIST file (17 LW / 42 SW bands) in the same process — as Task 2 `test_roundtrip_fluxes` requires — writes into undersized arrays and corrupts heap memory. (Even Giri's `runeswrap.f90:58-60` had to explicitly call `deallocate_spectrum` before reload.)
  - **Fix:** Hold a local `type(StrSpecData), save :: spec_lw, spec_sw` (or an indexed handle), call `deallocate_spectrum` before every `read_spectrum` + `compress_spectrum(..., l_all_gases=.true.)` + `map_sub_bands`, and pass `spectrum=spec` directly to `runes(...)` instead of using global `'lw'`/`'sw'` slots.
- **Unsafe `runes` defaults in `soc_harness.f90`:**
  1. `l_aerosol` is not passed and defaults to `.true.` (`socrates_set_control.F90:263`). Pass `l_aerosol = .false.` explicitly (otherwise files with Block 11/15 like GA9 and `sp_*_dsa_mars_*_so2` run with aerosols enabled).
  2. `i_gas_overlap` is not passed and defaults to `ip_overlap_k_eqv_scl` (`socrates_set_control.F90:270`), which treats `index_abs(1)` (the *first* gas in Block 4) as the major absorber and collapses all other gases and independent continua to grey equivalent extinction (`solve_band_k_eqv_scl.F90:570`). In Giri's `sp_lw_17_trappist1e`, H₂O is listed first (`1 2`) in every band, so on dry CO₂ atmospheres (TRAPPIST-1e Ben2, Mars) CO₂ is treated as a minor gas! Expose `i_gas_overlap` in `h_runes`/`column_fluxes` (use `ip_overlap_random_resort_rebin` = 8 for THAI/Mars comparisons; `ip_overlap_k_eqv_scl` = 4 for GA9).
  3. `ar` (argon, gas id 37) is missing from `h_runes` and `gases_mmr`, even though `sp_sw_42_dsa_mars*` lists Ar in Block 3 per-gas Rayleigh scattering.
  4. `density = p_layer / (r_gas * t_layer)` defaults to Earth `r_gas = 287.05`. Because SOCRATES multiplies every continuum and CIA coefficient by `atm%density` (`radiance_calc.F90:1495`), running Mars or TRAPPIST-1e Ben2 (100% CO₂, `R ≈ 188.92 J kg⁻¹ K⁻¹`) without overriding `r_gas` underestimates density and CIA optical depth by 34%. Compute `r_gas` from composition or require explicit `r_gas` per planet in validation scripts.

### 2. `specfile.py` data model & parser cannot round-trip GA9 LW/SW or Mars (`Task 2`)

Task 2 Step 2 requires `test_roundtrip_fluxes` to read and re-write **Giri LW/SW and GA9 LW/SW** to `1e-10` relative flux agreement, while Task 2 line 62 scopes parsing to *"5 (version 1, lookup scaling), 6 (table form)"*. Inspecting the actual reference files and `read_spectrum.F90` / `out_spectrum.f90` reveals **six features** missing from `SpectralFile` / `GasKTerms` / `ContKTerms`:

1. **Block 5 analytic scaling functions & `i_scat` column (`read_spectrum.F90:1368-1381`):**
   - `sp_lw_ga9` (CFC-113 in bands 5–7) and `sp_sw_ga9` (O₃ in bands 1–4, SO₂ in bands 1–2) use `scale_fn = 2` (`ip_scale_power_quad`) with `(p_ref, t_ref)` and 3 analytic `scale_vector` parameters on continuation lines — not `scale_fn = 9` lookup tables.
   - `sp_lw_ga9` Block 5 k-term rows also carry a third integer column `Sp%Gas%i_scat` (`1` or `2`; `read_spectrum.F90:1375-1379`), which `radiance_calc.F90:1338` feeds into `i_scatter_method_term`. Neither `scale_params` nor `i_scat` is in `GasKTerms`.
2. **Block 6 polynomial form (`read_spectrum.F90:1795-1865`):**
   - `sp_lw_ga9` uses `Type of data: polynomial` (`Degree of polynomial = 4`, coefficients inline in Block 6, no `*BLOCK: Planck table` in `_k`). `SpectralFile` only models table form (`planck_table`).
   - Also note: in table form (`sp_lw_17_trappist1e_k`), `*BLOCK: Planck table` stores **scaled** temperatures `theta = T / t_ref` (`read_spectrum.F90:1838`, e.g. `4.47213595E-002 = 1 / sqrt(500)`), not raw temperatures in K. Name/document the field clearly (`planck_theta` vs `planck_t`).
3. **Block 0 fields required by verbatim blocks (`read_spectrum.F90:654-711, 1587`):**
   - `sp_lw_ga9` and `sp_sw_ga9` declare `Total number of aerosols = 26` and the 26-line aerosol list in Block 0; dropping them breaks verbatim Blocks 11 and 15 on read.
   - `sp_lw_17_trappist1e`, `sp_sw_42_trappist1e`, and `sp_sw_ga9` declare `Maximum number of spectral sub-bands in a band` (`nd_sub_band_gas`). In `read_spectrum.F90:1587`, `nd_sub_band_gas > 1` mandates `*BLOCK: sub-band mapping` in `_k`. Preserve both aerosols and `nd_sub_band_gas` in Block 0 (and drop `nd_sub_band_gas` when writing newly built files without sub-band mapping).
4. **Block 8 & Block 9 (legacy H₂O continuum):**
   - `sp_lw_ga9` and `sp_sw_ga9` carry active H₂O self/foreign continuum in Blocks 8 and 9 (`m5/(kg.mol)`), not Blocks 18/19. Task 2 line 62 lists Block 9 as parsed, yet `SpectralFile` has no fields for Block 8 (`index_water`, `band_legacy_continua`) or Block 9. Either add explicit fields or preserve Block 8/9 verbatim when reading GA9.
5. **Block 4 `VERSION = 0` vs `VERSION = 1` and Block 18 `l_cont_major`:**
   - `sp_lw_17_dsa_mars` and `sp_sw_42_dsa_mars_trappist1` use Block 4 `VERSION = 0` (no `i_overlap` column, 4 indices per line; `read_spectrum.F90:951-992`), while Giri and GA9 use `VERSION = 1` (with `i_overlap`, 12 indices per line).
   - Block 18 includes a per-band logical `l_cont_major` (`F`/`T`, `read_spectrum.F90:3433`) omitted from `SpectralFile`.
6. **Mixed case in block headers:** `out_spectrum.f90` writes lowercase `version = 1` on Blocks 5 and 6 (and `sp_lw_17_dsa_mars` has lowercase `version = 0` on Block 19) vs uppercase `VERSION = 0` elsewhere. Parse headers case-insensitively.

### 3. Mars SW reference file is TRAPPIST-1-weighted, not Sun-weighted (`Spec:97-99`, `Task 8`, `Task 9`)

- The spec says: *"Mars: `sp_lw_17_dsa_mars` / `sp_sw_42_dsa_mars` style (CO₂, H₂O; CO₂–CO₂ CIA, H₂O–H₂O; Sun), compared with the THAI `dsa_mars` files Giri copied."*
- In `pr211:climt/_lib/socrates/spectral_files_THAI/dsa_mars/`, the SW file Giri copied is **`sp_sw_42_dsa_mars_trappist1`**, weighted by the 2600 K M-dwarf TRAPPIST-1 spectrum (bands 1–10 carry ~1.6% of flux, band 1 = `2.48e-8`), **not the Sun**.
- The actual Sun-weighted Mars SW reference file ships inside SOCRATES 25.11 at `SOCRATES_SRC/data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2` (bands 1–10 carry ~50% of flux; band 1 = `1.09e-2`). It includes SO₂ and 1 aerosol, both of which contribute zero when `so2 = 0` and `l_aerosol = .false.`.
- **Fix:** Point `conftest.py` (`ref_files`) and Task 8/9 Mars SW validation at `SOCRATES_SRC/data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2` (and Mars LW at either `sp_lw_17_dsa_mars` or `sp_lw_17_dsa_mars_so2`).

### 4. Generalized two-grid LBL kernel (`lbl_spike.py` → `Task 3`) has three bugs at high pressure and cutoff boundaries

Task 3 Step 2 builds `lbl.py` from `twogrid` in `scripts/experiments/socrates_spectral/lbl_spike.py`, adding per-line `wcore = max(core_halfwidth, 30*(α_L + α_D))`, `chi_factor`, and `subtract_cutoff`. Adapting `lbl_spike.py` directly triggers three bugs:

1. **Chunk search window drops pressure-broadened lines:** `lbl_spike.py:97-98` bounds line search with scalar `wcore + 2*dc`. At `pt793`'s upper pressures (`p = 1e6 Pa`), `α_L ≈ 1 cm⁻¹`, so per-line `30·α_L ≈ 30 cm⁻¹ >> core_halfwidth = 0.5 cm⁻¹`. Searching with scalar `core_halfwidth` silently omits broad lines just outside the chunk from the fine residual pass. Must search with `max_wcore = min(cutoff, max(wcore_line))` (and clamp per-line `wcore_line <= cutoff`).
2. **Coarse-cutoff / fine-core mismatch corrupts wings and yields negative `k`:** In `lbl_spike.py:86-87`, the coarse pass only adds line `j` to coarse nodes `k` with `|nu_k - lc[j]| <= cutoff`. In the fine pass (`lines 100-109`), `va` and `vb` are computed unconditionally at `k` and `k+1` and subtracted from `fine[i]`. Whenever `wcore_line >= cutoff` (true for H₂O `cutoff = 25 cm⁻¹` whenever `α_L > 0.83 cm⁻¹`, i.e., `p ≳ 2–3 bar` in `pt793`) or whenever a coarse cell straddles `lc[j] ± cutoff`, `coarse[k]` or `coarse[k+1]` did *not* include line `j`, yet the fine pass subtracts `va`/`vb` anyway, making `out[i]` negative! Both passes must evaluate the **identical** line kernel (returning 0 for `|Δν| > cutoff`, applying `(voigt(Δν) - k_cutoff) * chi_factor(Δν)` in that exact order per `corr_k_single.f90:2131-2138`).
3. **`O(N_lines)` Python loop in `adjust_lines`:** `lbl_spike.py:124-126` calls `hapi.partitionSum(int(a), int(b), T)` and `hapi.molecularMass(int(a), int(b))` for every line in a Python list comprehension. Across 59 bands × 793 `(p, T)` pairs × ~10⁴ lines, that is ~10⁹ Python calls. Pre-compute `Q(T)/Q(296)` and `mass` once per unique `(mol_id, iso_id)` (≤ 12 entries per gas) and index via a small table. Also map HITRAN `.par` non-digit isotopologue codes (`'0' → 10`, `'A' → 11`, `'B' → 12`) instead of calling `int(iso)`.

### 5. Block 3 Rayleigh API and test contradict SOCRATES Block 3 Subtypes 0 and 1 (`Task 6`)

- Task 6 specifies `rayleigh_coefficients(bands_cm1, exclusions, spectrum, composition: dict[str, float]) -> dict` and `test_rayleigh_matches_giri (block 3 within 1e-4 relative for the N₂/CO₂ composition read from Giri's file header)`.
- Neither SOCRATES Block 3 subtype takes a composition dict, and Giri's file header contains no N₂/CO₂ composition:
  - **Subtype 1 (`ip_rayleigh_custom`, TRAPPIST-1e & Mars SW; `make_block_3_1.f90:131-145`, `sp_sw_42_trappist1e:113-155`):** stores an independent STP mass scattering coefficient `rayleigh_scatter(type_gas, λ)` **per gas** (`[H₂O, CO₂, N₂]` in Giri's TRAPPIST SW; `[H₂O, CO₂, N₂, Ar]` in Mars SW). SOCRATES weights them by each layer's `gas_mix_ratio` at runtime (`radiance_calc.F90:936`).
  - **Subtype 0 (`ip_rayleigh_total`, Earth GA9 SW; `make_block_3_1.f90:113-128`):** computes a single band coefficient from Edlén's dry-air formula `rayleigh_scatter_air(λ)` (no composition input).
- **Fix:** Replace `composition: dict[str, float]` with two explicit modes (or functions): `mode="air"` (Subtype 0, `rayleigh_scatter_air.f`) and `mode="per_gas", gases=[...]` (Subtype 1, porting `rayleigh_scatter.f90` + `modules_gen/refract_re_ccf.f90` + `depolarization_factor`/`rayleigh_cutoff` from `gas_list_pcf.F90`). Test Subtype 1 directly against all 3 gas columns of Giri's `sp_sw_42_trappist1e` Block 3 and Subtype 0 against GA9 SW Block 3.

---

## Important algorithmic & design gaps

### 6. Missing `Ccorr_k` algorithm details in `ckd.py` (`Task 5`)

Auditing `corr_k_single.f90`, `optimal_k.f90`, and `set_g_point_90.f90` against Task 5 surfaced six specifics that will cause k-term count or flux drift if omitted:

1. **`optimal_k` needs `max_path`:** `corr_k_single.f90:1362-1363` sets `umax_kopt = 10.0 * max_path` and `umin_kopt = 1e-9` (`ck_parm_acf.f90`). Task 5's signature `optimal_k(k, w, tol)` omits `max_path`; without it, small-`k` intervals fit over unphysical path lengths.
2. **Self-broadening reference gas fraction:** When `self_broadening_fractions = [0.0, 1.0]`, `corr_k_single.f90:1142-1143` derives the τ = 1 ranking and `ig` boundaries from 1-based index `n_gas_frac / 2 + 1` = **2 (`gf = 1.0`)**, not `gf = 0.0`.
3. **`use_line_weights_of` (`-lw`) mechanics and Block 19 `overlap` flag:**
   - `-lw` (`l_load_wgt`, `corr_k_single.f90:1228-1230, 3171-3210`) reuses `ig`, `w_k` (and pressure-bin map `n_pre, pstart, pend, pcount, pmap` if binned) from the H₂O line run, then **re-sorts** continuum `k(ν)` within each pressure bin (`ck_fit_k:2422-2431`) before calling `optimal_k` on each `ig` interval. Because `ig` is in fine-grid index units, the continuum grid `dnu` **must equal** the referenced line grid `dnu` (assert this in `build.py`; note Giri's script uses `-i 0.1` for both H₂O lines and H₂O–H₂O in LW, and `-i 0.5` for both in SW bands 7–42).
   - **Block 19 `overlap` flag discrepancy:** `sp_lw_17_dsa_mars` sets `i_cont_overlap_band = 1` (perfectly correlated with H₂O lines, summed directly in `radiance_calc.F90:1486-1508`), whereas Giri's `sp_lw_17_trappist1e` has `i_cont_overlap_band = 0` (independent random overlap — likely an oversight because `make_block_19.f90:97` defaults it to `0` unless explicitly set in `prep_spec`). Make `overlap` an explicit recipe field (defaulting to the referenced gas index when `use_line_weights_of` is set, with an explicit override if needed to match Giri's `0`).
4. **`tau1_rank` for continua (`n_p == 1`) vs lines (`n_p > 1`):** `corr_k_single.f90:1160-1200` uses `p_tau1 = max_p / sqrt(max_path * k)` and `k_eff = max_p^2 / (max_path * p_tau1^2)` for continua, vs top-down pressure integration `Σ k(p_i) Δp_i = max_p / max_path` and `k_eff = max_p / (max_path * p_tau1)` for lines. Assert `p_ref` is strictly ascending (top-to-bottom).
5. **Weak-band `dlogk <= 0` guard in `set_g_points`:** When a band is non-zero but `k_max <= k_max_grey = 0.5 * sqrt(tol) / max_path`, `set_g_point_90.f90` immediately returns a single grey term (`n_k = 1, w_k = [1.0]`). Handle this cleanly alongside the all-zero `test_transparent_band` case.
6. **Pressure-binned ranking (`ip_ck_bin`, `-b`) in GA9:** `sp_lw_ga9` band 1 H₂O k-terms are non-monotonic (`118.6, 23627, 0.585, 26.5, 1079, 126978, 0.022, ...`), indicating GA9 was built with `-b` (`ip_ck_bin`: splitting into `n_pre = max(int(pmax - pmin)/3, 1)` bins by peak-absorption pressure `kabs_rank1`; `corr_k_single.f90:1242-1275`), whereas Giri used `-t` (`ip_ck_tol`, `n_pre = 1`). Using `ip_ck_tol` for Earth GA9 is fine and simpler, but expect k-term counts/values in wide bands to differ slightly from GA9's binned table; note this in the design or optionally add `pressure_binned = true`.

### 7. Continuum, cross-section, and line-data traps (`Tasks 3 & 4`)

- **Dimensional error in `test_mtckd_self_matches_linepyline` (`Task 4 Step 1`):** The plan states *"self k × ρ_w² × path reproduces `rtm.get_kappa_mtckd` with `p = p_H2O` within 1e-6"*. `linepyline.rtm.get_kappa_mtckd` returns mass absorption coefficient in `m² kg⁻¹` (not optical depth), while `mtckd_self_k` is in `m⁵ kg⁻²`. The correct identity is `mtckd_self_k(nu, T) * rho_w == rtm.get_kappa_mtckd(..., p=p_H2O, T=T, p_H2O=p_H2O)` (both `m² kg⁻¹`).
- **MT_CKD upper wavenumber limit (`≤ 20,000 cm⁻¹`):** `absco-ref_wv-mt-ckd.nc` ends at ~20,000 cm⁻¹ (0.5 μm). `xarray.interp` returns `NaN` outside the data range unless `kwargs={"fill_value": 0.0}` is passed. Also expose `closure=False` (`for_absco_ref`) vs `closure=True` (`for_closure_absco_ref`) in the recipe, and match Giri's SW recipe by applying H₂O `-k -x` and H₂O–H₂O only to bands 7–42 (not UV/visible bands 1–6).
- **O₃ `.xsc` is multi-temperature, and GA9 SW Band 1 has O₂ UV `.xsc`:** `SOCRATES_SRC/data/gases/ser_bdm_o3.xsc` has 11 temperatures (193–293 K) across 9,091–46,876 cm⁻¹ (Huggins/Chappuis) and 4 temperatures (218–295 K) in 46,875–51,283 cm⁻¹ — not single-T. `calc_xsc_abs_int` (`corr_k_single.f90:2249`) uses bilinear interpolation in `(T, log p)` (reducing to linear interpolation in `T` at `p = 0`). Use linear interpolation in `T` with clamping rather than nearest-neighbour so stratospheric Huggins-band O₃ heating is accurate. Also include `SOCRATES_SRC/data/gases/jpl_o2.xsc` for O₂ in GA9 SW Band 1 (200–320 nm), where HITRAN O₂ lines alone have negligible UV absorption.
- **`linepyline` O₂ access and Giri `.par` isotopologues:**
  - `linepyline.rtm.known_absorbers` (`linepyline.py:23`) only lists `['H2O', 'CO2', 'O3', 'CH4', 'NH3']`, so `lines.py` must open `<mol>_hitran_line_data.nc` directly from `linepyline`'s data directory (and verify `O2_hitran_line_data.nc` exists before Task 8; if absent, load an O₂ `.par` file).
  - Giri's `co2_hitran.par` and `h2o_hitran.par` in `pr211` contain **only isotopologue 1** (`¹²C¹⁶O₂` and `H₂¹⁶O`, zero minor isotopologues). If `linepyline`'s HITRAN 2024 `.nc` files include all isotopologues (`¹³C¹⁶O₂`, `¹²C¹⁶O¹⁸O`, HDO, etc.), high-CO₂ atmospheres (Mars, TRAPPIST-1e Ben2) can differ by a few W m⁻² purely from missing minor isotopologues in Giri's files. Keeping `source = "hitran_par"` available as a diagnostic recipe option lets Task 9 cleanly separate line-list differences from builder differences.

### 8. Solar weighting Jacobian & solar-file formats (`Task 6`, `sources.py`)

- **`λ²` Jacobian in `stellar_weight(nu, spectrum)`:** `solar_intensity_90.f90:108` multiplies interpolated `F_λ` (`W m⁻² m⁻¹`) by `λ²` (`|dλ/dν|`) to obtain irradiance per unit wavenumber `F_ν`, and uses a blackbody tail `(R_star / 1 AU)² · B_ν(T_eff)` above the spectrum's longest wavelength. Omitting `λ²` skews SW k-distribution weights across wide bands by up to `λ_max² / λ_min²` (~18× in GA9 SW band 6, 2.38–10 μm).
- **Multiple solar file formats in `SOCRATES_SRC/data/solar/`:** `trappist1` uses `*SCALE_DATA`, `*TEMPERATURE`, `*RADIUS`, `*BEGIN_DATA` (with repeated `0.000` wavelengths at the head); `sun` is a symlink to `lean_12` (`*BEGIN_DATA` in SI, no `*SCALE_DATA`); `cmip6_picontrol` uses `*BEGIN_BINNED_DATA` (3 columns: `wl_lo, wl_hi, irrad`). `read_solar_spectrum` should handle all three headers (matching `read_solar_spectrum.f90`), and `solar_fractions` should implement `make_block_2_1.f90`'s Rayleigh-Jeans longwave tail and `l_enhance` outer-band assignment (Giri's script answers `y` to `l_enhance`).

### 9. Earth GA9 alignment, continuum T-grid, RE driver spec, and build runtime (`Tasks 7–9`)

- **Earth GA9 Block 4 ordering & continuum representation:**
  - GA9 LW uses Block 4 gas ordering (`CO₂` first in Band 4, `O₃` first in Band 6; GA9 SW puts `O₃` first in Bands 1–3) so that `ip_overlap_k_eqv_scl` picks the right major absorber per band. Either preserve GA9's per-band gas ordering in the Earth recipe or compare both files under `ip_overlap_random_resort_rebin`.
  - GA9 LW/SW store H₂O continuum in legacy Block 8/9, whereas our builder writes foreign continuum into H₂O lines (`-x`) and self continuum into Block 18/19. Ensure `overlap = 1` (correlated with H₂O) is set in Block 19 for Earth so SOCRATES sums H₂O self-continuum directly onto H₂O lines rather than running independent random overlap.
- **Continuum temperature grid (`pt_cia_1bar` vs `pt_cont_100_400`):** `pr211`'s `trappist_1e/pt_cia_1bar` has 13 temperatures (100–400 K, ΔT = 25 K), whereas the actual compiled `sp_lw_17_trappist1e_k`, `sp_sw_42_trappist1e_k`, and `sp_lw_17_dsa_mars_k` files have **31 temperatures** (100–400 K, ΔT = 10 K, matching `SOCRATES_SRC/data/continua/pt_cont_100_400`). Use `socrates:continua/pt_cont_100_400` in the TRAPPIST-1e and Mars recipes to match the reference files.
- **CIA data file paths:** `CO2-CO2_2018.cia` is in `SOCRATES_SRC/data/continua/`, but `N2-N2_2021.cia` is **not** in SOCRATES 25.11 — it only exists in `pr211:climt/_lib/socrates/spectral_files_THAI/hitran_files/N2-N2_2021.cia`. Ensure `extract_reference.sh` extracts `hitran_files/` as well and resolve `ref:` paths against `SOCRATES_REF_DIR`.
- **Radiative Equilibrium (RE) driver clarity (`Task 9 Step 2`):** Specify explicitly:
  - Fixed `q(p)` vs fixed RH during RE time-stepping (pure RE with fixed RH amplifies small flux differences via water-vapour feedback and pushes Earth surface T to ~330+ K; fixed `q(p)` gives a cleaner radiation-code comparison).
  - Planet-specific `c_p` and `r_gas` (CO₂ `c_p ≈ 840`, `R ≈ 189` vs N₂/air `c_p ≈ 1004`, `R ≈ 287`), and identical `cos_zen`, `solar_irrad`, `albedo`, and LW emissivity across SOCRATES and RRTMG.
- **Build compute & memory budget (`Tasks 7 & 8`):**
  - `sp_sw_42_trappist1e` has 42 bands × 793 `(p, T)` pairs × 2 `gf` (CO₂) + 42 × 793 (H₂O) ≈ 100,000 LBL evaluations, and wide SW bands at `0.005 cm⁻¹` can have `10⁶` grid points (`8 MB` per `(p, T)` → >6 GB if all 793 spectra are held in RAM simultaneously). Keep `fit_band` streaming one `(p, T, gf)` at a time (as already sketched in Task 5's `k_of_pt` callback — do not materialize `kabs_all(n_nu, 793)`), short-circuit 0-line bands before allocating `nu`, and avoid running `multiprocessing` workers in parallel with multi-threaded `numba.prange` (either parallelize across bands with `NUMBA_NUM_THREADS=1` or run bands sequentially with numba threads).

---

## Checklist of updates to apply before starting Task 1

- [ ] **Task 1 (`harness/`):** Replace `set_spectrum('lw'/'sw')` with local `StrSpecData` + `deallocate_spectrum` before reload; pass `l_aerosol = .false.`, expose `i_gas_overlap` and `ar`, and pass planet-appropriate `r_gas` in validation.
- [ ] **Task 2 (`specfile.py`):** Extend `SpectralFile` / `GasKTerms` to round-trip GA9 and Mars (Block 5 analytic `scale_params` + `i_scat`, Block 6 polynomial form + clarify `theta = T/t_ref`, Block 0 aerosols & `nd_sub_band_gas`, Block 4 v0/v1, Block 8/9, Block 18 `l_cont_major`, case-insensitive block headers).
- [ ] **Task 3 (`lines.py`, `lbl.py`):** Fix `twogrid` search radius (`max_wcore`) and shared `|Δν| <= cutoff` + `(voigt - k_cutoff) * chi` predicate between coarse and fine passes; cache `hapi.partitionSum`/`molecularMass` per unique `(mol_id, iso_id)` and handle `.par` iso codes `'0'`, `'A'`, `'B'`.
- [ ] **Task 4 (`continua.py`):** Fix `test_mtckd_self_matches_linepyline` units (`self_k * rho_w == get_kappa_mtckd`), zero-fill MT_CKD above `20,000 cm⁻¹`, use linear T-interpolation (with clamping) for multi-T `.xsc`, and add `jpl_o2.xsc` for GA9 SW Band 1.
- [ ] **Task 5 (`ckd.py`):** Pass `max_path` to `optimal_k` (`umax = 10 * max_path`), use `gf` index `n_gf // 2` for self-broadening reference ranking, assert matching `dnu` on `-lw` reuse, expose Block 19 `overlap` in the recipe, and handle `k_max <= k_max_grey` in `set_g_points`.
- [ ] **Task 6 (`sources.py`):** Replace `composition` dict with Subtype 0 (`air`) and Subtype 1 (`per_gas`) Rayleigh APIs; include `λ²` Jacobian and longwave blackbody tail in `stellar_weight`; handle `*SCALE_DATA` and `*BEGIN_BINNED_DATA` solar files.
- [ ] **Tasks 8 & 9 (Recipes & Validation):** Point Mars SW validation at `SOCRATES_SRC/data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2` (not Giri's TRAPPIST-1-weighted file), use `pt_cont_100_400` (31 T points) for THAI/Mars continua, extract `hitran_files/N2-N2_2021.cia` in `extract_reference.sh`, preserve GA9 Block 4 gas order (or use RO-R&R), and pin RE driver conventions (`q(p)` fixed, `c_p`, `r_gas`, `cos_zen`).
