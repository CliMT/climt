# SOCRATES spectral-file builder Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build SOCRATES LW/SW spectral files (+ `_k` lookup files) for Earth, Mars and TRAPPIST-1e from TOML recipes in Python, and show they give fluxes and radiative-equilibrium profiles close to Giri's/GA9/THAI files and RRTMG.

**Architecture:** linepyline supplies line data, partition sums and MT_CKD; our race-free numba two-grid Voigt kernel computes k(ν); a port of Ccorr_k's algorithm turns k(ν) into k-terms and lookup tables; a writer emits SOCRATES text blocks. A stock-SOCRATES RUNES harness (ctypes) checks everything.

**Tech Stack:** Python 3.12 (linepyline env: numpy, numba 0.65, xarray, linepyline 0.1), climt-dev env for validation (climt-fortran RRTMG), gfortran 15 for the harness, `tomllib`.

**Spec:** `docs/superpowers/specs/2026-12-13-socrates-spectral-builder-design.md`

**Revised 2026-12-13** after the review in `docs/superpowers/specs/2026-12-13-socrates-spectral-builder-review.md`. Every review point was checked against SOCRATES 25.11, the reference files and linepyline before it went in. Two points did not hold and are not in the plan. `runes` has no `l_aerosol` argument, and with no `aer_mix_ratio` the aerosol amounts are zero (`socrates_set_aer.F90:360`). linepyline's HITRAN 2024 files, like Giri's `.par` files, contain only isotopologue 1 for every gas, so the two line lists cannot differ by minor isotopologues.

## Global Constraints

- Package path `scripts/socrates_spectral/`, imported as `scripts.socrates_spectral` (repo root on `sys.path`, as `tests/cork_table_builder`).
- Never call linepyline's `heavy_lifting*` kernels (data race). Use its data files, `hapi.partitionSum`, `hapi.molecularMass`, `rtm.cont_data`. Open `<GAS>_hitran_line_data.nc` directly (`rtm.known_absorbers` omits O₂, but `O2_hitran_line_data.nc` exists).
- Units at module boundaries: wavenumber cm⁻¹, pressure Pa, temperature K, k in m² kg⁻¹ (lines) and m⁵ kg⁻² (continua), band limits in the file in metres (SOCRATES convention).
- Outputs go to `debug_data/socrates_spectral/<recipe name>/` (git-ignored).
- Default resolutions/tolerances follow the reference scripts: LW `resolution_cm1 = 0.001`, SW `0.005`; LW `tolerance = 1e-3`, SW `5e-4`.
- Experiment/validation scripts in `scripts/experiments/socrates_spectral/`, figures to `debug_data/socrates_spectral/figures/` (memory rule).
- Harness: SOCRATES source from `SOCRATES_SRC` (default `/Users/joymonteiro/github/other_libs/socrates_2511`); built library is not committed.
- Built files must be right under SOCRATES's **default** gas overlap, `k_eqv_scl` (`ip_overlap_k_eqv_scl` = 4), because climt's components do not set it and Joy does not want callers to work around the files.
  - That method treats the first gas in each band's block 4 as the major absorber and every other gas as a grey equivalent extinction.
  - So each band's block 4 lists gases in an order chosen for that band (`gas_order`), as GA9 does.
  - Giri's files list H₂O first in every band, which gives LW stratospheric heating of the wrong sign on dry columns; see `docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md`.
  - The reference for every overlap check is exact random overlap, `ip_overlap_random` (= 2).
  - Comparisons between two files use the same `gas_overlap` on both sides; the harness default is `"k_eqv_scl"`.
- Every harness call passes the planet's gas constant `r_gas = R*/M̄` (air 287.05; pure CO₂ 188.9 J kg⁻¹ K⁻¹). SOCRATES multiplies continuum and CIA k by the layer density, so the wrong `r_gas` changes CIA optical depth by the ratio of the gas constants (34 % for CO₂).
- Reference files: TRAPPIST-1e = Giri's `trappist_1e/sp_{lw_17,sw_42}_trappist1e`. Mars LW = THAI `dsa_mars/sp_lw_17_dsa_mars`. Mars SW = `SOCRATES_SRC/data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2`, which is weighted by the Sun. **Not** Giri's `sp_sw_42_dsa_mars_trappist1`, which is weighted by TRAPPIST-1 (band 1 solar fraction 2.5e-8 vs 1.1e-2). Earth = `SOCRATES_SRC/data/spectra/ga9/sp_{lw,sw}_ga9`.
- Parallelism: numba threads inside a band, bands run one after another. Never combine `multiprocessing` workers with threaded numba. Never hold all (p, T) spectra of a band in memory: stream one (p, T, gf) at a time.

## Review Focus

- Loading spectral files of different sizes one after another in the same process (GA9 9 bands, then Giri 17 bands, then GA9 again). SOCRATES reallocates nothing on reload, so this must neither corrupt memory nor change results. → Task 1 test `test_reload_different_sizes`.
- Lines broader than the cut-off at high pressure (p = 1e6 Pa: α_L ≈ 1 cm⁻¹, so 30·α_L > a 25 cm⁻¹ cut-off). k must stay ≥ 0 and match brute force. → Task 3 test `test_twogrid_high_pressure`.
- A band with no absorption, or absorption so weak that k_max ≤ k_max_grey = 0.5·√tol / max_path, or k(ν) with exact zeros: one grey term, or ranks of −1, with no log(0) and no NaN. → Task 5 tests `test_transparent_band`, `test_weak_band_single_term`, `test_mapping_with_zero_k`.
- Band exclusions (GA9 bands 3⊃4, 5⊃6): excluded wavenumbers must be dropped from the k-distribution *and* from the Planck/solar weights. → Task 4 test `test_band_grid_with_exclusion` and Task 6 test `test_planck_table_excluded_band`.
- Reference files using format features we write but did not build ourselves: GA9's polynomial Planck block, analytic scaling with an `i_scat` column, the 26 aerosols listed in block 0, and block 8/9 continua; Mars's block 4 version 0. They must round-trip without changing any SOCRATES flux. → Task 2 test `test_roundtrip_fluxes`.

---

### Task 1: Validation harness (SOCRATES RUNES via ctypes)

**Files:**
- Create: `scripts/socrates_spectral/__init__.py` (docstring only)
- Create: `scripts/socrates_spectral/harness/build_harness.sh`, `scripts/socrates_spectral/harness/soc_harness.f90`, `scripts/socrates_spectral/harness/harness.py`, `scripts/socrates_spectral/harness/README.md`, `scripts/socrates_spectral/tools/extract_reference.sh`
- Test: `tests/socrates_spectral/__init__.py`, `tests/socrates_spectral/conftest.py`, `tests/socrates_spectral/test_harness.py`

**Interfaces:**
- Produces: `harness.column_fluxes(source: str, spectral_file: str, p_level, t_level, gases_mmr: dict, *, r_gas: float, t_ground=None, cos_zen=1.0, solar_irrad=1361.0, albedo=0.0, rayleigh=True, g=9.80665, gas_overlap: str = "k_eqv_scl") -> dict`. `r_gas` is required, with no default.
  - Returns keys `flux_up` and `flux_down` (levels, top→bottom) and `flux_up_band` and `flux_down_band` (levels × bands).
  - Gases are in {h2o, co2, o3, n2o, ch4, o2, n2, ar}, each a per-layer mass mixing ratio or a scalar.
  - `gas_overlap` takes the values {"k_eqv_scl" (default), "random", "random_resort_rebin"}. They map to `ip_overlap_k_eqv_scl`, `ip_overlap_random` and `ip_overlap_random_resort_rebin` from `rad_pcf`; do not hard-code the integers.
  - The library path comes from `SOC_HARNESS_LIB`, or else `harness/build/libsocharness.{dylib,so}`.
- Produces: pytest marker `socrates_harness` (skip when the library is missing) in `tests/socrates_spectral/conftest.py`, plus fixture `ref_files`. It returns a dict whose keys are `ga9_lw`, `ga9_sw`, `trappist_lw`, `trappist_sw`, `mars_lw` and `mars_sw`, with paths as in Global Constraints. Giri's and THAI files come from `SOCRATES_REF_DIR`, by default `debug_data/socrates_spectral/reference/spectral_files_THAI/`.

- [ ] Step 1: test `test_ga9_lw_olr_reasonable`: standard column (61 levels, 1–1000 hPa, lapse-rate T clipped to [200, 300] K, CO₂ 400 ppmv → mmr 6.07e-4, H₂O 3e-3·(p/p0)³, r_gas 287.05) → OLR between 250 and 300 W m⁻², `flux_down[0] == 0`.
- [ ] Step 2: test `test_trappist_sw_toa_down`: `flux_down[0] == solar_irrad * cos_zen` to 1e-10 relative for Giri's `sp_sw_42_trappist1e`.
- [ ] Step 3: test `test_reload_different_sizes`:
  - In one process, take LW fluxes from GA9, then Giri's LW, then GA9 again. The two GA9 results must be bit-identical.
  - Giri's result must equal, to 1e-12 relative, the result of a `subprocess` that loads only Giri's file.
  - Add test `test_overlap_methods_run`: Giri's LW on a pure-CO₂ column (r_gas 188.9) runs with all three `gas_overlap` values and gives finite fluxes.
- [ ] Step 4: rewrite `soc_harness.f90` from the prototype so it never reuses a named spectrum slot:
  - Use module variables `type(StrSpecData), save, target :: spec_lw, spec_sw`.
  - `h_set_spectrum` calls `deallocate_spectrum(spec_x)`, which is safe on a fresh object because every deallocation is guarded by `ALLOCATED`. It then calls `set_spectrum(spectrum=spec_x, spectral_file=path, l_all_gases=.true.)`. That path reads into the given object and keeps set_spectrum's weight_blue and compress steps.
  - `h_runes` passes `spectrum=spec_x` to `runes`, not `spectrum_name`, and adds the arguments `i_gas_overlap` and `ar`.
  - Why: `set_spectrum(spectrum_name=…)` on a slot already in use calls `read_spectrum` again without deallocating. `allocate_spectrum` skips arrays that are already allocated, so a larger file writes past the end of the smaller arrays.
  - If `random_resort_rebin` needs control fields that `set_control` leaves unset, find their defaults in `def_control` and set them in `h_runes`.
- [ ] Step 5: write `build_harness.sh` from `build_harness_prototype.sh`:
  - Compile a flat copy of `modules_core`, `radiance_core` and `interface_core` in iterative passes (`-O2 -fPIC -fopenmp -cpp`), then `soc_harness.f90`.
  - Link with `SDKROOT=$(xcrun --show-sdk-path)` on macOS, into `harness/build/`.
  - Make `harness.py` find `harness/build/`.
  - `extract_reference.sh` runs `git archive pr211 climt/_lib/socrates/spectral_files_THAI | tar -x` into `debug_data/socrates_spectral/reference/`. The archive includes `hitran_files/`, which holds `N2-N2_2021.cia`; that file is not in SOCRATES 25.11.
- [ ] Step 6: build, run in `climt-dev`: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/socrates_spectral/test_harness.py -v` → PASS.
- [ ] Step 7: commit.

### Task 2: Spectral-file model, reader and writer

**Files:**
- Create: `scripts/socrates_spectral/specfile.py`
- Test: `tests/socrates_spectral/test_specfile.py`

**Interfaces:**
- Produces dataclasses (all arrays numpy):
  - `GasKTerms(band: int, gas_index: int, k: ndarray[nk], w: ndarray[nk], scale_type: int, scale_fn: int, p_ref: float, t_ref: float, scale_params: ndarray[nk, n_param] | None, i_scat: ndarray[nk, int] | None, lookup: ndarray[nk, n_p, n_t] | ndarray[nk, n_p, n_t, n_gf] | None)`. `scale_params` holds the analytic scaling (e.g. `scale_fn = 2`, `ip_scale_power_quad`, in GA9). `i_scat` is the optional third column of block 5 rows (`read_spectrum.F90:1368-1381`).
  - `ContKTerms(band: int, cont_index: int, k: ndarray[nk], w: ndarray[nk], overlap: int, lookup: ndarray[nk, n_t] | None)`.
  - `SpectralFile(...)`, with these fields:

    | Field | Type and meaning |
    |---|---|
    | `bands_m` | `ndarray[n_band, 2]`, long and short wavelength limits in m |
    | `gases` | `list[int]`, SOCRATES type ids |
    | `continua` | `list[tuple[int, int]]`, 1-based gas indices |
    | `band_gases` | `list[list[int]]`, in file order; the order matters for `k_eqv_scl` |
    | `band_overlap` | `list[int] \| None`; block 4 version 1 has this column, version 0 does not |
    | `block4_version` | `int` |
    | `band_continua` | `list[list[int]]` |
    | `cont_major` | `list[bool] \| None`; block 18 `l_cont_major` |
    | `exclusions` | `list[list[int]]` |
    | `gas_k` | `list[GasKTerms]` |
    | `cont_k` | `list[ContKTerms]` |
    | `self_broadened` | `list[int]`, per gas index, 0/1 |
    | `lookup_p` | `ndarray` |
    | `lookup_t` | `ndarray[n_p, n_t]` |
    | `gas_fractions` | `ndarray \| None` |
    | `cont_lookup_t` | `ndarray \| None` |
    | `solar_fraction` | `ndarray \| None` |
    | `rayleigh` | `Rayleigh \| None`; `Rayleigh(subtype: int, gases: list[int] \| None, coeff: ndarray[n_band] \| ndarray[n_band, n_gas])` |
    | `planck` | `PlanckTable \| PlanckPoly \| None`; `PlanckTable(t_ref: float, theta: ndarray[n], values: ndarray[n_band, n])`, where `theta = T / t_ref` as stored in the `_k` file (`read_spectrum.F90:1838`); `PlanckPoly(t_ref: float, coeffs: ndarray[n_band, degree+1])` |
    | `aerosols` | `list[int]`; block 0 aerosol list, kept so verbatim blocks 11/15 still read |
    | `nd_sub_band_gas` | `int \| None`; written only when `sub_band_k_text` is set |
    | `legacy_continuum` | `LegacyContinuum \| None`; blocks 8 and 9 (`index_water`, per-band continua, k and scaling), parsed so the writer can re-emit them |
    | `verbatim_blocks` | `list[str]` |
    | `sub_band_k_text` | `str \| None` |
- Produces `read_spectral_file(path: str) -> SpectralFile` (reads `path` and `path + "_k"`), `write_spectral_file(spec: SpectralFile, path: str) -> None`.
- Layouts: copy them exactly from `out_spectrum.f90` (writer) and `read_spectrum.F90` (reader) in `SOCRATES_SRC/src`.
  - Parsed: blocks 0; 1; 2; 3 (subtypes 0 and 1); 4 (versions 0 and 1); 5 (version 1, lookup and analytic scaling, optional `i_scat`); 6 (table and polynomial); 8; 9; 14; 18; 19.
  - All others (10, 11, 12, 15, 17, …) are kept verbatim in file order.
  - Match block headers case-insensitively: `out_spectrum.f90` writes `version` in lowercase on some blocks.

- [ ] Step 1: tests:
  - `test_read_giri_lw_summary`: 17 bands, gases [1, 2, 13], continua [(1,1),(2,2),(3,3)], band 1 H₂O has 46 k-terms, lookup shape (46, 61, 13), CO₂ lookup has a gas-fraction axis of 2, `cont_lookup_t` has 31 temperatures.
  - `test_read_ga9_sw_summary`: 6 bands, 8 gases, block 17 kept verbatim, `nd_sub_band_gas` set.
  - `test_read_ga9_lw_formats`: `planck` is a `PlanckPoly` of degree 4; band 1 H₂O has `i_scat` and `scale_fn == 9`; analytic-scaling terms have `scale_params`; 26 aerosols; `legacy_continuum` is present.
  - `test_read_mars_lw_formats`: `block4_version == 0`; the band 1 H₂O–H₂O continuum has `overlap == 1`.
  - `test_unknown_blocks_preserved`: GA9 LW has 26 verbatim block-11 headers after write+read.
- [ ] Step 2: test `test_roundtrip_fluxes` (marker `socrates_harness`): write Giri LW/SW, GA9 LW/SW, Mars LW and the Mars SW reference to tmp. Fluxes from `column_fluxes` must equal the originals' within 1e-10 relative.
- [ ] Step 3: implement; run `pytest tests/socrates_spectral/test_specfile.py -v` → PASS.
- [ ] Step 4: commit.

### Task 3: Line data and the line-by-line kernel

**Files:**
- Create: `scripts/socrates_spectral/lines.py`, `scripts/socrates_spectral/lbl.py`
- Test: `tests/socrates_spectral/test_lbl.py` (skip if linepyline missing)

**Interfaces:**
- Produces `LineList(nu: ndarray, S296: ndarray, elower, gamma_air, gamma_self, n_air, mol_id: ndarray[int], iso_id: ndarray[int])`, sorted by `nu`.
- Produces `load_lines(gas: str, nu_min: float, nu_max: float, source: str = "linepyline") -> LineList`. `source` may also be a HITRAN `.par` path; map the isotopologue codes `'0'` → 10, `'A'` → 11, `'B'` → 12.
- Produces `adjust_lines(lines: LineList, T: float, p: float, gas_fraction: float) -> tuple[centre, S_adj (m² kg⁻¹ cm⁻¹), alpha_lorentz, alpha_lorentz_air, alpha_lorentz_self, alpha_doppler]`, matching `adjust_path.f90`:
  - partition sums and masses per isotopologue, computed once per unique `(mol_id, iso_id)` and indexed, never once per line;
  - T_ref 296 K, p_ref 101325 Pa;
  - the same n_air for self and air broadening.
- Produces `lbl.absorption(nu0: float, dnu: float, n: int, adjusted: tuple, cutoff: float, *, profile: str = "voigt", chi_factor: str | None = None, subtract_cutoff: bool = False, T: float, coarse_factor: int = 20, core_halfwidth: float = 0.5, brute: bool = False, mask: ndarray[bool] | None = None) -> ndarray[n]` in m² kg⁻¹. `chi_factor` is one of {None, "co2_perrin_hartmann_1989"}.

- [ ] Step 1: tests:
  - `test_twogrid_matches_brute`: CO₂ 640–700 cm⁻¹, cutoff 25, p 1e5, T 250, gf 1, and also p 10 Pa. Per-point relative error p99 < 2e-3; band-mean exp(−k·u) for u ∈ {1e-3, 1e-1, 10} within 1e-5.
  - `test_twogrid_high_pressure`: H₂O 300–400 cm⁻¹, cutoff 25, p 1e6 Pa, T 300 (α_L·30 > cutoff), with `subtract_cutoff` both True and False. `min(k) >= 0` when `subtract_cutoff=False`; band-mean transmission within 1e-5 of brute force.
  - `test_deterministic`: three calls are bit-identical.
  - `test_single_line_integral`: one synthetic line with cutoff 50 widths gives ∫k dν = S within 1 %.
  - `test_chi_factor_values`: at |Δν| = 50 cm⁻¹ and T = 250 K the self factor equals exp(−b1·27 − b2·20), with `ph1989_b` constants.
  - `test_adjust_lines_hand_value`: one CO₂ line at 296 K and 101325 Pa gives S_adj = S296·N_A/(M·1e-3)·1e-4 and α_L = γ_air.
- [ ] Step 2: implement, starting from `twogrid` in `scripts/experiments/socrates_spectral/lbl_spike.py` (chunked by wavenumber). The prototype is only correct when every line's core lies inside its cut-off, so make these three changes:
  1. **One line kernel for both passes:** `line_value(Δν) = 0 if |Δν| > cutoff else (voigt(Δν) − k_at_cutoff)·chi(Δν)`. Apply the operations in that order, as `corr_k_single.f90:2131-2138` does; `k_at_cutoff` is 0 unless `subtract_cutoff`. The coarse pass, the fine pass and the two interpolation nodes `va`/`vb` must all call it. Otherwise the fine pass subtracts wing values that the coarse pass never added, and k goes negative.
  2. **Per-line core half-width:** `wcore_j = min(cutoff, max(core_halfwidth, 30·(α_L,j + α_D,j)))`, rounded up to coarse nodes.
  3. **Chunk search radius:** search for lines in each chunk with `max_j wcore_j + 2·dc`, not the scalar `core_halfwidth`.
- [ ] Step 3: run `conda run -n linepyline python -m pytest tests/socrates_spectral/test_lbl.py -v` → PASS; commit.

### Task 4: Continua, cross-sections and band grids

**Files:**
- Create: `scripts/socrates_spectral/continua.py`, `scripts/socrates_spectral/bands.py`
- Test: `tests/socrates_spectral/test_continua.py`, `tests/socrates_spectral/test_bands.py`

**Interfaces:**
- Produces `bands.band_grid(lo_cm1: float, hi_cm1: float, dnu: float, excluded: list[tuple[float, float]] = ()) -> tuple[nu: ndarray, keep: ndarray[bool]]`. Grid points sit at bin centres `lo + (i+½)·dnu`; `keep` is false inside excluded ranges.
- Produces `bands.wavelength_to_cm1(bands_m) -> ndarray[n, 2]` (lo, hi in cm⁻¹, rounded to 8 significant figures as `corr_k_single.f90` lines 743–752 do).
- Produces `continua.load_cia(path) -> list[CIABlock(T, nu, sigma)]` and `continua.cia_k(blocks, nu, T, M1, M2) -> ndarray` in m⁵ kg⁻². Convert σ in cm⁵ molec⁻² as k = σ·1e-10·N_A²/(M1·M2·1e-6). Interpolate linearly in T between the bracketing blocks that cover ν, and clamp outside them (as `calc_cia_abs_int`).
- Produces `continua.mtckd_foreign_k(nu, p, T, closure: bool = False) -> ndarray` and `continua.mtckd_self_k(nu, T, closure: bool = False) -> ndarray`:
  - Both read linepyline's `absco-ref_wv-mt-ckd.nc` (`for_absco_ref`, or `for_closure_absco_ref` when `closure`) and use the radiation term and T exponent as `rtm.get_kappa_mtckd` does.
  - Both return 0 outside the file's −20 to 20 000 cm⁻¹ range (`interp(..., kwargs={"fill_value": 0.0})`), never NaN.
  - `mtckd_foreign_k` returns m² kg⁻¹ of H₂O, to be added to the H₂O lines at the dry limit: per unit H₂O mass, times the foreign-broadener density.
  - `mtckd_self_k` returns m⁵ kg⁻², for H₂O–H₂O.
- Produces `continua.load_xsc(path) -> list[XSCBlock(T, p, nu, sigma)]` and `continua.xsc_k(blocks, nu, p, T, M) -> ndarray` in m² kg⁻¹. Interpolate bilinearly in (T, log p) as SOCRATES `calc_xsc_abs_int` does. For the p = 0 sets in `ser_bdm_o3.xsc` (11 temperatures, 193–293 K) and `jpl_o2.xsc`, that reduces to linear interpolation in T, clamped at the ends.

- [ ] Step 1: tests:
  - `test_band_grid_with_exclusion`: 550–800 cm⁻¹ excluding 590–750 at dnu 1 gives `keep.sum() == 90`.
  - `test_cia_units`: synthetic σ = 1e-46 cm⁵ at one T gives k = 1e-56·N_A²/(0.044²) for CO₂.
  - `test_cia_clamps_outside_range`.
  - `test_mtckd_self_matches_linepyline`: `mtckd_self_k(nu, T)·ρ_w` equals `rtm.get_kappa_mtckd(..., p=p_H2O, T=T, p_H2O=p_H2O)` within 1e-6, where ρ_w = p_H2O·M_w/(R*·T). Both sides are in m² kg⁻¹.
  - `test_mtckd_zero_above_range`: at 25 000 cm⁻¹ both functions return 0.
  - `test_xsc_o3_peak`: the O₃ Hartley peak near 255 nm has σ ≈ 1.1e-17 cm² molec⁻¹ within 10 %.
  - `test_xsc_o3_t_interp`: in the Huggins band, the value at 243 K lies strictly between the 233 K and 253 K values wherever those differ.
- [ ] Step 2: implement; run both test files → PASS; commit.

### Task 5: Correlated-k core (port of Ccorr_k)

**Files:**
- Create: `scripts/socrates_spectral/ckd.py`
- Test: `tests/socrates_spectral/test_ckd.py`

**Interfaces:**
- Produces `optimal_k(k: ndarray, w: ndarray, tol: float, max_path: float) -> tuple[k_opt, error]`:
  - 20 log-spaced paths between `umin = max(1e-9, −log(1−tol)/k_max)` and `umax = min(10·max_path, −log(tol)/k_min)`, as `corr_k_single.f90:1362-1363, 2388-2393`;
  - Newton iteration with `optimal_k.f90`'s safeguards.
- Produces `set_g_points(k_sorted: ndarray, w_sorted: ndarray, tol: float, max_path: float, nd_k_term: int = 64) -> GPoints(ig: ndarray[int], w_k: ndarray, k_opt: ndarray, error: float)`, following `set_g_point_90.f90`. If `k_max <= k_max_grey = 0.5·√tol / max_path`, return a single grey term (`n_k = 1, w_k = [1]`).
- Produces `tau1_rank(k_ref: ndarray[n_p, n_nu], p_ref: ndarray[n_p], max_path: float, continuum: bool = False) -> ndarray[n_nu]`, the "rank2" pressure, −1 where k = 0.
  - Assert `p_ref` is strictly ascending (top to bottom).
  - Lines: integrate down from the top until Σ k(p_i)·Δp_i = max_p / max_path; `k_eff = max_p / (max_path·p_tau1)`.
  - Continua: `p_tau1 = max_p / √(max_path·k)`; `k_eff = max_p² / (max_path·p_tau1²)` (`corr_k_single.f90:1160-1200`).
  - Memory is O(n_nu), computed incrementally over pressure.
- Produces `mapping_weights(rank, nu, weight_fn, t_ref_profile, p_ref) -> ndarray`: the Planck or stellar weight at the τ = 1 temperature, normalised per pressure as `corr_k_single.f90` 1314–1338.
- Produces `fit_band(k_of_pt: Callable[[int, int], ndarray], n_pt: int, n_gf: int, ref_spectra_of_p: Callable[[int], ndarray], p_ref, t_ref_of_p, nu, dnu, keep, weight_at_T: Callable[[float], ndarray], tol, max_path) -> BandFit(n_k, w_k, ig, dnu, k_ref, lookup: ndarray[n_k, n_pt, n_gf], errors)`.
  - It streams: spectra are requested one (p, T, gf) at a time.
  - With self-broadening fractions, ranking and `ig` come from gas-fraction index `n_gf // 2` (0-based; Fortran's `n_gas_frac/2+1`), which is gf = 1.0 for {0, 1} (`corr_k_single.f90:1143`).
- Produces `fit_band_continuum(k_of_t, n_t, …, reuse: BandFit | None) -> ContFit(...)`. With `reuse`, the continuum is evaluated on the same fine grid: assert `dnu == reuse.dnu`. The continuum k is re-sorted within each g-interval (`ck_fit_k`, `corr_k_single.f90:2422-2431`), and `reuse.ig` and `reuse.w_k` are kept.

- [ ] Step 1: tests:
  - `test_optimal_k_grey`: constant k gives k_opt == k and error < 1e-12.
  - `test_optimal_k_two_values`: half k = 1, half k = 100 gives error > 0, and exp(−k_opt·u) brackets the exact transmission.
  - `test_optimal_k_umax`: the same k with `max_path` 1 and 1e5 gives different k_opt, so the paths depend on `max_path`.
  - `test_set_g_points_meets_tol`: lognormal synthetic k over 1e5 points with tol 1e-3 gives error < 1e-3 and Σw_k == 1 within 1e-12.
  - `test_transparent_band`: all k = 0 gives n_k = 1, k = 0, w = 1.
  - `test_weak_band_single_term`: k uniform in [0.1, 0.4]·k_max_grey gives n_k = 1 and w = 1.
  - `test_mapping_with_zero_k`: k with 30 % zeros gives rank −1 at the zeros and no NaN in the fit.
  - `test_tau1_rank_continuum_closed_form`: k constant in p gives `p_tau1 = max_p/√(max_path·k)`.
  - `test_fit_band_reproduces_lookup`: synthetic k(ν; p) = k0(ν)·p/p0 gives lookup k-terms that scale linearly in p within 1e-6.
  - `test_self_broadening_reference_fraction`: with gf {0, 1}, `ig` equals the `ig` of a single-fraction fit at gf = 1.
  - `test_continuum_reuse_requires_same_dnu`: a mismatched `dnu` raises `ValueError`.
- [ ] Step 2: implement; `conda run -n climt-dev python -m pytest tests/socrates_spectral/test_ckd.py -v` → PASS; commit.

### Task 6: Sources — Planck table, stellar fractions, Rayleigh

**Files:**
- Create: `scripts/socrates_spectral/sources.py`
- Test: `tests/socrates_spectral/test_sources.py`

**Interfaces:**
- Produces `planck_table(bands_cm1, exclusions, t_min=1.0, t_max=500.0, n=500) -> PlanckTable`, matching block 6 table form (`make_block_6.f90`/`calc_planck_tbl.f`). It stores `theta = T / t_ref`.
- Produces `read_solar_spectrum(path) -> SolarSpectrum(wavelength_m, irradiance_per_m, t_eff: float | None, radius_m: float | None)`. It reads the three header forms used in `SOCRATES_SRC/data/solar/`, as `read_solar_spectrum.f90` does:
  - `*BEGIN_DATA` (e.g. `lean_12`);
  - `*SCALE_DATA`/`*TEMPERATURE`/`*RADIUS`/`*BEGIN_DATA` (e.g. `trappist1`);
  - `*BEGIN_BINNED_DATA`, with columns `wl_lo, wl_hi, irrad`.

  Rows with zero wavelength are dropped.
- Produces `solar_fractions(bands_cm1, exclusions, spectrum, enhance: bool = True) -> ndarray[n_band]`, following `make_block_2_1.f90`: a Rayleigh–Jeans tail beyond the spectrum, and `enhance` assigns flux outside the outermost bands to them (Giri's script answers `y`).
- Produces `stellar_weight(nu, spectrum) -> ndarray`, the irradiance per unit wavenumber. It is F_λ interpolated linearly in λ, times λ² (`solar_intensity_90.f90`), with a tail of (R_star / 1 AU)²·B_ν(T_eff) beyond the data. Also produces `planck_weight(nu, T)`. Task 5 uses both.
- Produces `rayleigh_air(bands_cm1, exclusions, spectrum) -> ndarray[n_band]`, block 3 subtype 0 (`ip_rayleigh_total`). It ports Edlén's dry-air formula `rayleigh_scatter_air`, weighted by the stellar spectrum.
- Produces `rayleigh_per_gas(bands_cm1, exclusions, spectrum, gases: list[str]) -> ndarray[n_band, n_gas]`, block 3 subtype 1 (`ip_rayleigh_custom`). It gives one STP mass scattering coefficient per gas, ported from `rayleigh_scatter.f90`, `modules_gen/refract_re_ccf.f90` and the depolarisation factors in `gas_list_pcf.F90`. SOCRATES weights these by the layer mixing ratios at run time, so no composition is input here.

- [ ] Step 1: tests:
  - `test_planck_table_matches_giri`: our table for the 17-band TRAPPIST LW file matches Giri's `_k` Planck table, `theta` and values, within 1e-6 relative.
  - `test_planck_table_excluded_band`: GA9 band 3 at 280 K equals the band-3 range minus the band-4 range.
  - `test_read_solar_formats`: `trappist1`, `lean_12` and one `*BEGIN_BINNED_DATA` file each read with positive irradiance and no zero wavelengths.
  - `test_stellar_weight_jacobian`: for a flat F_λ, `stellar_weight` ∝ 1/ν².
  - `test_solar_fractions_match_giri`: block 2 of the 42-band TRAPPIST SW file within 1e-5.
  - `test_solar_fractions_match_mars_sun`: block 2 of `sp_sw_42_dsa_mars_sun_so2` with `sun` within 1e-4.
  - `test_rayleigh_per_gas_matches_giri`: all three gas columns (H₂O, CO₂, N₂) of block 3 in Giri's `sp_sw_42_trappist1e` within 1e-4 relative.
  - `test_rayleigh_air_matches_ga9`: block 3 of GA9 SW within 1e-4 relative.
- [ ] Step 2: implement; run → PASS; commit.

### Task 7: Recipes, build orchestration, CLI; first end-to-end file (TRAPPIST-1e LW)

**Files:**
- Create: `scripts/socrates_spectral/recipe.py`, `scripts/socrates_spectral/build.py`, `scripts/socrates_spectral/__main__.py`, `scripts/socrates_spectral/recipes/trappist1e_lw17.toml`, `scripts/socrates_spectral/README.md`
- Test: `tests/socrates_spectral/test_recipe.py`, `tests/socrates_spectral/test_build_small.py`

**Interfaces:**
- Produces `Recipe.load(path) -> Recipe`. It validates keys, and an unknown key raises `ValueError` naming it. New recipe keys beyond the spec's example:
  - `[bands] gas_order`: per band, the block 4 order. The default is recipe order; it matters for `k_eqv_scl`.
  - `[lines.<gas>] bands`: the bands the gas applies to.
  - `[continua.<pair>] bands` and `overlap`. `overlap` defaults to the referenced gas index when `use_line_weights_of` is set, and to 0 otherwise.
  - `[continua.<pair>] closure` for MT_CKD.
  - `[xsc.<gas>] file`.
  - `[weighting] enhance`.
  - `[rayleigh] mode = "air" | "per_gas"` and `gases`.
- Produces `build(recipe: Recipe, out_dir: str, *, bands: list[int] | None = None) -> str` (path of the spectral file).
  - Bands run one after another with numba threads. A band with no lines skips grid allocation and is written as transparent.
  - Results are cached per (band, absorber) in `out_dir/cache/<absorber>_b<band>.npz`, reused when the recipe hash matches.
  - The build log goes to `out_dir/<name>.build.json`.
- CLI: `python -m scripts.socrates_spectral build <recipe> [--out DIR] [--bands 1,2]`, `inspect <file>`, `compare <a> <b>`.

- [ ] Step 1: tests:
  - `test_recipe_rejects_unknown_key`.
  - `test_build_two_band_toy`: 2 bands (600–700 and 700–800 cm⁻¹), CO₂ only, a 3 p × 2 T grid, coarse dnu 0.01. The file loads in the harness, and its OLR differs from the no-CO₂ case by > 1 W m⁻².
  - `test_overlap_default`: an H₂O–H₂O continuum with `use_line_weights_of = "H2O"` gets `overlap` = the H₂O gas index.
- [ ] Step 2: implement, then build `trappist1e_lw17` (full grid) in the background; `inspect` shows 17 bands with k-term counts.
  - Use `continuum_pt_file = "socrates:continua/pt_cont_100_400"` (31 T, 100–400 K), which is the grid in Giri's compiled `_k`. His script points at `pt_cia_1bar` (13 T), but that is not what the file contains.
  - N₂–N₂ CIA comes from `ref:hitran_files/N2-N2_2021.cia`; `ref:` resolves against `SOCRATES_REF_DIR`.
  - H₂O–H₂O `overlap = 0`, to match Giri. Record in the build log that the THAI Mars file uses 1.
- [ ] Step 3: commit.

### Task 8: Remaining recipes and builds

**Files:**
- Create: `scripts/socrates_spectral/recipes/{trappist1e_sw42,mars_lw17,mars_sw42,earth_ga9_lw,earth_ga9_sw}.toml`

- [ ] Step 1: write recipes from the reference files. Take bands and grids from the reference `_k` headers, and max paths and tolerances from Giri's scripts and THAI conventions. Per file:
  - **TRAPPIST SW:** H₂O lines with `-k -x` and H₂O–H₂O only in bands 7–42, as Giri's script does.
  - **Mars:** continua on `pt_cont_100_400`; H₂O–H₂O `overlap = 1`, as in the THAI file. Rayleigh `per_gas` for [H₂O, CO₂, N₂, Ar], as `sp_sw_42_dsa_mars_sun_so2`. The Sun is `socrates:solar/sun`.
  - **Earth:**
    - GA9 bands with exclusions, and GA9's per-band `gas_order`.
    - H₂O, CO₂, O₃ and CH₄ lines; in the SW, also O₂ lines plus the xsc files `ser_bdm_o3.xsc` and `jpl_o2.xsc`.
    - MT_CKD foreign continuum added to the H₂O lines; MT_CKD self in blocks 18/19 with `overlap` = the H₂O index.
    - Rayleigh `air`.
    - Ranking `ip_ck_tol` (as Giri's script). GA9 used pressure-binned ranking (`-b`), so k-term values in wide bands will differ from GA9's; this is expected and is noted in the report.
  - Clouds use `copy_from` the reference file.
  - **`gas_order` for TRAPPIST and Mars** comes from `scripts/experiments/socrates_spectral/gas_order/choose_gas_order.py`. For each band, that script picks the first gas that minimises the worst-case band heating-rate error under `k_eqv_scl`, against exact random overlap, over the recipe's validation columns. The 2026-12-13 result for Giri's files is in `scripts/experiments/socrates_spectral/gas_order/changes.json` and is reused here: TRAPPIST LW bands 6–9 and 17 are CO₂-first and all others H₂O-first; for the THAI Mars LW and both SW files, keep the reference files' order. Move `gas_order/run_case.py` onto the Task 1 harness (which gains `gas_overlap`) and rename it to `choose_gas_order.py`.
- [ ] Step 2: build all five; each loads in the harness (`inspect` + a one-column flux call).
- [ ] Step 3: commit recipes (outputs stay in `debug_data/`).

### Task 9: Validation and report

**Files:**
- Create: `scripts/experiments/socrates_spectral/compare_fluxes.py`, `scripts/experiments/socrates_spectral/radiative_equilibrium.py`, `scripts/experiments/socrates_spectral/compare_kdist.py`, `scripts/experiments/socrates_spectral/REPORT.md`

**Interfaces:**
- Consumes: `harness.column_fluxes`, `read_spectral_file`, climt `RRTMGLongwave`/`RRTMGShortwave` (climt-dev).
- Produces: figures and a table of TOA/surface fluxes, heating-rate RMS differences and RE surface/tropospheric temperature differences for each planet, ours vs reference (and Earth vs RRTMG).

- [ ] Step 1: flux comparison on standard columns, each with its own `r_gas`. Every file runs with the default `k_eqv_scl`, and the exact-random-overlap run of the same file is the reference that the default must match:
  - Earth MLS-like;
  - Mars, 610 Pa CO₂;
  - TRAPPIST Ben1 (1 bar N₂ + 400 ppm CO₂), Ben2 (1 bar CO₂) and Hab1 (with H₂O).

  Also add TRAPPIST Hab2 (1 bar CO₂ with H₂O) and Mars with H₂O. Report, per file, the worst band heating-rate error of `k_eqv_scl` against exact random overlap. Target: ≤ 0.1 K/day below 100 hPa and ≤ 10 % of the exact value above it.
- [ ] Step 2: RE driver, run with any flux function (harness file A, harness file B, RRTMG). Conventions:
  - 50 layers, time-stepped ΔT = −(g/c_p)·∂F_net/∂p·Δt, with a slab surface;
  - **fixed q(p)**, not fixed RH, so water-vapour feedback does not amplify small flux differences;
  - per-planet `c_p` and `r_gas` (air 1004 / 287.05; CO₂ 840 / 188.9);
  - the same `cos_zen`, `solar_irrad`, surface albedo and surface emissivity of 1 in every scheme;
  - converged when max |dT/dt| < 1e-3 K day⁻¹.
- [ ] Step 3: write `REPORT.md` with the numbers against the spec's targets, saying plainly where we miss; commit.
