# SOCRATES Phase 3: CORK on SOCRATES's band edges — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix CORK's SW solar-source and Mars-table bugs, rebuild the planet tables on a converged recipe at 2 and 8 g-points, measure g-point accuracy against line-by-line, and compare CORK with SOCRATES band by band with causes decided by counterfactual runs.

**Architecture:** The linepyline table builder is split so absorption is sampled once per planet and spectral range, then turned into tables for any band edges and g-point count. SOCRATES spectral files are read as text in pure Python (edges, solar fractions) and copied with blocks removed for counterfactuals. Comparison and accuracy scripts live in `scripts/experiments/socrates_phase3/`; outputs go to `debug_data/socrates_phase3/`.

**Tech Stack:** Python, numpy, xarray/netCDF4, numba, linepyline (own conda env), climt CORK and SOCRATES components, pytest.

**Spec:** `docs/superpowers/specs/2026-12-14-socrates-phase3-cork-band-edges-design.md` (sections D1–D7, recipe R). Read it before any task.

## Global Constraints

- Work on branch `feature/socrates-phase3` in worktree `.worktrees/socrates-phase3` (from local `develop`, 80983b0b or later). PYTHONPATH=$PWD in the worktree. Rebuild `climt_fortran` there (SDKROOT from `xcrun --show-sdk-path`) before any SOCRATES run.
- Envs: tests and comparisons in `climt-dev`; table builds and line-by-line in `/Users/joymonteiro/miniconda3/envs/linepyline/bin/python` (no matplotlib there; freeze to `.npz`, plot in `climt-dev`).
- Recipe R for every table built here: `dnu=0.1`, `line_shape="pseudovoigt"`, `binning=False`, scenario-default continuum. g-points: 2 and 8 for all tables; also 32 for SW tables on shipped edges.
- Shipped files: `climt/_data/cork/correlated_k/<name>_g2.nc`, `<name>_g8.nc`; unsuffixed `<name>.nc` is a byte-identical copy of the chosen default (`_g2` until Joy picks after Task 7).
- Diagnostic and `_g32` tables: `scripts/experiments/socrates_phase3/tables/`, committed. Run outputs, logs, figures, `REPORT.md`: `debug_data/socrates_phase3/`.
- Solar-source convention for all SW tables: Σ_b Σ_g S[b,g]·w[b,g] = TOA irradiance, with S[b,g] = band flux (same for every g in a band).
- Expected TOA per SW table: earth 1361, mars 1361, venus 1361, titan 15, trappist1e_hab1 878, trappist1e_hab2 878 W/m².
- Mars scenario values are fixed by spec D2 (CO₂ 0.9532, N₂ background, H₂O grid 1e-7…1e-3 five nodes, T 100–320 K ×10, p logspace(−2, 3.5, 15) Pa, M 43.34 g/mol, refractivity 4.50e-4, sun, 1361 W/m², edges LW 10/500/800/1800/3250, SW 3250/8000/14000/30000).
- Never run `tests/test_hd209458b_reproduction.py`; exclude it from full-suite and `--lf` runs.
- Every tolerance added or changed carries a stated reason string, as `CASES` in `tests/test_socrates_vs_cork.py` does. No tolerance is widened to make a test pass without a reason.
- Profile plots use a log-pressure axis.

## Review Focus

1. SOCRATES SW bands run high→low wavenumber; a wrong permutation silently compares the wrong bands. → Task 3 test: mapped TOA downward band fluxes of CORK (block-2 table) and SOCRATES agree to 1e-3 relative in every band.
2. ngpt = 8 tables use non-uniform Gauss–Legendre weights; a solar source divided by ngpt or weighted wrongly would pass a 2-point test. → Task 1 test runs the solar-source identity at ngpt 2 and 8 with GL weights.
3. The unsuffixed default must equal its `_gN` variant; a stale copy would make the broadband test measure the wrong table. → Task 4 test compares SHA-256 of `<name>.nc` with the declared default variant.
4. A SOCRATES spectral-file copy that fails to parse can abort the Python process (vendored readers have no IOSTAT). → Task 5 runs every edited copy in a subprocess first and asserts a zero exit status before loading it in-process.
5. LBL and CORK layer discretisations differ; a mismatch would read as a g-point error. → Task 6 regression: the generalised LBL script reproduces `lbl_olr_tiebreak.py`'s Earth OLR to 0.01 W/m².

---

### Task 1: Solar-source fix and the normalisation test

**Files:**
- Modify: `scripts/cork_table_builder/solar_source.py:38`
- Modify: `tests/cork_table_builder/test_solar_source.py`
- Create: `tests/test_cork_sw_solar_normalisation.py`
- Create: `scripts/experiments/socrates_phase3/fix_solar_source.py`
- Modify: `climt/_data/cork/correlated_k/titan_sw.nc`, `climt/_data/cork/correlated_k/MANIFEST.md`

**Interfaces:**
- Produces: `build_solar_source_per_gpoint(spectrum, band_edges, ngpt, toa_irradiance) -> (nband, ngpt)` with S[b,g] = band flux; `EXPECTED_TOA: dict[str, float]` in the new test, keyed by table stem.

- [ ] **Step 1: Update the builder tests to the correct convention**

In `test_solar_source.py`, replace the total-sum assertion with:
```python
src = build_solar_source_per_gpoint(spectrum, band_edges, ngpt=2, toa_irradiance=878.0)
np.testing.assert_allclose(src[:, 0].sum(), 878.0, rtol=1e-6)
np.testing.assert_allclose(src[:, 0], src[:, 1])  # same flux at every g in a band
```
Add `test_solar_source_weighted_sum_ngpt8`: build with `ngpt=8`, get GL weights from `kappa_to_k_coeffs` on a dummy kappa (or `numpy.polynomial.legendre.leggauss(8)` mapped to [0,1], weights/2), assert `(src * w).sum() == approx(878.0, rel=1e-6)`.

- [ ] **Step 2: Write the shipped-table test**

`tests/test_cork_sw_solar_normalisation.py`, parametrised over every `climt/_data/cork/correlated_k/*_sw*.nc`: open with xarray, assert `(S * w).sum() == approx(EXPECTED_TOA[stem], rel=1e-4)` where `stem` strips `_sw`, `_g2`, `_g8`. Mark `trappist1e_hab1_sw` and `trappist1e_hab2_sw` `xfail(strict=True, reason="rebuilt in Task 4")`.

- [ ] **Step 3: Run; expect builder tests and titan to fail**

Run: `pytest tests/cork_table_builder/test_solar_source.py tests/test_cork_sw_solar_normalisation.py -v`
Expected: FAIL on the new builder assertions and on `titan_sw`; Hab1/Hab2 XFAIL; earth/mars/venus PASS.

- [ ] **Step 4: Remove `/ ngpt` in `solar_source.py:38`; write `fix_solar_source.py`**

The script takes a table path and ngpt, multiplies `solar_source_per_gpoint` by ngpt in place (netCDF4 `r+`, keep dtype), and refuses if Σ S·w already equals the expected TOA. Run it on `titan_sw.nc`. Update the titan SW SHA-256 in MANIFEST with one line: "solar_source_per_gpoint ×2 (builder divided by ngpt; see 2026-12-14 Phase 3 spec D1)".

- [ ] **Step 5: Run; expect pass**

Run: same command. Expected: all PASS except the two strict XFAILs.

- [ ] **Step 6: Commit**

```bash
git add scripts/cork_table_builder/solar_source.py tests/cork_table_builder/test_solar_source.py tests/test_cork_sw_solar_normalisation.py scripts/experiments/socrates_phase3/fix_solar_source.py climt/_data/cork/correlated_k/titan_sw.nc climt/_data/cork/correlated_k/MANIFEST.md
git commit -m "fix(cork): SW solar source no longer divided by ngpt; rescale titan_sw"
```

### Task 2: Builder — sample once, many tables; Mars scenario; solar override

**Files:**
- Modify: `scripts/generate_cork_tables_linepyline.py`
- Test: `tests/cork_table_builder/test_build_from_kappa.py`

**Interfaces:**
- Produces:
  - `sample_kappa(scenario_name: str, nu_min: float, nu_max: float, dnu=0.1, line_shape="pseudovoigt", binning=False, include_mtckd_continuum=True) -> tuple[np.ndarray, np.ndarray]` returning `(kappa, nu_grid)`; kappa shape `(nT, nP[, nX], nNu)` as `sample_kappa_grid` gives, CIA added.
  - `write_table_from_kappa(scenario_name, kind, kappa, nu_grid, band_edges, ngpt, output_path, solar_band_flux=None, attrs=None) -> None`. `band_edges` must lie within `[nu_grid[0], nu_grid[-1]+dnu]`; raises `ValueError` otherwise. `solar_band_flux` (nband,) W/m², if given, replaces the stellar-spectrum partition (S[b,g] = solar_band_flux[b]).
  - `build_table(...)` keeps its signature and becomes `sample_kappa` + `write_table_from_kappa` (CLI unchanged; `decouple_continuum` path stays inside `build_table` as is).
  - `SCENARIOS["mars"]` per Global Constraints.
  - CLI: `--ngpt` accepts a comma list (`2,8`); with several values, `--output` must contain `{ngpt}`.

- [ ] **Step 1: Write failing tests (no linepyline needed)**

Using a synthetic kappa (`nT=2, nP=2, nNu` on 10–100 cm⁻¹ at dnu 1, random positive, fixed seed) and monkeypatched `SCENARIOS` entry:
- `test_edges_subset_of_grid`: writing with edges `[10, 40, 100]` and `[20, 60]` both succeed; `[5, 40]` raises `ValueError`.
- `test_one_sample_two_ngpt`: tables at ngpt 2 and 8 from the same kappa have band-mean k (Σ_g w·k) equal to 1e-6 relative to each other (quadrature changes, band mean does not).
- `test_solar_band_flux_override`: SW write with `solar_band_flux=[100., 300.]`, ngpt 8 → Σ_g w·S per band equals `[100, 300]`.
- `test_mars_scenario_values`: `SCENARIOS["mars"]` matches the Global Constraints values exactly.

- [ ] **Step 2: Run; expect fail**

Run: `pytest tests/cork_table_builder/test_build_from_kappa.py -v` (climt-dev; import builder via `sys.path` as the existing builder tests do). Expected: FAIL, names undefined.

- [ ] **Step 3: Implement the split, the Mars scenario, the CLI change**

Remove the Mars entries from `scripts/regenerate_shipped_cork_tables.py` `RECIPES`.

- [ ] **Step 4: Run; expect pass; run the whole builder test folder**

Run: `pytest tests/cork_table_builder -v`. Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git commit -am "feat(cork-builder): sample kappa once, write tables per edges/ngpt; mars scenario"
```

### Task 3: SOCRATES spectral-file text tools

**Files:**
- Create: `scripts/experiments/socrates_phase3/spectral_text.py`
- Test: `tests/test_socrates_spectral_text.py`

**Interfaces:**
- Produces (pure Python, importable from the linepyline env):
  - `read_band_edges(path) -> tuple[np.ndarray, np.ndarray]`: `(nu_lo, nu_hi)` in cm⁻¹, in SOCRATES band order (block 1, wavelengths in m).
  - `cork_edges(path, lw_floor=10.0) -> tuple[np.ndarray, np.ndarray]`: ascending edge array (nband+1,) with the lowest edge raised to `lw_floor` if below it, and `perm` (nband,) such that `cork_band[perm[i]]` is SOCRATES band i. Raises if SOCRATES bands are not contiguous.
  - `read_solar_fractions(path) -> np.ndarray` (nband,) from block 2, SOCRATES order.
  - `copy_without_blocks(src, dst, block_types: set[int], header_updates: dict[str, int]) -> Path`: writes `dst` and copies `src + "_k"` to `dst + "_k"`; edits header count lines named in `header_updates` (e.g. `"Total number of generalised continua": 0`).
  - `copy_with_zero_rayleigh(src, dst) -> Path`: zeroes the Rayleigh coefficients block (type 3), copies `_k`.
  - `PLANET_FILES: dict[str, dict[str, str]]` — `{"trappist1e_hab1": {"lw": "sp_lw_17_trappist1e", "sw": "sp_sw_42_trappist1e"}, "trappist1e_hab2": {"lw": "sp_lw_17_dsa_mars", "sw": "sp_sw_42_dsa_mars_trappist1"}, "mars": {"lw": "sp_lw_17_dsa_mars_so2", "sw": "sp_sw_42_dsa_mars_sun_so2"}}`.

- [ ] **Step 1: Write failing tests** (skip each when the file is not in the SOCRATES cache, via `climt._components.socrates._spectral_files.resolve` wrapped in try/except)
- `test_edges_match_component`: for each LW and SW file, `read_band_edges` equals `1/(100·info.wavelength_long)`, `1/(100·info.wavelength_short)` from `SocratesShortwave/Longwave(spectral_file=...)._wavelength_*` to 1e-6 relative.
- `test_sw_order_descending`: SW `nu_lo[0] > nu_lo[-1]`; `cork_edges` output strictly increasing; `perm` is a permutation.
- `test_lw_floor`: first LW edge is 10.0.
- `test_solar_fractions_sum_to_one`: to 1e-4.
- `test_toa_band_flux_mapping` (Review Focus 1): CORK SW run with a diagnostic-style table built by `write_table_from_kappa` from a tiny synthetic transparent kappa on `cork_edges`, `solar_band_flux` in CORK order built as `f = np.empty(n); f[perm] = fractions * 878.0`, against `SocratesShortwave(band_fluxes=True)` on the Hab1 column: TOA downward per-band flux, mapped through `perm`, agrees to 1e-3 relative in every band.
- `test_copy_without_nothing_is_identical`: `copy_without_blocks(src, dst, set(), {})` → byte-identical file and `_k`.

- [ ] **Step 2: Run; expect fail.** `pytest tests/test_socrates_spectral_text.py -v`

- [ ] **Step 3: Implement** — block parsing on `*BLOCK: TYPE =` / `*END` lines.

- [ ] **Step 4: Run; expect pass.**

- [ ] **Step 5: Commit**

```bash
git commit -am "feat(socrates-phase3): spectral-file text tools (edges, solar fractions, block copies)"
```

### Task 4: Table builds (long-running, background)

**Files:**
- Create: `scripts/experiments/socrates_phase3/build_tables.py`, `scripts/experiments/socrates_phase3/run_builds.sh`
- Create: tables listed below; Modify: `climt/_data/cork/correlated_k/MANIFEST.md`, `tests/test_cork_sw_solar_normalisation.py`
- Create: `tests/test_cork_table_variants.py`

**Interfaces:**
- Consumes: `sample_kappa`, `write_table_from_kappa`, `SCENARIOS` (Task 2); `cork_edges`, `read_solar_fractions`, `PLANET_FILES` (Task 3).
- Produces:
  - Shipped: `climt/_data/cork/correlated_k/{trappist1e_hab1,trappist1e_hab2,mars}_{lw,sw}_g{2,8}.nc` and unsuffixed copies of `_g2`.
  - Diagnostic: `scripts/experiments/socrates_phase3/tables/{planet}_{lw,sw}_soc_g{2,8}.nc` and `{planet}_sw_g32.nc`.
  - `DEFAULT_VARIANT: dict[str, str]` in `tests/test_cork_table_variants.py` (`"g2"` for all six until Task 8).

- [ ] **Step 1: Write `build_tables.py`**

One kappa sample per (planet, kind) over the union range — LW 10–3250 cm⁻¹, SW 500–50000 cm⁻¹ — cached as float32 `.npy` in `debug_data/socrates_phase3/kappa/` (reused if present, keyed by planet, kind, recipe). From each sample write: shipped-edge tables at ngpt 2, 8 (SW also 32, to `tables/`); SOCRATES-edge tables at ngpt 2, 8 with `solar_band_flux` from block 2 (SW). Attrs record recipe, edges source and SOCRATES file name. CLI: `--planet`, `--kind`, `--dry-run` (prints jobs and the kappa array size in GB, writes nothing).

- [ ] **Step 2: Dry run**

Run: `$LPL scripts/experiments/socrates_phase3/build_tables.py --dry-run` for all six (planet, kind). Expected: 6 samples, 27 tables listed; note the largest kappa size. If any exceeds 8 GB, sample SW in two halves at 14000 cm⁻¹ and concatenate (both halves on the same dnu grid).

- [ ] **Step 3: Start the builds in the background**

`run_builds.sh` runs the six (planet, kind) jobs in sequence, logging to `debug_data/socrates_phase3/builds.log` with a status line per job. Start it with `run_in_background`. Go on to Tasks 5 and 6 while it runs.

- [ ] **Step 4: When done, verify**

Run: `pytest tests/test_cork_sw_solar_normalisation.py tests/test_cork_table_variants.py -v` after removing the Hab1/Hab2 xfails. `test_cork_table_variants.py` asserts for each of the six names: `sha256(<name>.nc) == sha256(<name>_<DEFAULT_VARIANT>.nc)` (Review Focus 3); band edges of `_g2` and `_g8` identical; Σ_g w = 1 per band. Expected: PASS.

- [ ] **Step 5: Run the broadband test with the new tables**

Run: `pytest tests/test_socrates_vs_cork.py -v`. Record the measured numbers printed by a `-s` run in `debug_data/socrates_phase3/broadband_g2.txt`. If an assertion fails, set that tolerance to measured + 10 % with reason `"pending Task 8 (tables rebuilt, tolerances not yet tightened)"`. Do not tighten anything here.

- [ ] **Step 6: MANIFEST and commit**

MANIFEST rows for the 18 shipped files: recipe, SHA-256, "verified", source `linepyline:<scenario>`; Mars rows say they replace the Chaverot pair and why. Remove the "qualitative" caveat only for rows rebuilt here.

```bash
git add climt/_data/cork/correlated_k scripts/experiments/socrates_phase3 tests
git commit -m "feat(cork): rebuild Hab1/Hab2, new Mars tables (recipe R, g2/g8); SOCRATES-edge diagnostic tables"
```

### Task 5: Counterfactual spectral-file spike (runs while Task 4 builds)

**Files:**
- Create: `scripts/experiments/socrates_phase3/counterfactual_files.py`, `scripts/experiments/socrates_phase3/check_file_runs.py`
- Test: `tests/test_socrates_counterfactual_files.py`

**Interfaces:**
- Consumes: `copy_without_blocks`, `copy_with_zero_rayleigh`, `PLANET_FILES` (Task 3).
- Produces: `make_counterfactuals(planet: str, out_dir: Path) -> dict[str, dict[str, Path]]` with keys `"no_continuum"` (blocks 18, 19 removed, header counts zeroed) and `"no_rayleigh"` (SW only), each `{"lw": path, "sw": path}`; files under `debug_data/socrates_phase3/spectral_cf/`. `check_file_runs.py <path> <lw|sw>` runs one SOCRATES call on the planet column and exits 0 on success.

- [ ] **Step 1: Write failing tests**
- `test_counterfactual_files_parse_in_subprocess` (Review Focus 4): for each planet and copy, `subprocess.run([sys.executable, check_file_runs.py, path, kind])` returns 0.
- `test_no_continuum_changes_fluxes`: Hab2 LW with `no_continuum` gives a different OLR from the original (> 0.1 W/m²).
- `test_no_continuum_band_without_continuum_unchanged`: for a band whose block-18/19 entries list no terms (found by parsing; skip if every band has terms), the per-band flux is unchanged to 1e-6 relative.
- `test_no_rayleigh_reduces_reflection`: SW TOA upward flux drops for each planet.

- [ ] **Step 2: Run; expect fail.**

- [ ] **Step 3: Implement; run; expect pass.**

If SOCRATES refuses a block-stripped file for a reason the header edit cannot fix, record it in `debug_data/socrates_phase3/REPORT.md` under "Counterfactuals not available", mark that test `skip` with the reason, and Task 9 tags those bands `unexplained`. Also record, from the files' header comments and `~/github/other_libs/socrates_2511` docs for `dsa_mars`, whether a CO₂ χ-factor (sub-Lorentzian wings) was used; write the finding with its source in the report.

- [ ] **Step 4: Commit**

```bash
git commit -am "feat(socrates-phase3): continuum- and Rayleigh-free SOCRATES spectral copies"
```

### Task 6: Shared planet columns and the LW line-by-line reference

**Files:**
- Create: `scripts/experiments/socrates_phase3/columns.py`, `scripts/experiments/socrates_phase3/dump_columns.py`, `scripts/experiments/socrates_phase3/lbl_reference.py`
- Modify: `tests/test_socrates_vs_cork.py` (import the column setup instead of defining it)

**Interfaces:**
- Produces:
  - `columns.populate_case_state(case: str, state: dict, flux_adjustment: float) -> None` and `columns.CASE_SETUP: dict` (profile name, stellar irradiance, flux adjustment) — moved verbatim from the test's `_populate_case_state` and `CASES` non-tolerance fields.
  - `debug_data/socrates_phase3/columns_{planet}.npz` with `p_int, p_mid, T_int, T_mid, Ts, q, co2_vmr, ps`.
  - `lbl_reference.py --planet P` (linepyline env) → `debug_data/socrates_phase3/lbl_{planet}.npz` with `nu, lw_up (nlev+1, nnu), lw_dn (nlev+1, nnu)` at dnu 0.1, D = 1.66, pseudo-Voigt, unbinned, continuum as the planet's scenario; rtm built with the scenario's `background_gas` and `absorbers`. `--earth-regression` reruns the `lbl_olr_tiebreak.py` MOIST case.

- [ ] **Step 1: Move the column setup; run the broadband test unchanged**

Run: `pytest tests/test_socrates_vs_cork.py -v`. Expected: same pass/fail as before the move.

- [ ] **Step 2: Earth regression first** (Review Focus 5)

Run: `$LPL lbl_reference.py --earth-regression`. Expected: total OLR equals the value `lbl_olr_tiebreak.py` prints for MOIST to 0.01 W/m² (run both). Pass p and T to linepyline exactly as the tiebreak does.

- [ ] **Step 3: Dump columns (climt-dev) and run the three planets (linepyline, background)**

Expected: three `.npz` files; OLR printed per planet; log in `debug_data/socrates_phase3/lbl.log`.

- [ ] **Step 4: Commit**

```bash
git commit -am "feat(socrates-phase3): shared planet columns; LW line-by-line reference"
```

### Task 7: Accuracy of 2 against 8 g-points (D7) — stops for Joy

**Files:**
- Create: `scripts/experiments/socrates_phase3/accuracy.py`
- Output: `debug_data/socrates_phase3/accuracy_{planet}.csv`, `debug_data/socrates_phase3/accuracy.png`, section "g-point accuracy" in `debug_data/socrates_phase3/REPORT.md`

**Interfaces:**
- Consumes: tables (Task 4), columns and LBL `.npz` (Task 6), `cork_edges` (Task 3).

- [ ] **Step 1: Implement and run `accuracy.py`** (climt-dev)

For each planet, for `_g2` and `_g8` on shipped edges and on SOCRATES edges:
- LW vs LBL (LBL binned onto the table's edges): OLR, surface downward LW, per-band TOA up and surface down, max and column-mean |ΔQ| (K/day).
- SW vs the `_g32` table (shipped edges only): absorbed SW in atmosphere and at surface, per-band, max and column-mean |ΔQ|.
- Wall time per call of CORK LW and SW, median of 20 calls, for g2 and g8.
Write the CSVs, a figure (per-band ΔF bars, g2 vs g8, one panel per planet and kind), and the report section with one table per planet. The report also states the LW flux below 10 cm⁻¹ that the raised SOCRATES edge drops (Planck integral 1–10 cm⁻¹ at the surface temperature).

- [ ] **Step 2: Check the numbers make sense**

Expected: g8 errors ≤ g2 errors in broadband OLR for each planet (if not, stop and report: that would point at an interpolation or table problem, not quadrature).

- [ ] **Step 3: Commit, then STOP and ask Joy which g-point count each planet's shipped default uses**

```bash
git add scripts/experiments/socrates_phase3/accuracy.py
git commit -m "feat(socrates-phase3): g-point accuracy vs line-by-line (LW) and g32 (SW)"
```

### Task 7a: Log-k interpolation along the H₂O axis (added 2026-12-15, Joy's decision)

**Why:** Task 7 found that `interpolate_k` blends k linearly while its weight comes from log X_H₂O, on nodes a decade apart. At X = 0.0166 (Hab1 surface) that overestimates absorption ∝ X by ≈1.8× and the self-continuum ∝ X² by ≈8×. Hab1 surface down LW is +43 W/m² against line-by-line; SOCRATES agrees with line-by-line. Counterfactual, geometric interpolation along X only: OLR 261.5 / 258.9 (g2 / g8) against LBL 257.3; surface down 297.3 / 296.3 against 310.7 (was 247.1 / 353.6). Script: `scripts/experiments/socrates_phase3/logk_check.py`.

**Files:** Modify every k-table lookup that interpolates along `h2o_vmr_grid`: `climt/_components/cork/optics/correlated_k.py` (numpy and any numba kernels), `climt/_components/cork/optics/correlated_k_jax.py`, `climt/_components/cork/lw/kernels_jax.py` if it interpolates itself. Test: `tests/test_cork_h2o_interpolation.py`.

**Rule:** along X only: k = exp((1−f)·ln k₀ + f·ln k₁), f = (ln X − ln X₀)/(ln X₁ − ln X₀) (unchanged). If k₀ ≤ 0 or k₁ ≤ 0, fall back to the linear blend (k = 0 is legitimate: no absorber lines in a g-point). T and p interpolation are unchanged (the T, p bilinear is done first at each X node, as now). The CO₂ axis is unchanged.

- [ ] **Step 1: Failing tests.** (a) Synthetic table with k ∝ X^α (α = 1 and 2) on decade nodes: interpolated k at X = 0.0166 equals the power law to 1e-10 relative, numpy and JAX. (b) A node with k = 0 gives the linear blend, no NaN or inf. (c) At an exact node X the result is unchanged from the old code. (d) numpy and JAX agree to 1e-12 on a real table (trappist1e_hab1_lw_g2.nc) for a moist column.
- [ ] **Step 2: Implement; tests pass.**
- [ ] **Step 3: Hab1 against line-by-line.** Run `logk_check.py` without the monkeypatch (the real code): the numbers above must come back.
- [ ] **Step 4: Fallout.** Run `pytest tests/test_cork_*.py tests/cork_table_builder tests/test_socrates_vs_cork.py` and every Earth CORK/RCE test that loads `earth_low_res_*`. A test that now fails is not widened silently: record old vs new value; if the new value is closer to its reference, update the expected value/tolerance with reason "log-k H₂O interpolation (Phase 3 Task 7a)"; if further, stop and report.
- [ ] **Step 5: Commit** — `fix(cork): interpolate k geometrically along the H₂O axis`

### Task 7b: Finer H₂O grids for Hab1 and Mars; rerun accuracy (added 2026-12-15)

**Files:** Modify `scripts/generate_cork_tables_linepyline.py` (`SCENARIOS`), rebuild via `build_tables.py`; regenerate `accuracy_*` outputs; commit `accuracy.py` and the `columns.prepare_state` change.

- [ ] **Step 1:** `h2o_vmr_grid`: trappist1e_hab1 `np.logspace(-7, -1, 13)`; mars `np.logspace(-7, -3, 9)` (two nodes per decade). Update `test_mars_scenario_values` (D2 said five nodes; Joy's decision 2026-12-15 supersedes it).
- [ ] **Step 2:** Dry run; the Hab1 SW kappa must fit: if float64 size > 6 GB (machine has 18 GB, shared), sample SW in two halves at 14000 cm⁻¹ as Task 4 step 2 allows. Delete the stale kappa caches for these two (planet, kind) pairs, or make sure the cache key includes the grid.
- [ ] **Step 3:** Rebuild Hab1 and Mars LW and SW (shipped `_g2`, `_g8`, `sw_g32`, `_soc_g2`, `_soc_g8`); recopy `_g2` to unsuffixed; update MANIFEST SHA rows; `pytest tests/test_cork_*.py tests/cork_table_builder tests/test_socrates_vs_cork.py` (tolerances: as Task 4 step 5).
- [ ] **Step 4:** Rerun `accuracy.py` for all three planets; commit tables, MANIFEST, `accuracy.py`, `columns.py`. Then STOP: report the LW g2 vs g8 numbers to Joy for the LW default (SW default is g8, decided).

### Task 8: Shipped default and tightened broadband tolerances (D5)

**Decisions (Joy, 2026-12-14), after Task 7b:**
- LW default g8 on all three planets, as SW. g4 was measured as a compromise (c23cfb7a) and rejected. Mean |ΔQ| against line-by-line in K/day, g2 / g4 / g8: Hab1 0.38 / 0.31 / 0.29, Hab2 0.43 / 0.31 / 0.07, Mars 5.18 / 2.73 / 0.89. Time per call: 2.1 / 2.7 / 4.0 ms.
- `test_spectrum_table::test_co2_forcing_survives_the_thinned_axis` limit 0.3 → 0.33 W/m², reason "log-k H₂O interpolation (Phase 3 Task 7a)".
- Earth LW to be rebuilt on a finer H₂O grid before the tour numbers and moist RCE equilibria are regenerated once (see "Earth H₂O grid" below).

**Done 2026-12-14 (a17cf087):** steps 1–5. Tolerances are measured + 10 %. Hab2's SW atmospheric absorption gap grew from 8 to 46 W/m² because g2's +38.5 W/m² quadrature error had hidden it. Hab2's OLR gap (42.5 W/m²) is on SOCRATES's side: CORK g8 is +0.6 from line-by-line, and SOCRATES's continuum accounts for 15.1. Both are left to Task 9.

**Earth H₂O grid (2026-12-14, done):** `earth_hifi` rebuilt with `logspace(-6, 0, 13)`. Against RRTMG on the tour sounding (`scripts/experiments/socrates_phase3/earth_h2o_grid.py`), ΔOLR / ΔLW surface down in W/m²: Ts 288 K decade grid +5.0 / −2.7, 13 nodes +5.6 / −3.4; Ts 300 K decade grid +5.4 / −0.3, 13 nodes +6.2 / −2.3. The 13-node table taken at its decade nodes reproduces the old table exactly, so this is the whole interpolation effect: the finer grid moves CORK *away* from RRTMG, and the CORK–RRTMG gap is not interpolation error. A 10-node subset (decades, plus half-decades from 10⁻³·⁵ to 10⁻¹·⁵) matches 13 nodes to 0.03 W/m². Sizes (.npz): Earth LW 2.8 → 5.2 MB (13 nodes), tour spectrum 5.9 → 10.8 MB. Joy chose the 10-node grid (2a7c3c4a: Earth LW .npz 4.0 MB, tour spectrum 8.3 MB; spectrum-table forcing 0.311 W/m², limit raised to 0.33). Tour regenerated: pages 1–6 (00ddf1bb), page 9 (17417265), moist RCE equilibria and page 12 (053a48cc); page 11 prints the same. What changed the pages' story: the window is 13 bands, 800–1198 cm⁻¹ (was 11); page 6's runaway moved from +5 % to between +7 and +8 % sunlight, last stable state 317 K, albedo-0.30 equilibrium 286.3 K (was 294.5) — the old +5 % was the interpolation bug's opacity; page 9 converges at 283.99 K, Bowen 0.28 (was 286.21, 0.20); moist RCE 278.06 K (was 279.79), sensitivity +2.09 K settled (was +2.12). Found on the way, not fixed: after a CORK call `get_default_state` sizes the band-dimensioned surface emissivity for CORK's bands, so a later RRTMG call on a fresh default state fails ("surf_emissivity: expected shape (16, 1), got (14, 1)").

**Files:**
- Modify: `climt/_data/cork/correlated_k/{planet}_{lw,sw}.nc` (copies), `tests/test_cork_table_variants.py` (`DEFAULT_VARIANT`), `tests/test_socrates_vs_cork.py` (`CASES`), `climt/_data/cork/correlated_k/MANIFEST.md`

- [ ] **Step 1: Set `DEFAULT_VARIANT` to Joy's choice (SW: g8 for all three planets, decided 2026-12-15; LW: after Task 7b); run the variant test; expect fail**
- [ ] **Step 2: Copy the chosen `_gN` files over the unsuffixed names; run; expect pass**
- [ ] **Step 3: Rerun the broadband test with `-s`, record numbers in `CASES` comments, set each tolerance to the measured difference plus a margin stated in the reason, rewrite each `reason`**: solar-halving and Mars-mislabel causes removed; CO₂–CO₂ CIA (Hab2), quadrature, the < 3250 cm⁻¹ stellar flux, and any cause Task 9 has already confirmed.
- [ ] **Step 4: Run `pytest tests/test_socrates_vs_cork.py tests/test_cork_*.py -v`; expect pass**
- [ ] **Step 5: Commit** — `git commit -am "test(cork): ship chosen g-point defaults; tighten SOCRATES broadband tolerances"`

### Task 9: Band-by-band comparison with counterfactual causes (D4)

**Files:**
- Create: `scripts/experiments/socrates_phase3/compare_bands.py`
- Create: `tests/test_socrates_vs_cork_bands.py`
- Output: `debug_data/socrates_phase3/bands_{planet}.csv`, `bands_{planet}.png`, section "Band by band" in `REPORT.md`

**Interfaces:**
- Consumes: SOCRATES-edge tables `_soc_g2`, `_soc_g8` (Task 4); `make_counterfactuals` (Task 5); `populate_case_state` (Task 6); `cork_edges`, `PLANET_FILES` (Task 3).
- Produces: `band_differences(planet, kind, cork_table, soc_file) -> pandas.DataFrame` with one row per SOCRATES band: `band, nu_lo, nu_hi, toa_up_cork, toa_up_soc, sfc_dn_cork, sfc_dn_soc, dF_toa, dF_sfc, max_dQ`.

- [ ] **Step 1: Implement `band_differences` and the runs**

Baseline: `_soc_g2` vs original file. Counterfactuals, each re-measuring ΔF per band: quadrature (`_soc_g8` vs original), continuum (`_soc_g2` vs `no_continuum` copy), Rayleigh (SW: CORK table copy with `rayleigh_coefficient` zeroed vs `no_rayleigh` copy), absorber missing (UV bands > 30000 cm⁻¹: the SOCRATES file's k-terms there belong only to gases CORK lacks; found by parsing). Tag rule, applied per band and kind on |ΔF_toa| and |ΔF_sfc|:
- `ok` if both are below the threshold `T_ok`;
- else the cause whose counterfactual removes the largest fraction, if that fraction ≥ `f_cause`;
- else `unexplained`, with "line shape (CO₂ far wings)" noted as conjecture for 500–570 and 750–860 cm⁻¹ when Task 5 found SOCRATES uses a χ-factor.
`T_ok` and `f_cause` are set from the first run and written in the report with the reason.

- [ ] **Step 2: Run for the three planets; write CSVs, figures (per-band ΔF bars coloured by tag, LW and SW, log-p heating-rate profiles for the three largest bands), and the report section**

- [ ] **Step 3: Write `tests/test_socrates_vs_cork_bands.py`**

Pins 2–4 `ok` bands per planet and kind: |ΔF_toa| and |ΔF_sfc| below measured + stated margin, each with a reason. Skips when SOCRATES files are unavailable (as Phase 2's test). Uses `band_differences` from the script via `sys.path`.

- [ ] **Step 4: Run; expect pass**

Run: `pytest tests/test_socrates_vs_cork_bands.py -v`

- [ ] **Step 5: Commit**

```bash
git add scripts/experiments/socrates_phase3/compare_bands.py tests/test_socrates_vs_cork_bands.py
git commit -m "feat(socrates-phase3): band-by-band CORK vs SOCRATES with counterfactual causes"
```

### Task 10: Records

**Files:**
- Modify: `docs/superpowers/specs/2026-12-10-cork-consolidated-design.md`, `docs/superpowers/specs/2026-12-13-socrates-cffi-design.md` (§ Phase 3)

- [ ] **Step 1:** One paragraph in the consolidated CORK spec: SW solar-source fix, Mars rebuild, Hab1/Hab2 rebuild on recipe R and the shipped g-point choice landed in SOCRATES Phase 3; point to this plan and `debug_data/socrates_phase3/REPORT.md`.
- [ ] **Step 2:** Parent spec Phase 3 section: point to the Phase 3 spec.
- [ ] **Step 2b (Joy, 2026-12-14, after Task 9):** in the unified spectral builder spec (`docs/superpowers/specs/2026-12-14-unified-spectral-builder-design.md`, branch `worktree-socrates-spectral`, 8ff80d19) add (a) an explicit CO₂ line cut-off for CORK recipes, with Task 9's evidence (linepyline's 25 cm⁻¹ vs 100 cm⁻¹ moves Hab2 LBL OLR 266 → 258 W/m², and 100 cm⁻¹ matches SOCRATES at TOA in bands 5–8 (within about 1 W/m²; at the surface band 5 is still −2.6 and band 8 −1.1 W/m²)); (b) a stage-3 check that reruns `scripts/experiments/socrates_phase3/compare_bands.py` on the rebuilt tables, since line-by-line from the same engine and line list cannot show where both depart from SOCRATES. No HITRAN download in Phase 3: all-isotopologue bands left unexplained are settled by the unified builder's stage 3.
- [ ] **Step 3:** Full suite (excluding `test_hd209458b_reproduction.py`): `pytest -x -q --ignore=tests/test_hd209458b_reproduction.py`. Expected: PASS.
- [ ] **Step 4: Commit** — `git commit -am "docs: record SOCRATES Phase 3 outcomes in CORK and SOCRATES specs"`
