# SOCRATES spectral-file builder

Builds a SOCRATES spectral file (main file plus `_k` file) from a TOML recipe:
line-by-line k(ν) from HITRAN lines (`lines.py`, `lbl.py`), continua and
cross-sections (`continua.py`), the Ccorr_k correlated-k fit (`ckd.py`), Planck
table, stellar fractions and Rayleigh (`sources.py`), written by `specfile.py`.
Design: `docs/superpowers/specs/2026-12-13-socrates-spectral-builder-design.md`.

## Environment and commands

Two conda envs, both with the repository root on `PYTHONPATH`: builds and the
builder tests run in the `linepyline` env (they need linepyline's line data and
kernels); the harness tests (`tests/socrates_spectral/test_harness.py`) and the
Task 9 comparison scripts in `scripts/experiments/socrates_spectral/` run in
`climt-dev` (harness library, climt/RRTMG), as `harness/README.md` and `REPORT.md` show. The harness library must be built once with
`harness/build_harness.sh` (see `harness/README.md`). On this machine the
performance cores are reserved for climt runs, so confine work to the
efficiency cores and run one job at a time:

```bash
# tests
NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 taskpolicy -c background \
  env PYTHONPATH=$PWD conda run -n linepyline python -m pytest tests/socrates_spectral -q

# a full build (bands one after another, numba threads inside each spectrum)
NUMBA_NUM_THREADS=6 OMP_NUM_THREADS=6 taskpolicy -c background \
  env PYTHONPATH=$PWD conda run -n linepyline \
  python -m scripts.socrates_spectral build scripts/socrates_spectral/recipes/trappist1e_lw17.toml

python -m scripts.socrates_spectral inspect <spectral file>
python -m scripts.socrates_spectral compare <a> <b> [--fluxes --r-gas 287.05 --gas co2=6.07e-4 --overlap k_eqv_scl]
```

Never use multiprocessing or `pytest -n` with the numba kernels.

`--overlap random_resort_rebin` in `compare --fluxes` (and in the harness) is random overlap with resorting but no rebinning: the harness leaves `n_esft_red` unset. REPORT.md labels it `random_resort`.

`build` options: `--out DIR` (default `debug_data/socrates_spectral/<recipe file
stem>/`), `--bands 1,2` (compute only these bands and write a file holding only
them, `<name>_bands_1_2`, renumbered, without copied cloud blocks; for checking).

## Outputs

In the output directory:

- `<name>`, `<name>_k`: the spectral file.
- `<name>.build.json`: the build log — the recipe, its sha256, git commit,
  environment, line-data provenance, notes, and per band and absorber the
  number of lines and wavenumbers, k-terms, g-point and worst lookup-fit
  errors, time and whether the result came from the cache. It is rewritten
  after every absorber, so it shows progress during a build.
- `cache/<absorber>_b<band>.npz`: one fit per (band, absorber), e.g.
  `CO2_b7.npz`, `H2O-H2O_b7.npz`. A fit is reused when its hash matches: the
  hash covers the absorber's recipe section (with defaults filled in), the
  band limits and excluded ranges, the (p, T) or T grid, the weighting, the
  line or continuum data (linepyline version, or the sha256 of the file), the
  fit it reuses g-intervals from, and `build.CACHE_VERSION`. Editing one
  absorber, `gas_order` or `overlap` refits nothing else. A stopped build
  restarts where it stopped.

## Recipe schema

Units are in the key names: cm⁻¹, Pa, K, kg m⁻² (line paths), kg² m⁻⁵ (continuum
paths). Any key not listed here is an error. Paths: `socrates:<rel>` resolves
against `SOCRATES_DATA` (default `$SOCRATES_SRC/data`), `ref:<rel>` against
`SOCRATES_REF_DIR` (default
`debug_data/socrates_spectral/reference/spectral_files_THAI`), other relative
paths against the recipe's directory.

| key | meaning |
|---|---|
| `name` | file name of the spectral file |
| `source` | `"thermal"` (LW) or `"solar"` (SW) |
| `description`, `notes` | free text; `notes` (a list, or a single string) is copied into the build log |
| `[bands] edges_cm1` | `[[lo, hi], ...]` in cm⁻¹ (stored as wavelengths in m, as prep_spec does) |
| `[bands] from_reference` | take band limits (and exclusions) from a spectral file instead |
| `[bands] exclude` | `{band = [excluded bands]}` (block 14); excluded wavenumbers drop out of the k fit, Planck table and solar fractions. If given, it replaces all exclusions taken from `from_reference` (bands it does not list get none) |
| `[bands.gas_order]` | `band = ["CO2", "H2O"]`: block 4 order of that band. Default: recipe order. Under SOCRATES's default overlap `k_eqv_scl` the first gas is the major absorber and the others are grey, so this matters |
| `[grid] pt_file` | SOCRATES `*PTVAL` file of lookup (p, T) pairs (one row per pressure), or `pressures_pa` + `temperatures_k` (same T at every p, or one row per p) |
| `[grid] continuum_pt_file` | `*PTVAL` file whose temperatures tabulate the continua, or `continuum_temperatures_k` |
| `[weighting] kind` | `"planck"` (Ccorr_k `+p`) or `"stellar"`; default by `source`: `"planck"` for thermal, `"stellar"` for solar; `file` = stellar spectrum (needed for `"stellar"`); `enhance` (default true) = make_block_2 adds the flux outside the bands to the end bands |
| `[lines.<GAS>] max_path_kg_m2` | maximum absorber path of the fit (Ccorr_k `-l`) |
| `cutoff_cm1` | line cut-off (`-c`, which takes m⁻¹) |
| `resolution_cm1` | fine grid spacing (`-i`, m⁻¹). Default 0.001 (LW), 0.005 (SW) |
| `tolerance` | RMS transmission tolerance (`-t`). Default 1e-3 (LW), 5e-4 (SW) |
| `self_broadening_fractions` | gas fractions of the lookup table (`-sb`); absent = not self-broadened (fraction 0) |
| `line_profile` | `"voigt"` or `"co2_perrin_hartmann_1989"` (Voigt × χ, `-lp 2`) |
| `subtract_cutoff_value` | subtract the line value at the cut-off (`-k`). As in SOCRATES, applied to H2O only |
| `foreign_continuum` | H2O only: `"mt_ckd"` or `"mt_ckd_closure"`, MT_CKD 4.3 foreign continuum added to the line k (`-x`) |
| `continuum_bands` | bands where `subtract_cutoff_value` and `foreign_continuum` apply (default: all the gas's `bands`); elsewhere the gas is fitted without `-k -x`, as the reference SW scripts do for H2O in the visible (a separate Ccorr_k call) |
| `source` | `"linepyline"` (HITRAN 2024 netCDF, isotopologue 1 only; default) or a HITRAN `.par` path |
| `source_by_band` | `{band = source}`: lines for those bands from another source (e.g. a HITRAN `.par` with every isotopologue); other bands use `source` and keep their cached fits |
| `bands` | bands the gas has k-terms in (default all) |
| `[xsc.<GAS>] file` | HITRAN `.xsc` cross-sections; added to the gas's line k, or the gas's only absorption (then also `max_path_kg_m2`, `resolution_cm1`, `tolerance`); `bands` |
| `[continua.<G1>-<G2>] source` | `"mt_ckd_self"` (H2O-H2O) or `"hitran_cia"` (`file` = `.cia`) |
| `max_path_kg2_m5`, `resolution_cm1`, `tolerance`, `bands` | as for lines |
| `use_line_weights_of` | reuse that gas's g-intervals (Ccorr_k `-lw`); resolution must match the gas's |
| `overlap` | block 19 `i_cont_overlap_band`. Default: the index of `use_line_weights_of`'s gas, else 0 |
| `closure` | MT_CKD closure flag (no effect on the self continuum) |
| `[rayleigh] mode` | solar only: `"air"` (block 3 subtype 0) or `"per_gas"` with `gases` (subtype 1) |
| `[clouds] copy_from` | copy blocks 10 and 12 from a spectral file with the same bands |
| `[planck_table]` | thermal only: `t_min`, `t_max`, `n` (default 1, 500, 500) |

Gas indices in block 0: line gases in recipe order, then cross-section-only
gases, continuum-only gases and Rayleigh-only gases.

A gas listed in a band whose wavenumber range (± cut-off) holds no lines, and
that has no foreign continuum or cross-sections there, is written as one
transparent k-term without computing any spectrum; likewise a continuum that is
zero across a band.

## Recipes

Each recipe's `notes` list where it differs from the reference, and its
comments give the Ccorr_k option each key stands for.

- `recipes/trappist1e_lw17.toml`: Giri's TRAPPIST-1e LW (17 bands), with MT_CKD
  H2O continua and k_eqv_scl gas order.
- `recipes/trappist1e_sw42.toml`: Giri's TRAPPIST-1e SW (42 bands, TRAPPIST-1
  weighting); H2O without `-k -x` in bands 1-6, as his script.
- `recipes/mars_lw17.toml`, `recipes/mars_sw42.toml`: the THAI/ROCKE-3D DSA Mars
  LW file and SOCRATES's Sun-weighted `sp_sw_42_dsa_mars_sun_so2` (without SO2);
  CO2 self-broadening fractions {0.9, 1}, H2O-H2O overlap 1.
- `recipes/earth_ga9_lw.toml`, `recipes/earth_ga9_sw.toml`: GA9's bands (with
  its exclusions), lookup grid, absorbers per band and block 4 order, for H2O,
  CO2, O3, CH4 (+ O2 lines, O3 and O2 cross-sections in the SW), with
  tolerance ranking instead of GA9's binning.
