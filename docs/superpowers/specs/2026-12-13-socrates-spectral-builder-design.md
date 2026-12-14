# A Python builder for SOCRATES spectral files — design

Date: 2026-12-13. Size: project. Branch `worktree-socrates-spectral`
(worktree `.claude/worktrees/socrates-spectral`, from `origin/develop` at dc28dfbd).
Written autonomously at Joy's request ("feel free to make a spec and
implementation plan autonomously"); every choice below not quoted from Joy is
my call and is marked as such where it matters.

## Intent and why

Giri built SOCRATES spectral files for TRAPPIST-1e (17 LW / 42 SW bands) on
PR #211, by adapting the Met Office THAI shell scripts: an `env_*` file of
hard-coded paths, `prep_spec` driven by heredoc stdin, and one `Ccorr_k` call
per gas with a dozen cryptic flags (`-lo 2 -R 1 17 -c 10000.0 -i 0.1 -l 2 1.0e+05
-t 1.0e-3 +p -lk -sb gas_fractions -lp 2 …`). Nobody can say what was computed,
how long it takes, or how to change it safely, so the group is hesitant to build
more files. The ask: a Python spectral-file builder, ideally using linepyline,
whose files for Earth, Mars and TRAPPIST-1e are "very similar" to the existing
ones; or, failing that, a Python interface to the SOCRATES tools. **The proof is
the files themselves, validated against Giri's files or against RRTMG
(SOCRATES and RRTMG give very similar radiative-equilibrium profiles).**

## What I found (the basis for the choice)

- `Ccorr_k` (SOCRATES 25.11, `src/correlated_k/corr_k_single.f90`, ~3600
  lines) is a short algorithm wrapped in a lot of I/O:
  1. line-by-line absorption on a uniform grid (`-i`, in m⁻¹: 0.1 m⁻¹ =
     0.001 cm⁻¹ for Giri's LW, 0.005 cm⁻¹ SW) with a Humlicek-W4 Voigt
     profile, no pressure shift, line cut-off `-c`, optional CO₂ χ-factor
     (Perrin & Hartmann 1989), optional subtraction of each line's value at the
     cut-off (`-k`) and an added water-vapour foreign continuum (`-x`);
  2. a wavenumber→g mapping from the pressure at which τ = 1 for the maximum
     path `max_path`, at the median temperature of each pressure (the "rank2"
     ranking), with Planck weights evaluated at the temperature of the τ = 1
     level;
  3. g-interval boundaries chosen by `set_g_point_90`: equal steps in log k
     between `k_max_grey = 0.5·√tol / max_path` and the largest k, adding
     terms until the weighted RMS transmission error over 20 log-spaced paths
     falls below `tol`;
  4. for every (p, T[, self-broadening fraction]) of the lookup grid, re-sort
     k within the band and fit one k per g-interval by Newton iteration on the
     transmission curve (`optimal_k`);
  5. the same steps for generalised continua (CIA, water self-continuum) with
     a temperature-only lookup table, optionally reusing the line k-term
     weights of another run (`-lw`).
  Every step ports cleanly to numpy/numba.
- The spectral file is plain Fortran-formatted text in numbered blocks; the
  lookup tables live in a companion `<file>_k` text file. SOCRATES's own reader
  (`radiance_core/read_spectrum.F90`) and writer (`general/out_spectrum.f90`)
  define the layouts exactly.
- Building the SOCRATES tools here needs netCDF-Fortran (absent; `corr_k` and
  `prep_spec` link it). The RUNES radiation library does not: the 174 files of
  `modules_core`, `radiance_core` and `interface_core` compile with Homebrew
  gfortran 15 as they are. A 60-line `bind(c)` harness around `runes` already
  runs GA9 and Giri's TRAPPIST files from Python. Three traps in using it
  (found in review, checked against the source):
  1. `set_spectrum(spectrum_name=…)` re-reads into a slot already in use
     without deallocating it, so loading a larger file after a smaller one
     corrupts memory. The harness must own and deallocate its spectrum
     objects.
  2. RUNES's default gas overlap (`k_eqv_scl`) treats the first gas in each
     band as the major absorber. That is H₂O in Giri's files, even on dry
     CO₂ atmospheres.
  3. Continuum and CIA optical depths scale with the layer density, so the
     harness needs the planet's gas constant (CO₂: 188.9, not 287 J kg⁻¹ K⁻¹).
- linepyline ships HITRAN 2024 line data (H₂O, CO₂, O₃, CH₄, NH₃, O₂; no
  N₂O), HAPI partition sums and MT_CKD 4.3 (data to 20 000 cm⁻¹). Its line
  files hold only the main isotopologue of each gas, as do Giri's `.par`
  files. **Its numba line-summing kernel
  has a data race**: `prange` over lines adds into a shared `kappa` array, and
  two identical calls differ by up to 23 % of the peak k (`kappa[k,i1:i2] +=`
  inside `prange`). We use linepyline's data and physics, not that kernel.
- A race-free two-grid Voigt kernel (coarse wing grid + fine core residual,
  chunked by wavenumber so each thread owns its output) computes a 60 cm⁻¹ CO₂
  band at 0.001 cm⁻¹ with 12 000 lines in 0.02 s, max error 1.6×10⁻³ against
  brute force; brute force itself takes 0.2 s. Compute is not the bottleneck.

## Approaches considered

1. **Python port of `prep_spec` + `Ccorr_k` (chosen).** Line data, partition
   sums and MT_CKD from linepyline; our own numba line kernel; the Ccorr_k
   algorithm above, step by step; a writer for SOCRATES's text format;
   recipes in TOML. Every number in the output can be traced to a line of
   Python and a recipe entry; no netCDF-Fortran, no SOCRATES binaries needed
   to *build* files. Risk: format details and algorithm details; both are
   checked by running stock SOCRATES on the files (harness below).
2. **Python driver for the SOCRATES binaries.** Generate `prep_spec` stdin and
   `Ccorr_k` command lines from a recipe, run them, parse the logs. Lowest
   risk of numerical difference, but needs netCDF-Fortran installed, keeps
   the algorithm opaque, and is what Joy asked for only if (1) is not
   feasible. It is feasible, so not pursued. Kept as the fallback if
   validation of (1) fails.
3. **Re-bin existing k-tables (Exo_k / Chaverot, as CORK does).** Fast, but
   the Chaverot tables are premixed, so per-gas k-terms with random overlap
   (what SOCRATES needs) cannot be recovered; and it is not linepyline-based.
   Rejected.

## Goals

- A Python package `scripts/socrates_spectral/` (imported as
  `scripts.socrates_spectral`, the same pattern as `scripts/cork_table_builder`)
  that builds a SOCRATES LW or SW spectral file and its `_k` file from a TOML
  recipe: `python -m scripts.socrates_spectral build <recipe.toml>`.
- Recipes, outputs and validation for three planets, using the reference
  files' band structure, lookup grids, gases and tolerances:
  - **TRAPPIST-1e**: `sp_lw_17_trappist1e` / `sp_sw_42_trappist1e` (Giri's
    recipe: H₂O, CO₂ lines, CO₂ self-broadening fractions {0, 1}; H₂O–H₂O,
    CO₂–CO₂, N₂–N₂ continua; TRAPPIST-1 BT-Settl spectrum; pt793 grid).
  - **Mars**: `sp_lw_17_dsa_mars` / `sp_sw_42_dsa_mars` style (CO₂, H₂O;
    CO₂–CO₂ CIA, H₂O–H₂O; Sun). LW is compared with the THAI
    `sp_lw_17_dsa_mars` that Giri copied. SW is compared with SOCRATES's own
    `data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2`, because the SW file
    Giri copied (`sp_sw_42_dsa_mars_trappist1`) is weighted by the TRAPPIST-1
    spectrum, not the Sun.
  - **Earth**: GA9 band structure (9 LW bands with the two band exclusions;
    6 SW bands), H₂O, CO₂, O₃, CH₄ (+ O₂ lines and O₃ UV/visible
    cross-sections in the SW), GA9's 59 × 5 (p, T) grid; compared with GA9
    and with RRTMG.
- A reader for SOCRATES spectral and `_k` files that round-trips: re-writing
  Giri's and GA9's files with our writer changes no SOCRATES flux.
- A build log next to each file (JSON): recipe, line-data provenance, git
  SHA, per band and gas the number of k-terms, fit error, transparent bands,
  timings.
- A validation-only SOCRATES harness (`scripts/socrates_spectral/harness/`):
  a build script that compiles the RUNES subset from a SOCRATES source tree
  (`SOCRATES_SRC`), `soc_harness.f90`, and a ctypes wrapper. It is a test
  tool; the production SOCRATES binding is the separate climt-fortran port
  (`feature/socrates-cffi`).
- Validation report with figures in `scripts/experiments/socrates_spectral/`
  writing to `debug_data/socrates_spectral/`:
  1. k-distribution level: band transmission vs path at a few (p, T),
     ours vs reference;
  2. instantaneous clear-sky fluxes and heating rates on standard columns,
     ours vs reference file (and, for Earth, vs RRTMG);
  3. radiative equilibrium (single column, fixed solar forcing, slab
     surface) with ours vs reference file, and Earth also vs RRTMG.

## Non-goals

- Bit-for-bit reproduction of Ccorr_k. "Very similar" is the bar (Joy).
- Cloud optical properties (`Cscatter_average`): blocks 10 and 12 are copied
  from the reference file when the bands are identical, and marked as copied
  in the build log. A Python port is a follow-up.
- Aerosols, photolysis, block 17 sub-band spectral variability, NLTE.
- N₂O, CFCs and SO₂ (no line data in linepyline). Earth comparisons set them
  to zero in every scheme.
- Shipping the generated files in the climt wheel or repository. Outputs go
  to `debug_data/` (git-ignored); whether and how to ship them (size: 20–50 MB
  of text per `_k` file) is Joy's decision with the SOCRATES port.
- Fixing linepyline's race. That is a separate upstream PR (in progress);
  this builder does not depend on it.
- GA9's pressure-binned ranking (`Ccorr_k -b`). We use the tolerance
  ranking Giri's scripts use (`-t`), so k-term values in GA9's wide bands
  will differ while fluxes should not.

## Anti-goals (failure even if it runs)

- A builder as opaque as the shell scripts: magic numbers without names,
  options that only make sense to someone who knows Ccorr_k's flags. Every
  recipe key is named for what it does and documented in the recipe schema.
- Files SOCRATES reads but silently misinterprets (e.g. units of a block, gas
  identifier order). Guarded by the round-trip test and by flux validation.
- A validation that cannot fail: every comparison prints a number with a
  stated tolerance and the report says plainly where we miss.
- Using linepyline's racy kernel anywhere in the build.

## Design

### Recipe (TOML) — `recipe.py`

One recipe builds one file (LW or SW). Example (TRAPPIST-1e LW), my call on
names:

```toml
name = "sp_lw_17_trappist1e"
source = "thermal"                  # or "solar"
[bands]
edges_cm1 = [[1, 250], [250, 340], …]   # or from_reference = "<path>"
exclude = {}                        # band index -> list of excluded band indices
[grid]
pt_file = "socrates:gases/pt793"     # SOCRATES-format *PTVAL file, or explicit
continuum_pt_file = "socrates:continua/pt_cont_100_400"   # 31 T; what Giri's _k actually contains
[weighting]
kind = "planck"                     # "planck" | "stellar" (file = …)
[lines.CO2]
max_path_kg_m2 = 1.0e5
cutoff_cm1 = 100.0
resolution_cm1 = 0.001
tolerance = 1.0e-3
self_broadening_fractions = [0.0, 1.0]
line_profile = "co2_perrin_hartmann_1989"
[lines.H2O]
max_path_kg_m2 = 1.1e3
cutoff_cm1 = 25.0
subtract_cutoff_value = true        # Ccorr_k -k
foreign_continuum = "mt_ckd"        # Ccorr_k -x (MT_CKD 4.3 instead of CAVIAR)
[continua.H2O-H2O]
source = "mt_ckd_self"; max_path_kg2_m5 = 1.1e3; use_line_weights_of = "H2O"
[continua.CO2-CO2]
source = "hitran_cia"; file = "…/CO2-CO2_2018.cia"; max_path_kg2_m5 = 1.0e6
[clouds]
copy_from = "<reference spectral file>"   # or omitted
[planck_table]
t_min = 1.0; t_max = 500.0; n = 500
```

`socrates:` paths resolve against `SOCRATES_DATA` (default: the local
SOCRATES 25.11 tree). Recipes for the six files live in
`scripts/socrates_spectral/recipes/`.

### Modules

- `specfile.py` — dataclasses for the blocks we write or read (0, 1, 2, 3, 4,
  5, 6, 8, 9, 10, 12, 14, 18, 19). These must also cover the variants found
  in the reference files: block 4 versions 0 and 1; block 5 analytic scaling
  with an `i_scat` column; block 6 polynomial form; the aerosol list in
  block 0; blocks 8/9 legacy continua and the `_k` file (gas and continuum lookup
  tables, self-broadening fractions, Planck table); `read_spectral_file`,
  `write_spectral_file`. Formats follow `out_spectrum.f90` and
  `read_spectrum.F90`. Unknown blocks are kept verbatim on read and written
  back unchanged.
- `lines.py` — line lists (linepyline HITRAN 2024 netCDF; HITRAN `.par`
  reader for Giri's files), `adjust_lines(T, p, gas_fraction)` exactly as
  `adjust_path.f90` (per-isotopologue HAPI partition sums and masses).
- `lbl.py` — numba kernel: Humlicek W4 Voigt, two-grid summation, chunked by
  wavenumber (race-free), CO₂ χ-factor, cut-off subtraction, band exclusion;
  `brute=True` path for tests.
- `continua.py` — MT_CKD 4.3 foreign (added to H₂O lines) and self (as a
  generalised continuum), HITRAN CIA reader with SOCRATES's temperature
  interpolation (`calc_cia_abs_int`), O₃ `.xsc` cross-sections.
- `ckd.py` — the Ccorr_k core: τ = 1 ranking and mapping, Planck/stellar
  weights, `set_g_points`, `optimal_k`, lookup-table fits for lines (with
  self-broadening fractions) and continua (temperature-only, optional reuse of
  line weights). Pure numpy/numba, unit-tested on synthetic spectra.
- `sources.py` — Planck table (block 6 table form), solar spectrum reader and
  band fractions (block 2), Rayleigh coefficients (block 3) ported from
  `make_block_3*.f90` / `rayleigh_scatter*.f90`.
- `build.py` — orchestration: per band and absorber, compute, fit, cache the
  result as `.npz` (restartable), assemble, write file + `_k` + build log.
- `__main__.py` — CLI: `build`, `inspect <file>` (summary table of bands,
  gases, k-terms), `compare <a> <b>`.

### Validation harness — `harness/`

`build_harness.sh` compiles `modules_core`, `radiance_core`,
`interface_core` (iterative passes resolve module order) plus
`soc_harness.f90` into `libsocharness.dylib`/`.so`; `harness.py` exposes
`column_fluxes(source, spectral_file, p_level, t_level, gases_mmr, …)`
returning total and band fluxes. Gas amounts are mass mixing ratios (RUNES's
convention). Used only by tests marked `socrates_harness` and by the
validation scripts.

### Environments

Building runs in the `linepyline` conda env (numba, xarray, linepyline);
validation and RRTMG comparisons in `climt-dev` (climt-fortran with RRTMG).
Pure-numpy parts (`specfile`, `ckd`, `sources`) are tested in `climt-dev`
too; LBL tests skip without linepyline.

## Verification (what would make this fail)

- Round trip: read → write Giri's TRAPPIST LW/SW and GA9 LW/SW; SOCRATES
  fluxes on a test column agree to 1×10⁻¹⁰ W m⁻² relative.
- LBL: two-grid vs brute force within 2×10⁻³ relative per point and 10⁻⁵ in
  band-mean transmission; numba vs pure-numpy reference identical across
  repeated runs (no race).
- `optimal_k` / `set_g_points` against hand-computable cases (single-valued
  k, two-valued k, grey limit).
- Built files load in SOCRATES; k-term counts per band within a factor of
  ~1.5 of the reference files (same tolerance, same max path).
- Flux targets (my calls, to be reported honestly either way): clear-sky
  TOA and surface net flux within 2 W m⁻² (LW) and 2 % (SW) of the reference
  file; heating rates within 0.3 K day⁻¹ below 10 hPa.
- Radiative equilibrium: surface temperature within 2 K and tropospheric
  temperatures within 3 K of the reference-file equilibrium; Earth also
  against RRTMG with the same gases. The run holds q(p) fixed, not
  relative humidity, so water-vapour feedback does not amplify small flux
  differences. Each planet uses its own c_p and gas constant.
- Every comparison of two spectral files uses the same gas-overlap method
  for both (random overlap with resorting and rebinning; Earth also with
  GA9's operational `k_eqv_scl`).

## Left to the builder

Exact block layouts (read them from `out_spectrum.f90`/`read_spectrum.F90`),
two-grid parameters (coarse spacing, core half-width) within the accuracy
test, the numba parallel layout, cache format, and the RE driver's numerics
(time step, convergence test).
