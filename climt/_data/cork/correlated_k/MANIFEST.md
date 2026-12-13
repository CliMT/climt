# Shipped correlated-k tables

The Earth LW table (`earth_low_res_lw`) is built from HITRAN 2024 line data via
the [linepyline](https://github.com/rodrigo-caballero/linepyline) pipeline (MT_CKD 4.3
H₂O continuum, decoupled log-X interpolation, runtime CO₂ axis). All other
planet tables are derived from **G. Chaverot's Zenodo dataset 16795590**
(CC-BY 4.0, https://zenodo.org/records/16795590), re-binned to cork
resolution by `scripts/generate_cork_tables.py`.

SW bands are unchanged across all planets: `3250, 8000, 14000, 30000` cm⁻¹.

## File listing

| File | Planet | Kind | Bands (cm⁻¹) | g-pts | sha256 |
|---|---|---|---|---|---|
| earth_low_res_lw.nc | Earth (CO₂ 10–10000 ppm runtime axis) | **DEFAULT** LW — 14-band candD-class, decoupled+log-X H₂O continuum, runtime CO₂ | 10…3250 (14-band) | 8 | `3192c45f2c4bad5243023177841089568270f246280bc5bbbe0dc74bac74b760` |
| earth_low_res_sw.nc | Earth (376 ppm CO₂) | SW | 3250, 8000, 14000, 30000 | 2 | `8709799c08dfaaf015a81a931c1eec699649559803b8fd2831eeed68d6360bda` |
| mars_lw.nc | Mars (CO₂+N₂) | LW option B | 10, 500, 800, 1800, 3250 | 2 | `94e61290e54be8f3552b7762014bc09443bd5e7f0d94d39932c726c4198d78c7` |
| mars_sw.nc | Mars (CO₂+N₂) | SW | 3250, 8000, 14000, 30000 | 2 | `8e186ac238e1bf7f562348f3fc70bbc006358efeb4f0d26c4aab7756a73157bb` |
| venus_lw.nc | Venus (H₂O+CO₂) | LW option B | 10, 500, 800, 1800, 3250 | 2 | `f308088c1cc2d6f028e44b1be3a004d4c01000d6347a4bc5bfff21dd285fe6b8` |
| venus_sw.nc | Venus (H₂O+CO₂) | SW | 3250, 8000, 14000, 30000 | 2 | `606960889f56af3b7c49e93c728be04c1a80b5555df3643cff3af94c2adbf83f` |
| tour_gray_lw.nc | — (synthetic) | LW gray fixture — constant k, calibrated at D = 2 to `tau_inf = 4` | 10, 3250 (single band) | 1 | `e3ed927874d5d7515b38a8598462a855cb51595dc585e8d02898f8ecbdc6de69` |
| titan_sw.nc | Titan (N₂+CH₄) | SW | 3250, 8000, 14000, 30000 | 2 | `4bf51da4acf81bce009d4e0e3bc379ccde89ba5d1102effb79cf6bcc3947bac1` — solar_source_per_gpoint ×2 (builder divided by ngpt; see 2026-12-14 Phase 3 spec D1) |

## Format

Tables with an `h2o_vmr_grid` axis treat H₂O as a **runtime variable**
interpolated from `specific_humidity`. A netCDF attribute
`background_is_premixed = "true"` means all other gases are baked into k and
the component scales by column mass of AIR. The Earth LW table additionally
has a `co2_vmr_grid` axis for runtime CO₂ (10–10000 ppm, 10 log nodes).

## Regenerating

```sh
# Earth LW: requires linepyline env (exact flags: see "Build commands" below).
python scripts/generate_cork_tables_linepyline.py --scenario earth_hifi --kind lw \
    --ngpt 8 --dnu 0.1 --line-shape pseudovoigt --decouple-continuum \
    --output climt/_data/cork/correlated_k/earth_low_res_lw.nc
python scripts/convert_ck_table_to_npz.py climt/_data/cork/correlated_k/earth_low_res_lw.nc

# Planet tables (Mars, Venus, SW): requires exo_k; use the `radiation` env.
python scripts/regenerate_shipped_cork_tables.py \
    --chaverot-dir /path/to/correlated-k_tables
shasum -a 256 climt/_data/cork/correlated_k/*.nc
```

The `.npz` files in this directory are pre-existing unit-test fixtures and
are not subject to the Chaverot provenance above. `single_band_unit_lw.nc`
is a synthetic constant-k fixture for the grey-limit unit test.

`single_band_gray_lw.nc` is a synthetic single-band, constant-k fixture whose
diffusivity-scaled column optical depth is calibrated to climt's **default**
gray longwave optical depth (`tau0 * (1 - p/ps)`, `tau0 = 1`; see the
`longwave_optical_depth` entry in `climt/_core/initialization.py`). It lets the
CORK component stand in for `GrayLongwaveRadiation` as the "gray" baseline of
the in-browser radiative-equilibrium demo. Regenerate (scipy-free) with

```sh
python scripts/generate_gray_default_table.py \
    --output climt/_data/cork/correlated_k/single_band_gray_lw.nc
python scripts/convert_ck_table_to_npz.py \
    climt/_data/cork/correlated_k/single_band_gray_lw.nc
```

and verify with `tests/test_gray_default_table.py`.

`tour_gray_lw.nc` is a synthetic single-band, constant-k fixture for the
Modelling Tour's gray-equilibrium page. Unlike `single_band_gray_lw` (calibrated
at cork's default D = 1.66), it is calibrated at the **EC2213 course notes'
D = 2** to a D-scaled column optical depth of `tau_inf = 4`. The notes' `tau` is
the diffusivity-scaled depth, so the page must construct the component with
`diffusivity_factor=2.0` for the analytic solution to hold. Regenerate with

```sh
python scripts/generate_gray_default_table.py \
    --output climt/_data/cork/correlated_k/tour_gray_lw.nc \
    --total-optical-depth 4.0 --diffusivity 2.0
python scripts/convert_ck_table_to_npz.py \
    climt/_data/cork/correlated_k/tour_gray_lw.nc
```

## linepyline-derived tables

Built offline by `scripts/generate_cork_tables_linepyline.py` from
HITRAN 2024 line data (via the [linepyline](https://github.com/rodrigo-caballero/linepyline)
package) plus MT_CKD 4.3 (H2O continuum) and HITRAN CIA 2021/2024 (Titan
N2-N2, N2-CH4).

| File | Atmosphere | LW bands (cm⁻¹) | SW bands (cm⁻¹) | g-pts | H2O axis | Notes |
|---|---|---|---|---|---|---|
| trappist1e_hab1_lw.nc | THAI Hab1: N2 + 400 ppm CO2 + H2O | 10, 500, 1250, 2500, 3250 | — | 2 | yes | Covers THAI Ben1 (radiation identical). |
| trappist1e_hab1_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | yes | Stellar source from `trappist1.npz`. |
| trappist1e_hab2_lw.nc | THAI Hab2: pure 1-bar CO2 | 10, 500, 1250, 2500, 3250 | — | 2 | no | Covers THAI Ben2. |
| trappist1e_hab2_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | no | |
| titan_lw.nc | 95% N2 + 5% CH4, incl. N2-N2 & N2-CH4 CIA | 10, 500, 1250, 2500, 3250 | — | 2 | no | CIA dominates rotational window (band 0). |
| titan_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | no | Stellar source from `sun.npz`. |

### Build commands

All in the `linepyline` env, from the repository root, with linepyline 0.1.0
(HITRAN 2024, MT_CKD 4.3; unchanged since 2026-05-12) and numba's default thread
count. The script's defaults have changed since these were built, so every flag is
given. "Verified" means a rebuild with the command reproduces the shipped
k-coefficients (exactly, or to float32 rounding apart from the race nodes noted
below); "inferred" means the flags are the defaults at the time of the commit.

| File | Command (`python scripts/generate_cork_tables_linepyline.py …`) | Status |
|---|---|---|
| earth_low_res_lw.nc (+ `.npz` via `convert_ck_table_to_npz.py`) | `--scenario earth_hifi --kind lw --ngpt 8 --dnu 0.1 --line-shape pseudovoigt --decouple-continuum` | verified on two CO₂ slices |
| trappist1e_hab1_lw.nc | `--scenario trappist1e_hab1 --kind lw --ngpt 2 --dnu 0.5 --line-shape lorentz --binning` | inferred |
| trappist1e_hab1_sw.nc | `--scenario trappist1e_hab1 --kind sw --ngpt 2 --dnu 0.5 --line-shape lorentz --binning` | inferred |
| trappist1e_hab2_lw.nc | `--scenario trappist1e_hab2 --kind lw --ngpt 2 --dnu 0.5 --line-shape lorentz --binning` | verified |
| trappist1e_hab2_sw.nc | `--scenario trappist1e_hab2 --kind sw --ngpt 2 --dnu 1.0 --line-shape lorentz --binning` | verified (bitwise); **dnu = 1.0, not 0.5** |
| titan_lw.nc | `--scenario titan --kind lw --ngpt 2 --dnu 0.5 --line-shape lorentz --binning` | inferred |
| titan_sw.nc | `--scenario titan --kind sw --ngpt 2 --dnu 0.5 --line-shape lorentz --binning` | inferred |

Tables built from now on carry their command, linepyline version, numba thread
count and the state of the two kernel fixes below as global attributes
(`build_command`, `linepyline_version`, `numba_threads`,
`linepyline_race_fixed`, `linepyline_edge_weight_fixed`).

**Known defects of the build, measured 2026-12-13**
(`scripts/experiments/linepyline_race/REPORT.md`):

- linepyline's numba line kernels lose updates when several threads add
  overlapping line windows (fixed in rodrigo-caballero/linepyline#1). In the
  shipped tables this changed about 20 of 75,264 k-nodes per CO₂ slice of
  `earth_low_res_lw` by at most 0.5%, and the binned tables by less than 1e-5;
  the flux effect is below 1e-3 W m⁻². A rebuild on several threads with the
  unfixed kernel is not reproducible, so the script now runs numba on one thread
  unless the installed linepyline has the fix.
- The binned kernel (`--binning`, Hab1, Hab2, Titan) gave lines just beyond the
  ends of the grid a wrong weight: 2–8% k error in the first and last band
  (up to 32% at a few nodes of 2500–3250 cm⁻¹), at most 0.04 W m⁻² in Hab2
  fluxes. Fixed in rodrigo-caballero/linepyline#1 (commit `04540ba`).
- Much larger than either: the binned tables are not converged in dnu.
  Halving dnu moves Hab2 surface SW by 6 W m⁻², and dropping binning moves
  Hab2 OLR by up to 21 W m⁻². Treat the Hab1, Hab2 and Titan tables as
  qualitative until they are rebuilt without binning and checked against
  line-by-line fluxes.

THAI protocol: Turbet et al. (2022), *ApJ* 924, 10; Sergeev et al. (2022), *ApJ* 924, 11.
Titan CIA: Karman et al. (2019), HITRAN CIA database (CC-BY).
