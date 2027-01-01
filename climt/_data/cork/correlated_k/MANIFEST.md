# Shipped correlated-k tables

The Hab1, Hab2, Mars and Titan tables are built from HITRAN lines (all
isotopologues of every gas; lines cut at 25 cm⁻¹ for H₂O and 100 cm⁻¹ for the
other gases), the MT_CKD 4.3 H₂O continuum and HITRAN CIA by
`python -m scripts.spectral build` (see "Regenerating"). They replaced the
linepyline-built tables on 2026-12-22; what changed, by how much and why is in
`debug_data/spectral/cork_revalidation.md`.

The Earth LW tables (`earth_lw`, `earth_high_res_lw`, `earth_low_res_lw`) are
built the same way, with ln k interpolated in T and ln p (their
`k_interpolation` attribute), from the recipes named below.

The Earth SW tables (`earth_low_res_sw`, `earth_sw`) are also built this way, with
the O₃ and O₂ cross-sections of SOCRATES. Their g-points count sunlight
(`sun_lean`), with a g split per band, and CO₂ is an axis of the main k. The
default table of `CorkCloudOptics` fits both.

The tables of the three paragraphs above were rebuilt on 2027-01-01, from the same recipes and
line files, with line wings computed at most 0.2 cm⁻¹ apart (climt issue 299). Before, the wings were
interpolated over 2 cm⁻¹ (10 cm⁻¹ for Titan) and the absorption between lines was too high. Only the
absorption coefficients changed. `earth_high_res_lw` is the exception: the file in the release
`cork-tables-v1` is still the old one, until a new release replaces it.

The Venus tables are derived from **G. Chaverot's Zenodo
dataset 16795590** (CC-BY 4.0, https://zenodo.org/records/16795590), re-binned
to cork resolution by `scripts/generate_cork_tables.py`.

SW bands of every other table: `3250, 8000, 14000, 30000` cm⁻¹.

## File listing

| File | Planet | Kind | Bands (cm⁻¹) | g-pts | sha256 |
|---|---|---|---|---|---|
| earth_lw.nc, .npz | Earth; H₂O, CO₂, O₃, CH₄, N₂O at runtime amounts | **DEFAULT** LW (`CorkLongwaveRadiation(optics="correlated_k")`); since 24 Dec 2026 with an edge at 1210 cm⁻¹ in place of 1250 and a g split per band; recipe `scripts/spectral/recipes/cork/earth_lw.toml` | 10…3250 (14-band) | 3 | `9ffd4d25d1192a92f80286485e8fc87ba1068f5be2509dab40bba9814288a319` |
| earth_high_res_lw.npz | as above | high-resolution LW, 17 MB; **not in this directory**: `load_k_table` downloads it on first use from the GitHub release `cork-tables-v1` into `~/.cache/climt/cork` (`$CLIMT_CORK_DATA_DIR`); the sha256 is the `.npz`'s; recipe `scripts/spectral/recipes/cork/earth_high_res_lw.toml` | 10…3250 (18-band) | 8 | `6a2453b18476fda492513537a9c73c2c2237dbea7f6533a7e54aa797ec861bf2` |
| earth_low_res_lw.nc, .npz | Earth; H₂O and CO₂ at runtime amounts | LW without the minor gases: `earth_lw` minus O₃, CH₄ and N₂O, the same 14 bands × 3 g (since 23 Dec 2026; it replaced the 14 × 8 table built from `earth_hifi_lw.toml`, whose OLR was up to 5.2 W m⁻² too low); recipe `scripts/spectral/recipes/cork/earth_low_res_lw.toml` | 10…3250 (14-band) | 3 | `0c32f5c7f8ea10d4329e6a402527388315a9498e811d1841501b9d47cccbccc6` |
| earth_low_res_sw.nc, .npz | Earth; H₂O, CO₂, O₃, O₂, CH₄ at runtime amounts | **DEFAULT** SW (`CorkShortwaveRadiation(optics="correlated_k")`), since 24 Dec 2026, when it replaced a 3-band H₂O-only table from Chaverot's data; clear-sky fluxes within 3.4 W m⁻² of line-by-line; recipe `scripts/spectral/recipes/cork/earth_low_res_sw.toml` (needs `SOCRATES_SRC`) | 2000, 3250, 7700, 12850, 22650, 30000, 34000, 57000 | 3 | `daf1b42184a06120bc631eeed5a0719cf40f9cdc165b0fde59874c8deeb0dff8` |
| earth_sw.nc, .npz | as above | the same with more g-points; clear-sky fluxes within 1.0 W m⁻² of line-by-line; about 6 times the time in JAX, 2 in numba; recipe `scripts/spectral/recipes/cork/earth_sw.toml` (needs `SOCRATES_SRC`) | as above | 6 | `ba6f0194e2cd8b0f2b02fea314d7a15d63f5619512814f1a8972c9e905d57576` |
| mars_lw.nc | Mars (95.32% CO₂, N₂ background; spectral recipe mars_*) | LW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9); copy of `mars_lw_g8.nc`; replaces the Chaverot pair: its X_CO2 axis was written as `h2o_vmr_grid`, so CORK read it from `specific_humidity` and the atmosphere was almost transparent (spec D2/§Mars tables) | 10, 500, 800, 1800, 3250 | 8 | `27c0ae5f2b9e9ff7a1780b50238d937a1bd50f032fa600de7903df1afdb5ac27` |
| mars_lw_g2.nc | as above | LW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9) | 10, 500, 800, 1800, 3250 | 2 | `50adee34547988da93f211b5c64ef23b1b342ac4daaa49bee8bd8c0a0f0b353e` |
| mars_lw_g8.nc | as above | LW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9) | 10, 500, 800, 1800, 3250 | 8 | `27c0ae5f2b9e9ff7a1780b50238d937a1bd50f032fa600de7903df1afdb5ac27` |
| mars_sw.nc | Mars (95.32% CO₂, N₂ background; spectral recipe mars_*) | SW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9); copy of `mars_sw_g8.nc`; replaces the Chaverot pair: its X_CO2 axis was written as `h2o_vmr_grid`, so CORK read it from `specific_humidity` and the atmosphere was almost transparent (spec D2/§Mars tables) | 3250, 8000, 14000, 30000 | 8 | `711ea124ff9bbff8c428e974e19b32bc4c2ad4838ce22716ff20aa4a772fa0b0` |
| mars_sw_g2.nc | as above | SW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9) | 3250, 8000, 14000, 30000 | 2 | `f220b94f295c0741546df093437438dd09991406939bddf55e99d08bee7b252e` |
| mars_sw_g8.nc | as above | SW, dnu=0.1, Voigt, H2O grid logspace(-7, -3, 9) | 3250, 8000, 14000, 30000 | 8 | `711ea124ff9bbff8c428e974e19b32bc4c2ad4838ce22716ff20aa4a772fa0b0` |
| venus_lw.nc | Venus (H₂O+CO₂) | LW option B | 10, 500, 800, 1800, 3250 | 2 | `f308088c1cc2d6f028e44b1be3a004d4c01000d6347a4bc5bfff21dd285fe6b8` |
| venus_sw.nc | Venus (H₂O+CO₂) | SW | 3250, 8000, 14000, 30000 | 2 | `606960889f56af3b7c49e93c728be04c1a80b5555df3643cff3af94c2adbf83f` |
| tour_gray_lw.nc | — (synthetic) | LW gray fixture — constant k, calibrated at D = 2 to `tau_inf = 4` | 10, 3250 (single band) | 1 | `e3ed927874d5d7515b38a8598462a855cb51595dc585e8d02898f8ecbdc6de69` |
| titan_sw.nc | Titan (N₂+CH₄) | SW | 3250, 8000, 14000, 30000 | 2 | `7f140db1fa599d9b4070057371bd47fb763ac986edf123ac3e5ad302575a940f` |

## Format

Tables with an `h2o_vmr_grid` axis treat H₂O as a **runtime variable**
interpolated from `specific_humidity`. A netCDF attribute
`background_is_premixed = "true"` means all other gases are baked into k and
the component scales by column mass of AIR. The Earth LW table additionally
has a `co2_vmr_grid` axis for runtime CO₂ (10–10000 ppm, 10 log nodes), and the
Earth SW tables one of 6 nodes over the same range.

## Regenerating

```sh
# Earth, Hab1, Hab2, Mars, Titan: climt[dev].
python -m scripts.spectral build scripts/spectral/recipes/cork/<recipe>.toml
# The loader prefers an .npz twin over the .nc: rebuild it if an Earth table changes.
python scripts/convert_ck_table_to_npz.py climt/_data/cork/correlated_k/earth_low_res_lw.nc
# earth_high_res_lw: package the .npz with scripts/socrates_spectral_files/package_release_assets.py,
# upload the .xz to a new release, and set RELEASE_TAG and RELEASE_TABLES in
# climt/_components/cork/optics/correlated_k.py.
# <planet>_{lw,sw}.nc is a byte copy of its _g8 table.

# Venus: requires exo_k; use the `radiation` env.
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

## Tables built by scripts/spectral

Each table's netCDF attributes hold its `source` (`spectral:<recipe stem>`),
build command, recipe and recipe sha256, and the sha256 of every line file used.

| File | Atmosphere | LW bands (cm⁻¹) | SW bands (cm⁻¹) | g-pts | H2O axis | Notes |
|---|---|---|---|---|---|---|
| trappist1e_hab1_lw.nc | THAI Hab1: N2 + 400 ppm CO2 + H2O | 10, 500, 1250, 2500, 3250 | — | 8 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `ff1b5482e0a2cabb3bc904fd577ec8123cd02dc3c8ac6098cf132afb42e0f344`; copy of `_g8` (default variant) |
| trappist1e_hab1_lw_g2.nc | as above | 10, 500, 1250, 2500, 3250 | — | 2 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `7508518e707cd91a4f9da5606b0f550c4847d26bd491723cd1080d8060961c3b` |
| trappist1e_hab1_lw_g8.nc | as above | 10, 500, 1250, 2500, 3250 | — | 8 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `ff1b5482e0a2cabb3bc904fd577ec8123cd02dc3c8ac6098cf132afb42e0f344` |
| trappist1e_hab1_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 8 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `aad8541387a2d166058426355d5b567336715fdd8730383997c3222744fb6641`; copy of `_g8` (default variant); stellar source from `trappist1.npz` |
| trappist1e_hab1_sw_g2.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `66a881002cacd32e3245b62fbee7e66a8759ed17888ee42dec2e729389dff413`; stellar source from `trappist1.npz` |
| trappist1e_hab1_sw_g8.nc | as above | — | 3250, 8000, 14000, 30000 | 8 | yes | dnu=0.1, Voigt, H2O grid logspace(-7, -1, 13); sha256 `aad8541387a2d166058426355d5b567336715fdd8730383997c3222744fb6641`; stellar source from `trappist1.npz` |
| trappist1e_hab2_lw.nc | THAI Hab2: pure 1-bar CO2 | 10, 500, 1250, 2500, 3250 | — | 8 | no | dnu=0.1, Voigt; sha256 `56787a8e33212a67cdedb6f8effe5490706bdf3bcd1b02f093f6a4ab5b992800`; copy of `_g8` (default variant) |
| trappist1e_hab2_lw_g2.nc | as above | 10, 500, 1250, 2500, 3250 | — | 2 | no | dnu=0.1, Voigt; sha256 `15a2e6883485fe8a29dcaf8a360cec4e5621cb19cf8c297758fdcdcbbec183b9` |
| trappist1e_hab2_lw_g8.nc | as above | 10, 500, 1250, 2500, 3250 | — | 8 | no | dnu=0.1, Voigt; sha256 `56787a8e33212a67cdedb6f8effe5490706bdf3bcd1b02f093f6a4ab5b992800` |
| trappist1e_hab2_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 8 | no | dnu=0.1, Voigt; sha256 `6891ef6c85bb1ccca4ddb7539052bcc3ba7efc1565a1cf3277e99a495b442846`; copy of `_g8` (default variant); stellar source from `trappist1.npz` |
| trappist1e_hab2_sw_g2.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | no | dnu=0.1, Voigt; sha256 `67fa4a741f34668a89a10f0d977095eb2d5ae7951847ebeb7c5217b25eb13a2c`; stellar source from `trappist1.npz` |
| trappist1e_hab2_sw_g8.nc | as above | — | 3250, 8000, 14000, 30000 | 8 | no | dnu=0.1, Voigt; sha256 `6891ef6c85bb1ccca4ddb7539052bcc3ba7efc1565a1cf3277e99a495b442846`; stellar source from `trappist1.npz` |
| titan_lw.nc | 95% N2 + 5% CH4, incl. N2-N2 & N2-CH4 CIA | 10, 500, 1250, 2500, 3250 | — | 2 | no | CIA dominates rotational window (band 0); sha256 `cfca7698df3910aff8f16a764270bc7b231d025cb8d28c7c8944bf86c73dbf3d` |
| titan_sw.nc | as above | — | 3250, 8000, 14000, 30000 | 2 | no | Stellar source from `sun.npz`. |

THAI protocol: Turbet et al. (2022), *ApJ* 924, 10; Sergeev et al. (2022), *ApJ* 924, 11.
Titan CIA: Karman et al. (2019), HITRAN CIA database (CC-BY).
