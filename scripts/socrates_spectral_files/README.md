# SOCRATES Planet Spectral-File Sets

Earth's default `ga9` spectral files (`sp_lw_ga9`, `sp_sw_ga9`, their `_k`
tables, and `mcica_data`) are packaged inside `climt/_data/socrates/`.
The larger planetary spectral-file sets (~107 MB uncompressed, ~23.4 MB
`.xz`-compressed) are hosted as GitHub release assets on tag
`socrates-spectra-v1` and fetched on demand into climt's local cache
(`$CLIMT_SOCRATES_DATA_DIR`, else `$XDG_CACHE_HOME/climt/socrates`, else
`~/.cache/climt/socrates`) by `climt._components.socrates._spectral_files`.

## Provenance

### 1. TRAPPIST-1e N₂/CO₂/H₂O (THAI Hab1 / Ben1)
- **Files:** `sp_lw_17_trappist1e`, `sp_lw_17_trappist1e_k`,
  `sp_sw_42_trappist1e`, `sp_sw_42_trappist1e_k`
- **Source:** Local commit `3b96ef68` (`pr211`), derived from Giridharan
  Sankar's THAI spectral files (`c7ab54d6`).
- **Generation inputs:** Preserved in `trappist_1e/` (skeleton files,
  `mk_sp_*` scripts, `env_trappist1e`, `gas_fractions`, `ref_pt_trappist1e`,
  `pt_cia_1bar`, `run_all.sh`). HITRAN `.par` line lists, `.cia` continuum
  files, and the built spectral/`_k` files are omitted from git.
- **Gas-overlap fix (`3b96ef68` vs `c7ab54d6`):**
  - Only **block 4** of `sp_lw_17_trappist1e` changed relative to `c7ab54d6`,
    putting CO₂ (gas index 2) first in bands 6–9 (520–1110 cm⁻¹) and band 17
    (2000–3000 cm⁻¹).
  - SOCRATES's default gas overlap (`ip_overlap_k_eqv_scl`, code 4, used by
    `SocratesLongwave` / `SocratesShortwave` because `i_gas_overlap` is left
    at the RUNES default) treats the first gas listed in each band's block 4
    as the major absorber with its full k-terms and reduces every subsequent
    gas to one grey equivalent extinction per k-term.
  - Giri's original H₂O-first ordering caused LW stratospheric heating of the
    wrong sign on dry or CO₂-rich columns (−0.3 K/day vs +7 to +25 K/day at
    15–250 Pa for 1 bar CO₂, up to 1048 K/day top-layer error, and OLR
    3–7 W m⁻² too low).
  - Block 5 and `_k` are keyed by gas index, so `sp_lw_17_trappist1e_k` and
    the other three THAI files are byte-identical to `c7ab54d6`.
  - Under `ip_overlap_k_eqv_scl`, the reordered file matches exact random
    overlap (`ip_overlap_random`) to within 1.1 W m⁻² (OLR) and 0.08 K/day
    (heating at every level) across THAI Ben1/Ben2/Hab1/Hab2. See
    `docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md` on
    branch `worktree-socrates-spectral`.

### 2. TRAPPIST-1e CO₂-dominated (THAI Hab2 / Ben2)
- **Files:** `sp_lw_17_dsa_mars`, `sp_lw_17_dsa_mars_k`,
  `sp_sw_42_dsa_mars_trappist1`, `sp_sw_42_dsa_mars_trappist1_k`
- **Source:** Local commit `3b96ef68` (byte-identical to `c7ab54d6`; already
  agrees with exact random overlap to within 1.1 W m⁻² and 0.08 K/day under
  the default overlap).
- **Notes:** Despite the `dsa_mars` filenames, `sp_sw_42_dsa_mars_trappist1`
  uses the TRAPPIST-1 stellar spectrum and pairs with `sp_lw_17_dsa_mars` for
  CO₂-rich TRAPPIST-1e atmospheres (THAI Hab2 / Ben2). Giridharan Sankar's
  commit (`c7ab54d6` / `3b96ef68`) contains **no generation inputs** for the
  `dsa_mars` pair.

### 3. Sun-lit Mars with SO₂ and McICA
- **Files:** `sp_lw_17_dsa_mars_so2`, `sp_lw_17_dsa_mars_so2_k`,
  `sp_sw_42_dsa_mars_sun_so2`, `sp_sw_42_dsa_mars_sun_so2_k`,
  `mcica_data_mars_dsa`
- **Source:** Upstream SOCRATES 25.11 `data/spectra/mars_dsa/`. The upstream
  `mcica_data` file is renamed to `mcica_data_mars_dsa` on upload so it does
  not collide with the packaged Earth `ga9` `mcica_data`, and is mapped in
  `climt/_components/socrates/_manifest.py` (`SETS`).
- **Notes:** These files list SO₂ (`gas_id = 9`), which defaults to zero in
  `SocratesLongwave` / `SocratesShortwave` unless `trace_gases=("so2",)` is
  specified.

## Packaging and Publishing the Release

`package_release_assets.py` compresses all 13 files into `<name>.xz` assets
and prints the `RELEASE_FILES` dictionary (decompressed SHA-256 digests) for
`climt/_components/socrates/_manifest.py`.

Example packaging run from a staging directory (e.g. `~/.cache/climt/socrates`
or a scratch folder containing the 13 decompressed files, with `mcica_data`
renamed to `mcica_data_mars_dsa` via `SRC=mcica_data_mars_dsa`):

```bash
python scripts/socrates_spectral_files/package_release_assets.py \
    --output-dir build_cache/socrates-spectra-v1 \
    ~/.cache/climt/socrates/sp_lw_17_trappist1e \
    ~/.cache/climt/socrates/sp_lw_17_trappist1e_k \
    ~/.cache/climt/socrates/sp_sw_42_trappist1e \
    ~/.cache/climt/socrates/sp_sw_42_trappist1e_k \
    ~/.cache/climt/socrates/sp_lw_17_dsa_mars \
    ~/.cache/climt/socrates/sp_lw_17_dsa_mars_k \
    ~/.cache/climt/socrates/sp_sw_42_dsa_mars_trappist1 \
    ~/.cache/climt/socrates/sp_sw_42_dsa_mars_trappist1_k \
    ~/.cache/climt/socrates/sp_lw_17_dsa_mars_so2 \
    ~/.cache/climt/socrates/sp_lw_17_dsa_mars_so2_k \
    ~/.cache/climt/socrates/sp_sw_42_dsa_mars_sun_so2 \
    ~/.cache/climt/socrates/sp_sw_42_dsa_mars_sun_so2_k \
    ~/github/other_libs/socrates_2511/data/spectra/mars_dsa/mcica_data=mcica_data_mars_dsa
```

Once ready to publish the release on `CliMT/climt`:

```bash
gh release create socrates-spectra-v1 \
    --repo CliMT/climt \
    --title "SOCRATES planetary spectral files (v1)" \
    --notes "Planetary LW/SW spectral files, _k tables, and Mars McICA data for CliMT's SOCRATES 25.11 components (THAI TRAPPIST-1e, CO2-dominated TRAPPIST-1e, and SOCRATES mars_dsa)." \
    build_cache/socrates-spectra-v1/*.xz
```
