# Spectral builder: CORK k-tables and SOCRATES spectral files

One command and one TOML recipe format build either a CORK k-table or a
SOCRATES spectral file. The recipe's `format` picks the back end:

- `data/`: line lists, the line-by-line engine (`lbl.py`), continua, CIA and
  cross-sections, Planck and stellar sources;
- `socrates/`: the Ccorr_k port and the spectral-file writer (`socrates/README.md`);
- `cork/`: CORK's k-distribution and netCDF writer;
- `recipes/socrates/`, `recipes/cork/`: the recipes for the shipped files.

Design: `docs/superpowers/specs/2026-12-14-unified-spectral-builder-design.md`.

## Commands

Run from the repository root, with it on `PYTHONPATH`:

```bash
python -m scripts.spectral build RECIPE.toml [--out DIR] [--bands 1,2]
python -m scripts.spectral inspect FILE
python -m scripts.spectral compare A B [--fluxes --r-gas 287.05 --gas co2=6.07e-4 --overlap k_eqv_scl]
```

- `build` writes into `DIR`, by default `./spectral_build/<recipe file stem>/`.
  `--bands` builds only those bands, as a check (SOCRATES only; see
  `socrates/README.md`).
- `inspect` and `compare` treat a `.nc` file as a CORK table and anything
  else as a SOCRATES spectral file. `compare` needs two files of the same
  type. `--fluxes`, `--r-gas`, `--gas` and `--overlap` are for SOCRATES files.
  For CORK tables, `compare` prints the largest relative k difference per band.

Path prefixes in recipes need an environment variable, and there is no
default:

| prefix | resolves against |
|---|---|
| `socrates:<rel>` | `$SOCRATES_DATA`, else `$SOCRATES_SRC/data` (the SOCRATES source tree) |
| `ref:<rel>` | `$SPECTRAL_REF_DIR` (the reference spectral files, e.g. the THAI files extracted by `socrates/tools/extract_reference.sh`) |
| anything else, relative | the recipe's directory |

## Recipe format

Units are in the key names: cm⁻¹, Pa, K, kg m⁻² (line paths), kg² m⁻⁵
(continuum paths). Any key not listed is an error that names the key and its
section. A table that belongs to the other format is an error too, such as
`[socrates]` in a `format = "cork"` recipe.

```toml
format = "socrates"        # or "cork"
kind = "lw"                # or "sw"
name = "sp_lw_ga9"

[bands]                    # shared
[weighting]                # shared
[lines.H2O]                # shared: which lines, where
[lines.H2O.socrates]       # SOCRATES fit options for this gas
[continua.H2O-H2O]         # shared
[continua.H2O-H2O.socrates]
[rayleigh]                 # shared
[socrates]                 # SOCRATES only (or [cork] for CORK only)
```

### Top level

| key | meaning |
|---|---|
| `format` | `"socrates"` or `"cork"` (required) |
| `kind` | `"lw"` (thermal) or `"sw"` (solar) (required) |
| `name` | output file name (required) |
| `description`, `notes` | free text; `notes` (a list, or a single string) is copied into the build log |

### Shared sections

These mean the same in both formats.

| key | meaning |
|---|---|
| `[bands] edges_cm1` | `[[lo, hi], ...]` in cm⁻¹, or N + 1 contiguous edges `[e0, e1, ..., eN]` as CORK writes them |
| `[bands] from_reference` | take the band limits (and exclusions) from a SOCRATES spectral file instead |
| `[bands] exclude` | `{band = [excluded bands]}` (SOCRATES block 14). If given, it replaces every exclusion taken from `from_reference` |
| `[weighting] kind` | `"planck"` or `"stellar"`; default `"planck"` for lw, `"stellar"` for sw. `file` is the stellar spectrum (needed for `"stellar"`). `enhance` (default true) adds the flux outside the bands to the end bands |
| `[lines.<GAS>] source` | `"linepyline"` (HITRAN 2024 netCDF, isotopologue 1 only; the default) or a HITRAN `.par` path |
| `source_by_band` | `{band = source}`: lines for those bands from another source |
| `cutoff_cm1` | line cut-off (required) |
| `line_profile` | `"voigt"` (default) or `"co2_perrin_hartmann_1989"` (Voigt × χ) |
| `self_broadening_fractions` | gas fractions of the lookup table; absent means not self-broadened |
| `bands` | the bands where the gas's lines count (default: all) |
| `[continua.<G1>-<G2>] source` | `"mt_ckd_self"` (H2O-H2O) or `"hitran_cia"` (`file` = `.cia`) |
| `file`, `bands` | the `.cia` file; the bands where the continuum counts (default: all) |
| `[rayleigh] mode` | sw only: `"air"`, or `"per_gas"` with `gases` |

### `format = "socrates"`

`[lines.<GAS>.socrates]`, `[continua.<G1>-<G2>.socrates]` and `[socrates]`
hold the Ccorr_k options and the spectral-file layout. They are listed in
`socrates/README.md`.

### `format = "cork"`

The `[cork]` keys (`ngpt`, `dnu_cm1`, the VMR and (T, p) grids, the
composition, …) come with the CORK back end; until then a CORK recipe passes
the shared checks and then stops with `NotImplementedError`.
