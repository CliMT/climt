# Spectral builder: CORK k-tables and SOCRATES spectral files

One command and one TOML recipe format build either a CORK k-table or a
SOCRATES spectral file. The recipe's `format` picks the back end:

- `climt.lbl` (in the climt package, `pip install climt[lbl]`): line lists, the
  line-by-line kernel, MT_CKD and CIA;
- `data/`: κ grids for CORK, cross-sections, Planck and stellar sources;
- `socrates/`: the Ccorr_k port and the spectral-file writer (`socrates/README.md`);
- `cork/`: CORK's k-distribution and netCDF writer;
- `recipes/socrates/`, `recipes/cork/`: the recipes for the shipped files.

Design: `docs/superpowers/specs/2026-12-14-unified-spectral-builder-design.md`.

User guide (install, HITRAN and MT_CKD cache, offline mode, citations, using a
built file in climt): https://climt.github.io/climt/radiative-transfer/table-generation.html.

Install with `pip install -e '.[dev]'` (includes `hitran-api==1.3.0.0`), or
`scripts/bootstrap_dev_env.sh` then `python scripts/verify_dev_env.py --strict`.
HITRAN lines and the MT_CKD 4.3 file are cached in `~/.cache/climt/hitran/`
(override: `CLIMT_HITRAN_DIR`); `CLIMT_HITRAN_OFFLINE=1` makes a missing cache
entry an error instead of a fetch.

## Commands

Run from the repository root, with it on `PYTHONPATH`:

```bash
python -m scripts.spectral build RECIPE.toml [--out DIR] [--bands 1,2]
python -m scripts.spectral optimize RECIPE.toml [--out DIR] [--jobs 4]
python -m scripts.spectral inspect FILE
python -m scripts.spectral compare A B [--fluxes --r-gas 287.05 --gas co2=6.07e-4 --overlap k_eqv_scl]
```

- `build` writes into `DIR`, by default `./spectral_build/<recipe file stem>/`.
  `--bands` builds only those bands, as a check (SOCRATES only; see
  `socrates/README.md`).
- `optimize` chooses the bands and g-points of a longwave CORK table (see
  "Choosing bands and g-points" below).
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
| `[lines.<GAS>] source` | `"hitran"` (the default: fetched from HITRANonline and cached, all isotopologues unless `isotopologues` says otherwise, optional pinned `sha256`) or a HITRAN `.par` path. `"linepyline"` was removed and is an error |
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

One recipe builds one table, `<out>/<name>.nc`. `recipes/cork/` has one
recipe per shipped table built by line-by-line sampling, including each `_g2`/`_g8`
variant and the default file that copies `_g8`; each value's comment names
the old `generate_cork_tables_linepyline.py` flag or `SCENARIOS` key (or the
Phase 3 `build_tables.py` constant) it came from.

```bash
python -m scripts.spectral build scripts/spectral/recipes/cork/mars_lw_g8.toml
```

κ comes from the shared line-by-line engine (`data/kappa.py`
`kappa_grid`: `climt.lbl`'s `lines` and `kernel`, the code SOCRATES's
build uses, plus MT_CKD 4.3): HITRAN lines fetched from HITRANonline and
cached (all isotopologues unless the recipe says otherwise), a Voigt profile,
each absorber self-broadened by its own VMR (at each node of the H2O and CO2
axes) and foreign-broadened with the HITRAN air widths, and weighted by its
mass fraction. The kernels are race-free, so a build runs on numba's default
thread count. Each table records its line files and the MT_CKD file with
their sha256, and the citations. A CORK recipe reads these sections:

| key | meaning |
|---|---|
| `[bands] edges_cm1` | N + 1 contiguous edges (or contiguous `[lo, hi]` pairs) |
| `[weighting]` | sw: `kind = "stellar"` and `file` (a `.npz` stellar spectrum) |
| `[lines.<GAS>]` | one per absorber (each `composition` gas, H2O with `h2o_vmr_grid`, CO2 with `co2_vmr_grid`): `cutoff_cm1` (required; the shipped recipes use 25 for H2O, 100 for every other gas), `line_profile` (`"voigt"`, or `"co2_perrin_hartmann_1989"` for CO2), `source = "hitran"` (the only source), `isotopologues` (`"all"` or a list), `sha256` (pins the fetched file) |
| `[continua.<G1>-<G2>]` | CIA only: `source = "hitran_cia"`, `file`, and `[continua.<G1>-<G2>.cork] vmr = [vmr_a, vmr_b]` |
| `[cork] ngpt`, `dnu_cm1` | g-points per band; line-by-line resolution |
| `background_gas`, `composition` | `"air"`, `"N2"` or `"none"`; `{GAS = vmr}` at fixed VMR |
| `T_grid_K`, `p_grid_Pa`, `h2o_vmr_grid`, `co2_vmr_grid` | grids: a list, or `{linspace = [a, b, n]}`, `{logspace = [a, b, n]}`, `{log10 = [x, ...]}`; the H2O and CO2 axes are optional runtime axes |
| `include_mtckd_continuum`, `decouple_continuum` | H2O MT_CKD in κ (default true; each H2O line then loses its value at the cut-off, which MT_CKD counts); stored band-grey apart from the lines (default false) |
| `minor_gases` | lw only: `{GAS = [[lo, hi], ...]}`, gases (O3, CH4, N2O) stored apart in those bands, at runtime amounts. No other axis is needed: with `composition = {}` and no VMR grid the main κ is that of the background gas, its CIA or zero |
| `toa_irradiance_W_m2`, `mean_molar_mass_g`, `rayleigh_refractivity` | sw only: solar source and Rayleigh |
| `source_attr` | the table's netCDF `source` (default `spectral:<recipe stem>`) |
| `kappa_range_cm1`, `kappa_dtype`, `kappa_split_cm1` | sample κ over a wider range, hold it as float32, sample it in two pieces (how Phase 3 built its tables) |

A CORK recipe may also have an `[optimize]` section, for `optimize` (below).
`build` ignores it. With it, the recipe may have `[lines.<GAS>]` tables for
gases that are not absorbers of the table yet; `build` refuses such a recipe.

`[rayleigh]`, and the SOCRATES-only line keys (`source_by_band`,
`self_broadening_fractions`, `bands`), are refused. The full list, with its
checks, is in `cork/recipe.py`.

## Choosing bands and g-points

`optimize` looks for the layouts (band edges and g-points) that give the least
error against line-by-line at each run time. Bands exchange no radiation, so a
layout's flux error is the sum of its bands' errors. The command computes the
error of every band that a set of candidate edges allows, once, and then
searches the sums.

```toml
[optimize]
profiles_search = ["warm.npz", "cold.npz"]   # columns the search sees
profiles_held_out = ["moist.npz"]            # columns it is only judged on
reference_scheme = "other.npz"               # optional: another scheme, for comparison

[[optimize.clouds]]                          # optional: one table per overcast cloud
name = "low"
layers = [{spectrum = "drops.npz", p_top_Pa = 8e4, p_bottom_Pa = 9e4, water_path_kg_m2 = 0.02}]
```

All keys and their defaults are in `optimize/settings.py`. The gases to
optimize for are those with a `[lines.<GAS>]` table that are not in
`cork.composition`. Each set of amount axes the table format has (none, H2O,
H2O and CO2) gets its own front; the other gases are then stored apart
(`cork.minor_gases`) and mixed in as CORK does at runtime, by random overlap, in
the order of their `[lines.<GAS>]` tables. A set needs the recipe's grid for
each of its axes. H2O needs an axis when the recipe includes its MT_CKD
continuum.

- A **profile** is one column of a climt state, written by
  `optimize.profiles.save_profile`.
- A **reference scheme** is an `.npz` with `net_flux` (column, state,
  interface), up minus down in W m⁻², top of the atmosphere first and NaN after
  the surface of a column shorter than the longest; `profile`, the profile file
  names without `.npz`; `state`, the states as the command prints them; and
  `label`. Columns and states are matched by name. It is scored like a layout
  and has no part in the search. It may leave out all the clouds: it is then
  compared with the layouts over the other groups, and if the recipe has clouds
  it gets no line in `front.png`, whose curves are means over all groups.
- A **cloud** covers the whole sky, over the column's own gas amounts, in one or
  more layers. The water path is spread by mass over the model layers between the
  two pressures; a cloud that covers none is an error. `spectrum` is an `.npz`
  with `wavenumber_cm1`, ascending, and `mass_absorption_coefficient_m2_kg1`.
  The error of the net flux under the clouds at the top and the surface is a
  group of its own in the score, with the tolerance
  `optimize.tolerances.cloudy_flux_W_m2` (default 1). As at runtime, a band has
  one cloud optical depth, from the band average of the cloud optics tables
  (`scripts/cork_cloud_optics/build_table.py`: Planck weight at 250 K).

`DIR` (default `./spectral_build/<recipe file stem>_front/`) then holds:

| file | content |
|---|---|
| `front.md` | what the error means, the fronts, convergence, warnings |
| `front.csv` | every layout: cost, size, errors, edges, g per band, separate gases |
| `front.png` | error against cost |
| `recipes/*.toml` | up to 12 layouts per axis set, ready for `build` |
| `interval_table_<axes>.npz` | the flux error of every candidate band |

Recipes are written for layouts with one g for all bands. CORK takes only O3,
CH4 and N2O apart from the axes. A layout that stores another gas apart is
scored, but gets no recipe, and `front.md` says why.
The line-by-line absorption of each column is cached in
`spectral_build/optimize_cache/`, so only the first run takes long: about 7 s
per gas and column of 30 layers, at 0.1 cm⁻¹ over 10–3250 cm⁻¹. The search with
g per band needs about 5 GB at the default beam width.
