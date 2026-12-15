# One spectral builder for CORK tables and SOCRATES spectral files — design

Date: 2026-12-14. Status: draft for Joy's approval.
Related: `2026-12-13-socrates-spectral-builder-design.md` (the SOCRATES builder),
`2026-12-14-socrates-phase3-cork-band-edges-design.md` (Phase 3, other session),
`docs/radiative-transfer/table-generation.qmd` (CORK's user docs today).

## Intent

climt users should be able to build radiation input for their own
atmospheres: CORK k-tables and SOCRATES spectral files. Today the two
builders have different front ends and different absorption code. CORK
has two scripts, scenarios in a Python dict and settings as flags.
SOCRATES has one command and a TOML recipe. They also compute absorption
differently. CORK calls linepyline's `rtm.get_kappa_hitran`, which runs
linepyline's `heavy_lifting` kernel, and that kernel has a known data race.
SOCRATES uses its own line-by-line code (`lbl.py`), checked against
Ccorr_k. So one atmosphere described twice gives two different
absorption spectra. Phase 3 compares CORK with SOCRATES band by band,
and that comparison is only clean if both start from the same absorption.

The aim is one documented interface, the way CORK is public today
(scripts plus a user docs page, not part of the `climt` package), and one
shared data layer underneath.

## Decisions (Joy, 14 Dec 2026)

- Both builders stay script packages under `scripts/`, not modules in the
  `climt` package (option 1 of the location question).
- Unify the front end **and** share the data layer (option 2). Joy accepts
  that this changes CORK's inputs, so the shipped CORK tables must be
  re-validated.
- Order: start only after (a) the SOCRATES builder branch
  (`worktree-socrates-spectral`) is merged and (b) Phase 3's CORK table
  work is merged. The CO₂-only all-isotopologue refit, ordered earlier on
  14 Dec, is **replaced** by the full refit in stage 3 below. It is not run
  on the SOCRATES branch.
- **No linepyline.** linepyline was only a data source, so the builders
  stop depending on it. They fetch HITRAN and MT_CKD data themselves
  (Goal 8). `pip install climt[dev]` installs everything a build, the tests
  and the harness need. (Joy, 2026-12-15: the builder does not use linepyline, but the bootstrap installs it in the dev env from the pinned fork commit 03bca09, for band-by-band comparisons.)
- **All isotopologues for every gas.** Fetched HITRAN line lists keep every
  isotopologue, for every gas in every recipe. This extends the 14 Dec
  decision for CO₂ to all gases.

## Goals

1. **One command:** `python -m scripts.spectral build|inspect|compare`.
   `build RECIPE.toml` writes a CORK `.nc` table or a SOCRATES spectral
   file, with its `_k` file, depending on the recipe.
2. **One recipe format** (TOML), with `format = "cork"` or `"socrates"`:
   - Shared sections use the same names and units in both formats: bands,
     gases and line sources, continua and CIA, weighting (Planck or
     stellar), Rayleigh, output name, notes.
   - Each format adds one section for the settings only it has:
     - `[cork]`: g-points, the VMR grid, the runtime CO₂ axis, `dnu`, and
       whether background gases are premixed;
     - `[socrates]`: the p–T grid file, tolerance, maximum path, and the
       Ccorr_k options.
3. **One data layer**, `scripts/spectral/data/`, used by both back ends:
   - line lists: HITRAN fetched and cached (Goal 8), or a local `.par`
     file, with `source_by_band`;
   - the line-by-line absorption engine (today's `lbl.py`);
   - MT_CKD 4.3, CIA and cross sections;
   - stellar spectra and Planck functions;
   - Rayleigh scattering.
4. **CORK off linepyline.** CORK computes κ with the shared engine, not
   with linepyline's `rtm.get_kappa_hitran` and its racy `heavy_lifting`
   kernel.
5. **Recipes for every existing table and file.** CORK's `SCENARIOS`
   entries, including Phase 3's new ones, become TOML recipes. The seven
   SOCRATES recipes move to the new format.
6. **One user docs page.** `docs/radiative-transfer/table-generation.qmd`
   is rewritten to cover both formats, with copyable commands, and
   `docs/user-guide/socrates.qmd` links to it. A built file plugs in with
   `SocratesLongwave(spectral_file=path)` and `SocratesShortwave(…)`, or by
   CORK table name, unchanged.
7. **Settings, not hard-coded paths:**
   - `SOCRATES_SRC` locates SOCRATES's data;
   - the output directory is `--out`, defaulting to
     `./spectral_build/<recipe stem>/`;
   - nothing defaults into `/Users/...` or `debug_data/`.

8. **Fetched data in place of linepyline.** The builders use linepyline
   for three things, and each is replaced:
   - **HITRAN line lists.** Fetch them from HITRANonline with `hapi`
     (`hapi.fetch_by_ids`, all isotopologues of the molecule) over each
     recipe's band range, widened by the cut-off. Cache them under
     `~/.cache/climt/hitran/`, which `CLIMT_HITRAN_DIR` overrides.
     - The cache records each file's fetch date, HITRAN edition and sha256.
     - The build log (`.build.json`) carries all three, so a build can be
       traced to its data.
     - A recipe may pin a sha256. A pinned recipe refuses a cache file that
       does not match it, and never refetches silently.
     - Builds work offline once the cache is filled.
   - **Partition sums (TIPS) and molecular masses.** Use `hapi` from PyPI,
     package `hitran-api`.
   - **MT_CKD 4.3.** Download `absco-ref_wv-mt-ckd.nc` from AER's MT_CKD
     4.3 release on GitHub, check it against a sha256 pinned in the code,
     and cache it next to the HITRAN files. This follows the pattern of
     `climt/_components/socrates/_spectral_files.py`. The constants copied
     from `linepyline.phys` move into the data layer.

   **A `dev` extra in `pyproject.toml`.** `pip install climt[dev]` installs:
   - everything the builders, the tests and the harness need: numba,
     xarray, netCDF4, `hitran-api` and pytest;
   - whatever else `envs/climt-dev.in` lists that pip can install.

   `bootstrap_dev_env.sh` installs `.[dev]`, and the lock file is
   regenerated. The `linepyline` conda env is retired; linepyline itself is
   installed in `climt-dev` by the bootstrap from the pinned fork commit, for
   comparisons only (Joy, 2026-12-15).

   The harness still needs gfortran and a SOCRATES source tree. pip cannot
   provide those: the docs say so, and `build_harness.sh` stays the way to
   get them.

## Non-goals

- Moving either builder into the `climt` package, or adding to climt's core
  dependencies. numba, xarray and `hitran-api` go only in the `dev` extra.
- New physics, or new defaults for any shipped table beyond what the
  re-validation below forces.
- Folding Chaverot's converter (`generate_cork_tables.py`, which turns
  exo_k tables into CORK tables) into the builder. It is a format
  converter, not a builder. It stays separate, and the docs page mentions
  it.
- Sharing the k-fitting code. CORK's g-point quadrature and SOCRATES's
  Ccorr_k port answer different questions and stay separate back ends.

## Anti-goals

The work has failed, even if every test passes, if:

- any SOCRATES spectral file changes in stage 1 (the code move);
- a SOCRATES or CORK file changes in stages 2–3 without the change being
  measured against the reference files and reported;
- a CORK table changes without the change being explained and accepted;
- a user needs to read the source to build a file for a new atmosphere.

## Constraints

- **SOCRATES output must not change in stage 1.** After the move, every SOCRATES
  recipe must reproduce its spectral and `_k` files byte for byte. A full
  rebuild takes hours per file, so check with the per-(band, absorber) fit
  cache: the refactor keeps cache keys and `CACHE_VERSION`, so a rebuild
  must hit the cache everywhere and write identical files. Also rebuild
  one recipe from scratch with `--bands` on two bands, against files built
  on the same bands before the move.
  - The baselines are the files and caches already built in
    `debug_data/socrates_spectral/<recipe>/`, after the CO₂ refit. Copy
    them aside before starting.
  - Byte-identity is required on the same machine only. Across machines
    nothing is promised: numba's chunked sums may round differently.
- **CORK tables will change in stages 2 and 3**, because their κ now comes
  from `lbl.py` and fetched lines, not from linepyline. The tables affected are the shipped ones
  whose netCDF `source` attribute starts with `linepyline:`. Today these
  are:
  - `earth_low_res_lw`;
  - `titan_lw`, `titan_sw`;
  - `trappist1e_hab1_{lw,sw}`, `trappist1e_hab2_{lw,sw}`;
  - Phase 3's linepyline-built Mars tables, once merged.

  `MANIFEST.md`'s file list is out of date: it lists only Earth LW as
  linepyline-built. Fix it as part of this work.

  The Chaverot-derived tables (`source = chaverot_zenodo_16795590_rebinned`:
  Earth SW and Venus) and the synthetic fixtures do not change.

  For each affected table:
  - rebuild it;
  - compare its fluxes with the current table and with line-by-line;
  - report each change;
  - replace the shipped file and update its sha256 in `MANIFEST.md`.

  The comparison uses Phase 3's D7 checks (spec in the main checkout,
  `docs/superpowers/specs/2026-12-14-socrates-phase3-cork-band-edges-design.md`):
  - LW against line-by-line, on Phase 3's D4 test columns, for Hab1, Hab2
    and Mars;
  - SW against a 32-g-point table;
  - per band, TOA and surface ΔF, and heating ΔQ as both the maximum and
    the column mean.

  Earth LW and Titan use the same checks on the Earth MLS column and on
  CORK's Titan test column.

  Then rerun `scripts/experiments/socrates_phase3/compare_bands.py` on the
  rebuilt tables. It reads the SOCRATES-edged `_soc_g8` tables, so rebuild
  those with `scripts/experiments/socrates_phase3/build_tables.py` first.
  The checks above compare CORK with line-by-line from the same engine and
  line list, so they cannot show where both depart from SOCRATES;
  `compare_bands.py` can. It should answer these questions, left open by
  Phase 3:
  - Hab2 LW bands 12–13 send about 9.9 and 7.6 W/m² to the surface in
    SOCRATES's lines alone, and 0 in line-by-line at any cut-off.
    Minor-isotopologue CO₂ ν1 bands are suspected.
  - Mars LW band 7 (570–750 cm⁻¹): the cut-off plus all isotopologues
    remove only 53 % of the gap.
  - Mars top layer (~1 Pa): CORK g8 misses about +50 K/day in SW and
    −41 K/day in LW, at only about 0.02 W/m² of flux.
  - In SW, the SOCRATES absorber counterfactual is confounded with Rayleigh
    scattering (N₂/Ar Rayleigh is weighted by mass fraction).
- Builds, tests and harness checks all run in `climt-dev`, installed with
  `.[dev]`. Nothing in the builder imports linepyline; the bootstrap installs
  it in `climt-dev` from the pinned fork commit, for comparisons (Joy, 2026-12-15).
- Fetching from HITRANonline needs the network and HITRAN's citation
  (Gordon et al. 2022, plus the 2024 edition paper). The docs page and the
  build log give both.
- **Three stages, each checked on its own:**
  1. **Move the code**, with no change to data or physics. Every SOCRATES
     file is byte-identical (below), and every CORK table is unchanged
     because CORK still uses its old κ path. Stage 1 still needs the
     existing `linepyline` env for its byte-identity check. That env is
     retired once stage 2 lands.
  2. **Switch the data.** Fetched HITRAN and MT_CKD replace linepyline's,
     and CORK moves to `lbl.py`.
  3. **Refit and re-validate everything.** Every SOCRATES recipe and every
     linepyline-built CORK table is rebuilt from the new data.
     - SOCRATES files are re-run through the Task 9 comparisons
       (`scripts/experiments/socrates_spectral/`), and the REPORT is
       updated.
     - CORK tables go through the checks below.
- Before stage 2, check the fetched data. For one band per recipe, compare
  the fetched main-isotopologue lines with linepyline's netCDF: line
  count, centres and intensities agree to the `.par` format's rounding.
  Then build once with iso 1 only, so the format change and the
  isotopologue change can be told apart in flux.
- While a long build runs, do not edit the modules it imports.
- Run serially on efficiency cores (`taskpolicy -c background`), with no
  parallel pytest.

## Approaches considered

1. **One front end over the two existing back ends.** One command and one
   recipe format, each builder keeping its own data and absorption code.
   Cheapest, and no CORK table changes, but the two absorption spectra
   still differ. Not chosen.
2. **Option 1 plus a shared data layer.** Chosen by Joy: one source of
   absorption for both formats, which makes CORK-vs-SOCRATES comparisons
   clean and takes CORK off linepyline's racy kernel, at the cost of
   re-validating the CORK tables.
3. **Matching conventions only.** Two commands that look alike. Cheap, but
   not unified. Rejected.

## Layout (my call, adjustable by the builder)

```
scripts/spectral/
  __main__.py        build | inspect | compare
  recipe.py          shared schema + [cork] / [socrates] sections
  data/              lines, lbl, continua (MT_CKD, CIA, xsc), sources (Planck, stellar), rayleigh
  cork/              k-distribution, Planck fractions, solar source, netCDF writer
  socrates/          ckd (Ccorr_k port), specfile, bands, build
  recipes/           cork/*.toml, socrates/*.toml
  harness/, tools/   SOCRATES checking tools, unchanged
```

`scripts/cork_table_builder/`, `scripts/generate_cork_tables_linepyline.py`
and `scripts/socrates_spectral/` are replaced. Old commands print the new
one and exit. Tests move to `tests/spectral/`.

## My calls (proposals for Joy to correct)

- The CORK back end switches to the shared `lbl.py` engine, not only the
  shared loaders. Reason: sharing loaders while keeping two absorption
  engines would leave CORK and SOCRATES computing different κ from
  identical line lists, and keep CORK on the racy kernel.
- **CORK adopts `lbl.py`'s physics; `lbl.py` does not grow CORK's
  options.** CORK today asks linepyline for a Lorentz profile with binning;
  `lbl.py` has a Voigt profile (Humlicek W4), an optional cut-off
  subtraction and the PH1989 χ factor for CO₂. CORK recipes therefore move
  to Voigt with a stated cut-off. Foreign broadening uses the HITRAN air
  widths for any background (air, N₂, CO₂), as SOCRATES does. Self
  broadening follows each absorber's mixing ratio, so for H₂O it is set at
  each node of the VMR grid.

  **The CO₂ line cut-off in CORK recipes is 100 cm⁻¹; H₂O stays at
  25 cm⁻¹** (Joy, after Phase 3 Task 9). linepyline cut CO₂ lines at
  25 cm⁻¹. On Phase 3's Hab2 column (pure 1-bar CO₂), a 100 cm⁻¹ cut-off
  lowers line-by-line OLR from 266 to 258 W/m², and SOCRATES with its
  continuum removed gives 239 W/m². 100 cm⁻¹ matches SOCRATES at TOA in
  bands 5–8 (within about 1 W/m²; at the surface band 5 is still −2.6 and
  band 8 −1.1 W/m²). Where the rest of the gap comes from is a stage-3
  question (the `compare_bands.py` check under Constraints).

  Line-by-line minus SOCRATES, Hab2 LW, W/m² (TOA / surface):

  | band | cut-off 25 cm⁻¹ | cut-off 100 cm⁻¹ |
  |------|-----------------|------------------|
  | 5    | +1.50 / −4.56   | +0.94 / −2.58    |
  | 6    | +2.09 / −0.17   | −0.30 / +0.03    |
  | 7    | +1.04 / +0.34   | −0.28 / +0.34    |
  | 8    | +3.12 / −1.82   | +0.41 / −1.09    |

  Provenance: `lbl_trappist1e_hab2_cut25.npz` / `_cut100.npz` binned with
  `accuracy.lbl_binned` on the SOCRATES LW band edges, minus `toa_up_soc` /
  `sfc_dn_soc` from Phase 3's `bands_trappist1e_hab2.csv`. In bands 5–8 the
  continuum-off difference equals the baseline one. The band 12 and 13
  numbers in Phase 3 (9.9 and 7.6 W/m²) are CORK minus SOCRATES with its
  continuum removed; CORK is close to line-by-line there.

  CORK's decoupled continuum (lines and MT_CKD computed separately) is
  assembled in the CORK back end from the shared loaders. Any feature added
  to `lbl.py` must leave SOCRATES byte-identical.
- **When a CORK change needs Joy.** A rebuilt table's change against the
  current table counts as large if, on any test column:
  - broadband TOA or surface flux moves by more than 1 W m⁻², or by more
    than the table's own 2-vs-8 g-point error from D7, whichever is
    larger; or
  - heating moves by more than 0.1 K/day below 0.1 p_s.

  A large change is reported to Joy with its cause before the file is
  replaced. Smaller changes are reported in the summary only.
- **Runtime.** A CORK table rebuild should finish overnight, run serially
  on efficiency cores (≤ 12 h). Measure the first table (Earth LW) before
  the rest. If it is over budget, coarsen `dnu`, a recipe setting.
- **Old entry points** (`python -m scripts.socrates_spectral`,
  `generate_cork_tables_linepyline.py`) become stubs that print the new
  command. They are removed one release later. Grep the repo, the
  docs and open branches for imports of the old module paths, and update
  them.
- Package name `scripts.spectral`; output default `./spectral_build/`.

## Left to the builder

- Exact TOML key names inside `[cork]`, as long as the shared sections
  match.
- How `inspect` and `compare` handle CORK `.nc` files (a CORK
  `compare` that diffs k and fluxes is enough).
- Test organisation, and what each moved test needs to change.
