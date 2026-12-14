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
  (`worktree-socrates-spectral`) is merged, including the all-isotopologue
  CO₂ refit, and (b) Phase 3's CORK table work is merged.
- **One environment.** linepyline is used only for data, so builds must not
  need a separate conda env. The `climt-dev` environment gets an option
  that installs linepyline too (Goal 8), and builds, tests and the harness
  all run there.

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
   - line lists: linepyline's netCDF or a HITRAN `.par` file, with
     `source_by_band`;
   - the line-by-line absorption engine (today's `lbl.py`);
   - MT_CKD 4.3, CIA and cross sections;
   - stellar spectra and Planck functions;
   - Rayleigh scattering.
4. **CORK off linepyline's kernels.** CORK computes κ with the shared
   engine. linepyline stays a data source only: line files, MT_CKD data,
   and `hapi` for isotopologue abundances.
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

8. **A dev-environment option for linepyline.**
   `scripts/bootstrap_dev_env.sh --with-linepyline` installs linepyline into
   `climt-dev`, recorded in `envs/` next to `climt-dev.in` and the lock
   file. The pin is the commit the current builds used, from
   `github.com/JoyMonteiro/linepyline`. Today that is the
   `fix-numba-race` worktree install, version 0.1.0. linepyline is not on
   PyPI, and PyPI refuses packages whose metadata points at a git URL, so
   this is not a pip extra of `climt`.
   - Python: linepyline needs ≥ 3.10, and `climt-dev` runs 3.11.
   - linepyline declares no dependencies, so the option must also add
     whatever its data and `hapi` imports need. Check for this by importing
     linepyline, `linepyline.hapi`, and the MT_CKD data loader in a fresh
     `climt-dev`.
   - The `linepyline` env is retired once every build and test passes in
     `climt-dev`.

## Non-goals

- Moving either builder into the `climt` package, or adding numba, xarray
  or linepyline to climt's dependencies.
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

- any SOCRATES spectral file changes;
- a CORK table changes without the change being explained and accepted;
- a user needs to read the source to build a file for a new atmosphere.

## Constraints

- **SOCRATES output must not change.** After the move, every SOCRATES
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
- **CORK tables will change**, because their κ now comes from `lbl.py` and
  not from linepyline's kernel. The tables affected are the shipped ones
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
- Builds, tests and harness checks all run in `climt-dev` with the
  linepyline option (Goal 8). Nothing may call linepyline's
  `heavy_lifting*` kernels: they have a data race.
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
