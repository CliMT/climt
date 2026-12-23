# Unified spectral builder (CORK + SOCRATES) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One command and one TOML recipe format, `python -m scripts.spectral build recipe.toml`, that build CORK k-tables and SOCRATES spectral files from one shared data layer. The data come from fetched HITRAN (all isotopologues) and MT_CKD, with no linepyline, installed by `pip install climt[dev]`.

**Architecture:** There are three stages, each checked on its own.
1. Stage 1 moves `scripts/socrates_spectral/` and `scripts/cork_table_builder/` into `scripts/spectral/{data,socrates,cork}/`, behind a unified recipe and command. Data and physics do not change, so every SOCRATES file stays byte-identical and CORK's κ calls stay the same.
2. Stage 2 replaces linepyline with fetched HITRAN (via `hapi`, PyPI `hitran-api`) and MT_CKD. It also moves CORK's κ onto the shared `lbl.py` engine.
3. Stage 3 refits everything and re-validates it against the reference files.

**Tech Stack:** Python ≥ 3.11 (`tomllib`), numpy, numba, xarray, netCDF4, `hitran-api` 1.3.0.0, pytest; gfortran + SOCRATES source tree for the validation harness only.

**Spec:** `docs/superpowers/specs/2026-12-14-unified-spectral-builder-design.md`.

**Do not start** until both of these are merged into develop: branch `worktree-socrates-spectral`, and Phase 3's CORK table work (`docs/superpowers/plans/2026-12-14-socrates-phase3-cork-band-edges.md`). Work in a fresh worktree from develop. Where this plan says "every CORK scenario", it means every entry of `SCENARIOS` in `scripts/generate_cork_tables_linepyline.py` at that time, including Phase 3's.

## Global Constraints

- Both builders stay under `scripts/`. Nothing moves into the `climt` package, and climt's core `dependencies` do not change.
- Run serially on efficiency cores. Builds use `NUMBA_NUM_THREADS=6 OMP_NUM_THREADS=6 taskpolicy -c background`. Runs alongside a build use `NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background`. No `pytest -n`, no multiprocessing.
- Never call linepyline's `heavy_lifting*` kernels (`rtm.get_kappa_hitran` runs them), including in tests. They have a data race.
- Never run `tests/test_hd209458b_reproduction.py`.
- While a long build runs, do not edit any module it imports.
- **Stage 1:** every SOCRATES spectral file and `_k` file is byte-identical to its baseline, on the same machine. Across machines nothing is promised.
- **Stages 2–3:** every changed file is measured against its reference and reported. A CORK change is **large** if, on any test column:
  - broadband TOA or surface flux moves by more than max(1 W m⁻², the table's 2-vs-8 g-point error from Phase 3's D7); or
  - heating moves by more than 0.1 K/day below 0.1 p_s.

  A large change goes to Joy, with its cause, before the shipped file is replaced.
- HITRAN cache: `~/.cache/climt/hitran/`, overridden by `CLIMT_HITRAN_DIR`.
- MT_CKD 4.3 file `absco-ref_wv-mt-ckd.nc`, sha256 `69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3`. That is the checksum of linepyline's copy, the file every current build used.
- Default output directory: `./spectral_build/<recipe stem>/`. No default path may point into `/Users/...` or `debug_data/`.
- Citation: HITRAN (Gordon et al. 2022, plus the 2024 edition paper) goes in the docs page and in every build log.
- Two env names: **`climt-dev`** is the target env; **`linepyline`** is used only for stage-1 baselines and the stage-2 line check (Task 6). Since Task 7, linepyline is also installed in `climt-dev` by the bootstrap (pinned fork commit 03bca09), for band-by-band comparisons; the builder never uses it (Joy, 2026-12-15).
- Commits end with the session's attribution lines.

## Review Focus

1. **The HITRAN cache covers less than a request asks for.** For example, a recipe's band range grows after the first fetch. Expected: refetch the full range when online. When offline, fail with the missing range and the cache path, never build silently from partial lines. → Task 4, `test_cache_narrower_than_request_refetches` and `test_offline_narrower_cache_errors`.
2. **A fetch fails midway** (network drop, HITRANonline error page). Expected: nothing is written to the cache. Write atomically and validate the `.par` record width before renaming. → Task 4, `test_failed_fetch_leaves_no_cache_file`.
3. **A recipe uses a key from the other format,** such as `[socrates]` keys in a `format = "cork"` recipe, or a misspelt key. Expected: an error that names the key and the section. → Task 2, `test_wrong_format_section_rejected`.
4. **A pinned sha256 does not match the cached file.** Expected: refuse, and print both sums and the path. Never refetch over a pinned file. → Task 4, `test_pinned_sha_mismatch_refuses`.
5. **A gas has no HITRAN lines in the band range** (for example O₂ in a far-IR band), or a molecule name is unknown. Expected: an empty line list is fine, as today. An unknown name is an error that lists the known names. → Task 4, `test_empty_range_ok_unknown_gas_errors`.

---

## Stage 1 — move the code; outputs unchanged

### Task 1: Baselines, then the package move

**Files:**
- Move (git mv): `scripts/socrates_spectral/{lines,lbl,continua,sources}.py` → `scripts/spectral/data/`; `scripts/socrates_spectral/{bands,build,ckd,specfile,recipe}.py` → `scripts/spectral/socrates/`; `scripts/socrates_spectral/{harness,tools,recipes}` → `scripts/spectral/socrates/`; `scripts/cork_table_builder/*.py` → `scripts/spectral/cork/`.
- Create: `scripts/spectral/__init__.py`, `scripts/spectral/data/__init__.py`, `scripts/spectral/socrates/__init__.py`, `scripts/spectral/cork/__init__.py`.
- Modify: every importer found by `git grep -lE "scripts\.socrates_spectral|cork_table_builder|socrates_spectral\." -- '*.py' '*.sh'`. That includes `scripts/experiments/socrates_spectral/*.py`, `scripts/generate_cork_tables_linepyline.py`, `scripts/experiments/{cork_h2o_axis_fidelity,dryrun_earth_hifi_shapes,ngpt_convergence}.py`, and `tests/test_cork_*.py`.
- Move tests: `tests/socrates_spectral/` → `tests/spectral/socrates/` (`test_lines/lbl/continua/sources` → `tests/spectral/data/`); `tests/cork_table_builder/` → `tests/spectral/cork/`.
- Leave `scripts/socrates_spectral/__main__.py` as a stub that prints `use: python -m scripts.spectral build <recipe.toml>` and exits 2. Leave `scripts/cork_table_builder/__init__.py` as a stub that raises `ImportError("moved to scripts.spectral.cork")`.

**Interfaces:**
- Produces: `scripts.spectral.data.{lines,lbl,continua,sources}` and `scripts.spectral.socrates.{bands,build,ckd,specfile,recipe}`, each with the same public names as before the move. Also `scripts.spectral.cork.{cia,k_distribution,kappa_sampling,netcdf_writer,planck_fraction,solar_source}`.

- [ ] **Step 1: Record baselines before touching code.** Copy every `debug_data/socrates_spectral/<recipe>/` (spectral file, `_k`, `.build.json`, `cache/`) to `debug_data/spectral_baseline/<recipe>/`. Then, in the `linepyline` env, build `earth_ga9_lw` and `trappist1e_sw42` with `--bands 4,5` and `--bands 20,21`, using a fresh `--out debug_data/spectral_baseline/fresh_<recipe>`. These fresh baselines take minutes each.
- [ ] **Step 2: Do the moves and fix imports.** The modules keep relative imports inside their own subpackage. Cross-package imports become `from ..data import lines` and so on.
- [ ] **Step 3: Run the tests.** Run `env PYTHONPATH=$PWD conda run -n linepyline python -m pytest tests/spectral -q -p no:cacheprovider`, then `env PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/spectral/socrates/test_harness.py tests/test_cork_lw.py -q`. Expected: the same pass count as before the move, with no import errors.
- [ ] **Step 4: Check the old paths are gone.** Run `git grep -nE "scripts\.socrates_spectral|cork_table_builder" -- '*.py' '*.sh'`. Expected: only the two stubs.
- [ ] **Step 5: Commit.** Message: `refactor(spectral): move SOCRATES and CORK builders under scripts/spectral`.

(Byte-identity is checked in Task 2, which changes the entry point the builds run through.)

### Task 2: Unified recipe schema and command

**Files:**
- Create: `scripts/spectral/recipe.py` (format dispatch and the shared sections), `scripts/spectral/__main__.py`.
- Modify: `scripts/spectral/socrates/recipe.py`, so it parses a unified recipe into today's `Recipe` dataclass unchanged; migrate the 7 files in `scripts/spectral/socrates/recipes/` → `scripts/spectral/recipes/socrates/`.
- Delete: `scripts/spectral/socrates/__main__.py`, once its commands move.
- Test: `tests/spectral/test_recipe_unified.py`.

**Interfaces:**
- Produces:
  - `scripts.spectral.recipe.load(path: str) -> socrates.recipe.Recipe | cork.recipe.CorkRecipe`, dispatching on `format`.
  - `scripts.spectral.recipe.SHARED_SECTIONS = ("bands", "weighting", "lines", "continua", "rayleigh")`.
  - CLI: `python -m scripts.spectral build RECIPE [--out DIR] [--bands LIST]`, plus `inspect FILE` and `compare A B [...]`. These are the old SOCRATES commands; `inspect` and `compare` dispatch on file type, and `.nc` means CORK.

**The schema.** The exact keys are this task's call, within these rules.

| key | where | rule |
|---|---|---|
| `format` | top | `"cork"` or `"socrates"`, required |
| `kind` | top | `"lw"` or `"sw"`; replaces SOCRATES's `source = "thermal" \| "solar"` |
| `name`, `description`, `notes` | top | as today |
| `[bands]`, `[weighting]`, `[rayleigh]` | shared | SOCRATES's current keys and units, also used by CORK. CORK band edges are written `edges_cm1 = [...]`, which SOCRATES also accepts as an alternative to `from_reference`. |
| `[lines.GAS]` | shared | `source`, `source_by_band`, `cutoff_cm1`, `line_profile`, `self_broadening_fractions` |
| `[lines.GAS.socrates]`, `[continua.X-Y.socrates]` | per gas | `max_path_kg_m2`, `tolerance`, `resolution_cm1`, `subtract_cutoff_value`, `foreign_continuum`, `continuum_bands`, `use_line_weights_of`, `overlap`, … (today's per-gas SOCRATES keys) |
| `[socrates]` | format | `grid.pt_file`, `grid.continuum_pt_file`, `gas_order`, and anything else that is SOCRATES-only at the top level today |
| `[cork]` | format | `ngpt`, `dnu_cm1`, `h2o_vmr_grid`, `co2_vmr_grid`, `T_grid_K`, `p_grid_Pa`, `composition = {GAS = vmr}`, `background_gas`, `mean_molar_mass_g`, `rayleigh_refractivity`, `toa_irradiance_W_m2`, `decouple_continuum`, `include_mtckd_continuum` |

- [ ] **Step 1: Freeze the old parse, then write the failing tests.**
  - Before changing any parser, pickle `Recipe.load(old_path)` for each of the 7 recipes to `tests/spectral/fixtures/recipes_pre_migration/<stem>.pkl`, using the stage-1 code, and commit the pickles.
  - `test_socrates_recipes_parse_identically`: for each of the 7 migrated recipes, `load(new_path)` gives a `Recipe` equal, field by field, to its pickle. Compare arrays with `np.array_equal` and the rest with `==`; ignore `path` and `raw`.
  - `test_wrong_format_section_rejected`: a `format = "cork"` recipe with a `[socrates]` table raises `ValueError` whose message contains `"[socrates]"` and `"format = \"cork\""`. A misspelt key in `[lines.H2O]` raises `ValueError` naming the key.
  - `test_kind_maps_to_source`: `kind = "sw"` gives `Recipe.source == "solar"`.
- [ ] **Step 2: Run the tests.** Run `env PYTHONPATH=$PWD conda run -n linepyline python -m pytest tests/spectral/test_recipe_unified.py -q`. Expected: FAIL, because `scripts.spectral.recipe` has no `load` yet.
- [ ] **Step 3: Implement `load` and the per-format parsers, migrate the 7 recipes, and write `__main__.py`.** The default `--out` is `./spectral_build/<stem>/`. `REPO`-relative defaults stay only for the `ref:` prefix, which now resolves against `SPECTRAL_REF_DIR`; it is an error if `SPECTRAL_REF_DIR` is unset when a recipe uses `ref:`. `socrates:` keeps `SOCRATES_SRC`, with no home-directory default: it is an error when unset.
- [ ] **Step 4: Run the tests.** Same command as Step 2. Expected: PASS.
- [ ] **Step 5: Check byte-identity.**
  - For each of the 7 recipes, run `env PYTHONPATH=$PWD SOCRATES_SRC=… SPECTRAL_REF_DIR=… conda run -n linepyline python -m scripts.spectral build scripts/spectral/recipes/socrates/<r>.toml --out debug_data/spectral_baseline/<r>`, which reuses the baseline cache.
    - Expected: the log shows every (band, absorber) as a cache hit.
    - Then `cmp` the spectral and `_k` files against the copies made in Task 1, Step 1. Expected: no output.
  - Repeat with `--bands` into fresh directories for the two Task 1 fresh baselines. Expected: `cmp` is silent.
- [ ] **Step 6: Commit.** Message: `feat(spectral): unified recipe format and command; SOCRATES recipes migrated`.

### Task 3: CORK recipes and back end on the unified front end

**Files:**
- Create: `scripts/spectral/cork/recipe.py` (`CorkRecipe`), `scripts/spectral/cork/build.py`, and one `scripts/spectral/recipes/cork/<scenario>_<kind>.toml` per CORK scenario and kind that has a shipped table.
- Modify: `scripts/generate_cork_tables_linepyline.py` becomes a stub that prints the new command and exits 2.
- Test: `tests/spectral/cork/test_cork_front_end.py`.

**Interfaces:**
- Consumes: `scripts.spectral.recipe.load`, plus `sample_kappa_grid`, `kappa_to_k_coeffs`, `write_lw_table`, `write_sw_table`, `build_solar_source_per_gpoint`, `build_rayleigh_per_band`, `build_uniform_planck_fraction` and `cia_kappa_on_grid` from `scripts.spectral.cork.*`, with their current signatures.
- Produces:
  - `scripts.spectral.cork.build.build(recipe: CorkRecipe, out_dir: str) -> str`, the path of the `.nc` file.
  - `scripts.spectral.cork.build.kappa_call_args(recipe: CorkRecipe) -> list[dict]`: the keyword arguments of every `sample_kappa_grid` call the build would make, in order.

- [ ] **Step 1: Write the failing test.** `test_recipe_matches_old_scenario[<scenario>-<kind>]`, parametrised over every shipped linepyline-built table. It monkeypatches `sample_kappa_grid` in both the old driver's `build_table` and the new `build`; neither may run linepyline. It captures the arguments, and asserts that the old and new argument lists are equal (`np.array_equal` for arrays). It does the same for `write_lw_table` / `write_sw_table` arguments, with `sample_kappa_grid` returning a fixed random array of the right shape (seed 0). This is stage 1's CORK identity check: running the real kernel is forbidden.
- [ ] **Step 2: Run the test.** Run `env PYTHONPATH=$PWD conda run -n linepyline python -m pytest tests/spectral/cork/test_cork_front_end.py -q`. Expected: FAIL, because there is no `scripts.spectral.cork.build`.
- [ ] **Step 3: Implement.** Write `CorkRecipe` and `build`. Write the recipes from the scenario dicts, one value per key, with a comment for each giving the old flag or dict key. Then stub the old driver. Do this before the stub, because the test imports the old `build_table` from a copy saved under `tests/spectral/cork/_old_driver.py`.
- [ ] **Step 4: Run the test.** Expected: PASS for every parametrised case.
- [ ] **Step 5: Commit.** Message: `feat(spectral): CORK recipes and back end on the unified command`.

---

## Stage 2 — fetched data, no linepyline

### Task 4: HITRAN fetch and cache

**Files:**
- Create: `scripts/spectral/data/hitran.py`.
- Modify: `scripts/spectral/data/lines.py`, `scripts/spectral/socrates/recipe.py`, `scripts/spectral/socrates/build.py` (`_line_data_version`, the line notes).
- Test: `tests/spectral/data/test_hitran.py`.

**Interfaces:**
- Produces:
  - `hitran.cache_dir() -> Path`: `CLIMT_HITRAN_DIR`, else `~/.cache/climt/hitran`.
  - `hitran.fetch_lines(gas: str, nu_min: float, nu_max: float, *, isotopologues: str | list[int] = "all", sha256: str | None = None, offline: bool = False) -> Path`. It returns a cached `.par` file covering [nu_min, nu_max] and writes the sidecar `<file>.json` = `{gas, nu_min, nu_max, isotopologues, fetched_utc, hapi_version, sha256, source: "HITRANonline"}`.
  - `hitran.provenance(path: Path) -> dict`, the sidecar.
  - In recipes, `[lines.GAS].source` accepts `"hitran"` (the new default) and `.par` paths, plus an optional `isotopologues` (default `"all"`) and `sha256`.
  - `lines.load_lines(gas, nu_min, nu_max, source="hitran", *, isotopologues="all", sha256=None)`. The `"linepyline"` source stays until Task 6 has used it, and is removed in Task 7.

- [ ] **Step 1: Write the failing tests.** Each uses `tmp_path` as `CLIMT_HITRAN_DIR` and monkeypatches `hapi.fetch_by_ids` with a fake that writes a 3-line `.par` file in 160-character HITRAN records.
  - `test_fetch_writes_par_and_sidecar`: the sidecar has every key above, and `sha256` equals the file's sha256.
  - `test_cache_hit_no_network`: a second call with a sub-range makes no fetch call (the fake counts calls).
  - `test_cache_narrower_than_request_refetches`: a wider request fetches again and the new file covers it.
  - `test_offline_narrower_cache_errors`: with `offline=True` and a narrower cache, it raises `FileNotFoundError` naming the missing range and the cache dir.
  - `test_failed_fetch_leaves_no_cache_file`: when the fake raises midway, or writes 120-character records, the cache directory has no `.par` file afterwards.
  - `test_pinned_sha_mismatch_refuses`: a sha256 that doesn't match raises `ValueError` with both sums and the path, and makes no fetch call.
  - `test_empty_range_ok_unknown_gas_errors`: an empty fake result gives an empty `LineList`. `fetch_lines("XYZ", …)` raises `ValueError` listing the known names (`lines.HITRAN_MOLECULE_ID` keys).
  - `test_isotopologue_ids`: `isotopologues="all"` passes every global id of the molecule (from `hapi.ISO`) to `fetch_by_ids`, and `[1]` passes only isotopologue 1's.
- [ ] **Step 2: Run the tests.** Run `env PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/spectral/data/test_hitran.py -q`. Expected: FAIL (no module). First install `hitran-api==1.3.0.0` into `climt-dev`, temporarily, until Task 7 adds it to the extra.
- [ ] **Step 3: Implement.** Fetch into a temporary directory. Check that every record is 160 characters, then `os.replace` the file into the cache. A cache file is reusable when its sidecar range covers the request and its `isotopologues` field matches. The build log's line data entry becomes `hitran.provenance(...)`. Line notes say `"<gas>: HITRANonline lines (<isotopologues>), fetched <date>"`. The HITRAN citation goes into `.build.json` `"citations"`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** Message: `feat(spectral): fetch and cache HITRAN lines with provenance`.

### Task 5: MT_CKD download, hapi from PyPI, constants

**Files:**
- Create: `scripts/spectral/data/mtckd.py`.
- Modify: `scripts/spectral/data/continua.py` (`_mtckd_path`), `scripts/spectral/data/lines.py` (`from linepyline import hapi` → `import hapi`).
- Test: `tests/spectral/data/test_mtckd.py`, `tests/spectral/data/test_hapi_parity.py`.

**Interfaces:**
- Produces:
  - `mtckd.MTCKD_SHA256 = "69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3"`;
  - `mtckd.MTCKD_URL`, the AER MT_CKD_H2O 4.3 release URL of `absco-ref_wv-mt-ckd.nc`, which the implementer finds on github.com/AER-RC;
  - `mtckd.mtckd_path(offline: bool = False) -> Path`, which downloads into `hitran.cache_dir()/mtckd/` and verifies the checksum.

- [ ] **Step 1: Write the failing tests.**
  - `test_mtckd_bad_checksum_refuses`: a fake download with wrong bytes raises `ValueError` and leaves no file.
  - `test_mtckd_offline_missing_errors`: with `offline=True` and an empty cache, it raises `FileNotFoundError` naming the URL.
  - `test_partition_sums_match_linepyline`: the fixture `tests/spectral/data/tips_fixture.json` holds `partitionSum` and `molecularMass` values for every (molecule, isotopologue) pair in the 7 SOCRATES recipes, at T = 100, 200, 296 and 400 K, generated once from `linepyline.hapi`. PyPI `hapi` gives the same values to rel 1e-12. Both are HAPI 1.3.0.0.
- [ ] **Step 2: Run the tests.** Expected: FAIL.
- [ ] **Step 3: Implement, and generate the fixture.** Generate it in the `linepyline` env with a one-off script, `scripts/spectral/tools/make_tips_fixture.py`, and commit both.
- [ ] **Step 4: Check the real download.** Run `python -c "from scripts.spectral.data import mtckd; print(mtckd.mtckd_path())"` in `climt-dev`. Expected: a path, with the checksum verified. If AER's file doesn't match the pinned sum, stop: report both sums to Joy and do not change the pin.
- [ ] **Step 5: Run the tests.** Expected: PASS.
- [ ] **Step 6: Commit.** Message: `feat(spectral): MT_CKD 4.3 download with pinned checksum; hapi from PyPI`.

### Task 6: Fetched lines against linepyline's (the data check)

**Files:**
- Create: `scripts/experiments/spectral/check_fetched_lines.py`, with its output in `debug_data/spectral/check_fetched_lines.json`.

- [ ] **Step 1: Write the check.** For each SOCRATES recipe and each line gas, take one band (the band with the most lines of that gas). Load linepyline's netCDF lines with `source="linepyline"`, and the fetched lines with `isotopologues=[1]`. Report:
  - the line count of each;
  - the matched fraction, matching centres within 1e-6 cm⁻¹;
  - the maximum relative difference of S296, gamma_air, gamma_self, n_air and elower among matched lines;
  - the unmatched lines' summed intensity as a fraction of the band total.
- [ ] **Step 2: Run it** in the `linepyline` env, single thread. Expected:
  - a matched fraction ≥ 0.999;
  - parameter differences at the `.par` rounding: relative ≤ 1e-3 for S296, which `.par` writes as `%10.3E`;
  - unmatched intensity ≤ 1e-4.

  Anything worse is reported to Joy before Task 8.
- [ ] **Step 3: Commit** the script and the JSON. Message: `test(spectral): fetched HITRAN lines match linepyline's main isotopologue`.

### Task 7: `climt[dev]` extra; linepyline removed

**Files:**
- Modify:
  - `pyproject.toml`: add `[project.optional-dependencies] dev = [...]`, with every package in `envs/climt-dev.in` plus `hitran-api==1.3.0.0`;
  - `envs/climt-dev.in`: reduce it to a pointer to the extra, keeping the jax_metal warning;
  - `scripts/bootstrap_dev_env.sh`: install `-e "$CLIMT_DIR[dev]"`;
  - `envs/climt-dev.lock.txt`: regenerate with `--recreate --relock`;
  - `scripts/verify_dev_env.py`: add checks that `import hapi` works and `HAPI_VERSION == "1.3.0.0"`, that `mtckd.mtckd_path(offline=True)` resolves or names the URL, and that `linepyline` is **not** importable;
  - `scripts/spectral/data/lines.py`: remove the `"linepyline"` source, so recipes saying `source = "linepyline"` get an error that says to use `"hitran"`.
  - Every SOCRATES recipe: `source = "hitran"`. The earth_ga9_lw_iso `.par` entries become `source = "hitran"` too, since all isotopologues are now the default.
- Test: `tests/spectral/test_no_linepyline.py`.

- [ ] **Step 1: Write the failing test.** `test_no_linepyline_imported`: build `tests/spectral/socrates/test_build_small.py`'s smallest recipe with the HITRAN fetch faked, then assert `"linepyline" not in sys.modules`. Also run `git grep -n "linepyline" -- 'scripts/spectral/**/*.py'` and assert it finds only comments.
- [ ] **Step 2: Run the test.** Expected: FAIL.
- [ ] **Step 3: Implement.** Then recreate `climt-dev` with `scripts/bootstrap_dev_env.sh --recreate --relock`, and run `python scripts/verify_dev_env.py --strict`. Expected: exit 0.
- [ ] **Step 4: Run the test suite.** Run `env PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/spectral -q`. Expected: all pass, including `test_harness.py`.
- [ ] **Step 5: Commit.** Message: `build: climt[dev] extra installs the spectral builder's deps; drop linepyline`.

### Task 8: CORK κ from the shared engine

**Files:**
- Create: `scripts/spectral/data/kappa.py`.
- Modify: `scripts/spectral/cork/build.py`, so it calls `kappa.kappa_grid` and not `sample_kappa_grid`; delete `scripts/spectral/cork/kappa_sampling.py` and its test.
- Modify: the CORK recipes. Add `line_profile = "voigt"` and `cutoff_cm1` to each `[lines.GAS]`. The cut-off is 25 cm⁻¹ for H₂O and 100 cm⁻¹ elsewhere, matching the SOCRATES recipes for the same planets; each recipe comment says so. The evidence for CO₂ at 100 cm⁻¹ is in the spec ("My calls"): Hab2 line-by-line OLR 266 → 258 W/m², matching SOCRATES at TOA in bands 5–8.
- Test: `tests/spectral/data/test_kappa.py`.

**Interfaces:**
- Produces: `kappa.kappa_grid(*, composition: dict[str, float], background_gas: str | None, T_grid: np.ndarray, p_grid: np.ndarray, nu_grid: np.ndarray, lines: dict[str, LineSettings], h2o_vmr_grid: np.ndarray | None = None, co2_vmr_grid: np.ndarray | None = None, mtckd: bool = True, decouple_continuum: bool = False) -> np.ndarray`.
  - Its shape and units are those of today's `sample_kappa_grid`: (nT, nP[, nX][, nC], nNu), in m² per kg of the total gas, each absorber weighted by its mass fraction.
  - With `decouple_continuum`, it returns `(kappa_lines, kappa_continuum)`, as the current CORK driver expects.
  - `LineSettings` is a NamedTuple `(cutoff_cm1, chi_factor, subtract_cutoff, isotopologues, sha256)`.
  - Self-broadening fraction = the absorber's VMR, or the H₂O VMR at each X node.
  - It calls `lines.load_lines`, `lines.adjust_lines`, `lbl.absorption` and `continua.mtckd_*`, and never linepyline.

- [ ] **Step 1: Write the failing tests.**
  - `test_shape_contract`: shapes for no axis, an H₂O axis, and H₂O + CO₂ axes, on a 2T×2p×50ν grid.
  - `test_mass_fraction_weighting`: one absorber with VMR x in air gives κ = κ_pure_gas · (x·M_gas)/M_mix, to rel 1e-12.
  - `test_matches_brute_lbl`: on a 1 cm⁻¹ window with 5 fake lines, κ equals `lbl.absorption(..., brute=True)` scaled by mass fraction, to rel 1e-10.
  - `test_decoupled_sums`: `kappa_lines + kappa_continuum` equals the coupled result.
- [ ] **Step 2: Run the tests.** Expected: FAIL.
- [ ] **Step 3: Implement**, then switch `cork/build.py` over.
- [ ] **Step 4: Run the tests.** Expected: PASS, and `tests/spectral -q` all pass.
- [ ] **Step 5: Time one build.** Build Earth LW (`recipes/cork/earth_hifi_lw.toml`, or whichever recipe ships `earth_low_res_lw.nc`) with the build environment variables into `./spectral_build/`. Record the wall time in the ledger. If it is over 12 h, set a coarser `dnu_cm1` in that recipe, record why, and rebuild.
- [ ] **Step 6: Commit.** Message: `feat(spectral): CORK κ from the shared line-by-line engine`.

---

## Stage 3 — refit and re-validate

Tasks 9 and 10 are long runs: the controller starts them in the background, serially, and the task's deliverable is the report. Nothing else edits `scripts/spectral/` while they run.

### Task 9: SOCRATES refit with all isotopologues

**Files:**
- Modify: `scripts/experiments/socrates_spectral/REPORT.md` (new dated section; earlier sections kept), and the experiment scripts' default file paths, so they read `./spectral_build/`.

- [ ] **Step 1: Separate the format change from the isotopologues.** Rebuild `earth_ga9_lw` twice, with every gas at `isotopologues = [1]` and then at `"all"`. Run `compare_fluxes.py` on both. Report the surface and TOA flux and the HR changes against the stage-1 baseline for each, so the `.par` format change and the isotopologue change are told apart.
- [ ] **Step 2: Rebuild all 7 SOCRATES recipes** serially, in the chain order: TRAPPIST LW, Earth LW, Earth SW, Mars SW, TRAPPIST SW, Mars LW, earth_ga9_lw_iso. Use a status file like `run_task8_builds.sh`.
- [ ] **Step 3: Rerun the Task 9 comparisons.** These are the commands in REPORT.md's "Running the pending rows", over all recipes, plus `compare_kdist.py terms` and the RE runs. Write the new tables and one paragraph per recipe on what changed and why, labelled tested, supported or suspected.
- [ ] **Step 4: Commit.** Message: `docs(spectral): SOCRATES refit with all-isotopologue HITRAN lines`.

### Task 10: CORK re-validation and shipped tables

**Files:**
- Modify: `climt/_data/cork/correlated_k/*.nc`, for the tables whose `source` attribute starts with `linepyline:`; also `climt/_data/cork/correlated_k/MANIFEST.md`, both its file list (currently out of date) and its sha256 values.
- Create: `debug_data/spectral/cork_revalidation.md`.

- [ ] **Step 1: Rebuild** every linepyline-built CORK table into `./spectral_build/`, serially.
- [ ] **Step 2: Compare.**
  - Use Phase 3's D7 checks: LW against line-by-line on the D4 test columns for Hab1, Hab2 and Mars; SW against the 32-g-point table.
  - Earth LW and Titan use the Earth MLS column and CORK's Titan test column.
  - For each table, compare the new and old table with the line-by-line reference: per band and broadband TOA and surface ΔF, and ΔQ as both the maximum and the column mean.
  - Rerun `scripts/experiments/socrates_phase3/compare_bands.py` on the rebuilt tables (rebuild its `_soc_g8` tables with `build_tables.py` first), and answer the open questions the spec lists under Constraints.
- [ ] **Step 3: Classify** each table as large or small under the Global Constraints rule. For each large change, report it to Joy with its cause, and wait for a yes before replacing that file.
- [ ] **Step 4: Replace the accepted tables.** Set the netCDF `source` attribute to `spectral:<recipe stem>`. Update MANIFEST (rows and sha256), and run `env PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_cork_lw.py tests/test_cork_co2_interp.py tests/test_cork_ck_njit.py -q`. Tolerances that move need a stated reason in the test.
- [ ] **Step 5: Commit.** Message: `data(cork): tables rebuilt from the shared engine and fetched HITRAN`.

### Task 11: Docs page and README

**Files:**
- Modify: `docs/radiative-transfer/table-generation.qmd`, rewritten as "Building CORK tables and SOCRATES spectral files". Also modify `docs/user-guide/socrates.qmd`, adding a link and a `SocratesLongwave(spectral_file="./spectral_build/<stem>/<name>")` example.
- Create: `scripts/spectral/README.md`, from the old SOCRATES README, generalised.
- Delete: `scripts/socrates_spectral/` and `scripts/cork_table_builder/` stubs **only** in the release after this one. Add a line to the ledger saying so.

- [ ] **Step 1: Write the page.** It covers:
  - install with `pip install -e .[dev]`;
  - copying a recipe for each format, with the commands;
  - the HITRAN and MT_CKD cache and its environment variables;
  - working offline;
  - the citations;
  - using a built file in climt;
  - the harness's extra needs (gfortran, `SOCRATES_SRC`);
  - Chaverot's converter, which is kept separate.
- [ ] **Step 2: Render.** Run `quarto render docs/radiative-transfer/table-generation.qmd` locally. Never `quarto publish`. Expected: it renders with no errors, and every command on the page has been run once during this plan.
- [ ] **Step 3: Commit.** Message: `docs(spectral): one page for building CORK tables and SOCRATES spectral files`.
