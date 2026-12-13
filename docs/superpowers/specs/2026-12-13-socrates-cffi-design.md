# SOCRATES in climt-fortran — design

Date: 2026-12-13. Size: project. Branch: `feature/socrates-cffi` (worktree
`.worktrees/socrates`, from `develop` at 22be97ef).

## Intent and why

Giridharan Sankar (Giri) wrapped the Met Office SOCRATES radiation code for
climt as a student project (commits 1a26803f, f4675149, c7ab54d6, Jun–Jul
2026, on the local branch `pr-211-simcloud`). It works, but predates the
climt-fortran 2.0 conventions (`2026-11-19-cffi-fortran-design.md` and its
rulings, plus the OpenMP thread control merged in 22be97ef). This project
ports it to those conventions.

SOCRATES is needed for two things, both wanted:

1. **The paper's radiation ladder.** Grey, picket-fence, CORK, RRTMG and
   SOCRATES as the fifth rung. Earth with the standard GA spectral files.
2. **A reference for CORK on other planets.** SOCRATES runs on TRAPPIST-1e
   (the two THAI atmospheres, with the spectral files Giri built) and on
   sun-lit Mars (SOCRATES's own `mars_dsa` files), so CORK's tables for those
   planets can be checked against it: broadband, and band by band against CORK
   tables built on SOCRATES's band edges (decided by Joy).

## Goals

- climt-fortran gains a fourth module, `_socrates`, built and loaded exactly as
  `_rrtmg_lw`, `_rrtmg_sw` and `_emanuel_convection` are: a cffi API-mode
  module `_socrates_cffi` declared in `fortran/_cffi_build.py`, linked against a
  static `libsocrates.a` built in `fortran/_lib/`, wrapped by
  `fortran/climt_fortran/_socrates.py`, listed in `MODULES` in
  `climt_fortran/__init__.py` and in `climt/_core/fortran.py`. climt-fortran
  2.0.0 is unreleased, so this joins 2.0.0 with no interface-version bump.
- climt gains `SocratesLongwave` and `SocratesShortwave` (TendencyComponents in
  `climt/_components/socrates/`), loaded through
  `climt._core.fortran.load_extension`; without the compiled module they raise
  `FortranUnavailableError` like RRTMG.
- Physically right inputs. Giri's version has two unit errors that the port
  fixes: RUNES takes **mass** mixing ratios of each gas, but Giri passes mole
  fractions straight from the state (CO₂ is then too small by 44/29 ≈ 1.52);
  and it passes cloud water *paths* (kg m⁻²) where RUNES takes mass mixing
  ratios (kg kg⁻¹).
- Tests that would fail if the physics were wrong, not only sign checks: see
  Verification.

## Non-goals

- No SOCRATES spectral-file tools (`correlated_k`, `scatter`, `aux`), no HITRAN
  line lists, no netCDF. Spectral files are made offline; the port ships
  finished ones.
- No aerosols in the first version. climt has no aerosol fields, so the
  entry points take no aerosol arguments. Adding aerosols later means new
  arguments and an `INTERFACE_VERSION` bump (my call: no unused arguments
  frozen into 2.0.0).
- No change to the pure-Python / Pyodide story: SOCRATES is Fortran-only.
- No JAX or numba port of SOCRATES itself.
- Giri's band-flux text dump (his patch to `socrates_runes.F90`, controlled by
  `SOCRATES_BAND_FLUX_*` environment variables) is not ported. Band-resolved
  fluxes, if wanted, come back as outputs (see Outputs).

## Anti-goals (failure even if it runs)

- Editing SOCRATES's own source files. The vendored subset stays byte-identical
  to the 25.11 release, except the one file SOCRATES expects hosts to replace
  (`ereport_mod`, below).
- A SOCRATES error that kills the Python interpreter. SOCRATES's stock
  `Ereport` calls `STOP` on any fatal error (bad spectral file, missing gas
  data, …); under Python that ends the process with no traceback.
- A wheel or repository bloated by data nobody runs (Giri's commit added the
  50 MB tarball, the unpacked tree, `.o`/`.mod` files and HITRAN `.par` files:
  about 6.7 million lines).

## Constraints

- climt-fortran 2.0 conventions (from the cffi design and rulings R1–R39):
  every `bind(c)` argument by pointer; integers `int32_t`; float64 only, wrong
  dtype raises `TypeError` naming float64 (R1); any input memory layout
  accepted, read-only and strided inputs copied to contiguous temps (R14);
  outputs filled in place, via a temp and copy-back when not C-contiguous (R2);
  the call goes through a cached `numba.njit` kernel calling the Fortran entry
  point via `_numba_cffi.external_function`, with plain cffi only if it is fast
  enough (R13/R15/R18); first-compile notice on stderr (R21).
- Thread control like RRTMG: `socrates_set_num_threads(int32_t *n)`,
  `socrates_get_max_threads(int32_t *n)`; `climt_fortran` sets
  `OMP_STACKSIZE` already.
- Builds on macOS (Homebrew gcc) and Linux with the existing
  `_build_config.py` compilers and flags; no GNU-only tools (Giri's Makefile
  used `sed -i`, which fails on macOS).
- Licence: SOCRATES is BSD-3 (British Crown Copyright, Met Office). Its
  `COPYRIGHT.txt` goes in the vendored directory; the climt-fortran README's
  Licences section names it.

## Approaches considered

1. **The RRTMG pattern (chosen).** A small Fortran binder of our own with
   `bind(c)` entry points that take packed arrays and call RUNES once for all
   columns; cffi module; numba kernel wrapper; climt components on top.
   Fits every convention above and the argument-order tests we write for
   every binder.
2. **Mechanical port of Giri's interface.** Keep his `set_fields_lw/sw` with
   ~110 separate gas and aerosol pointers and value-passed `int`s, and his
   per-column loop over RUNES. Rejected: it breaks the by-pointer and
   per-argument-check conventions, makes the argument-order tests enormous,
   and the per-column loop throws away RUNES's own vectorisation over
   profiles.
3. **Bind RUNES directly.** Not possible: RUNES's arguments are mostly
   Fortran `optional`, which C cannot express.

Source of SOCRATES (decided by Joy): **commit the subset RUNES needs**, not
download at build time.

## Design

### Vendored source: `fortran/_lib/socrates/`

- `src/` holds the SOCRATES 25.11 files RUNES needs, in their upstream
  directory layout (`radiance_core/`, `interface_core/`, `modules_core/`),
  unmodified. A trace of `use`/`include`/`call` from `socrates_runes.F90`
  reaches about 175 files, 2.7 MB: 142 of 143 in `radiance_core`, 16 of 20 in
  `interface_core`, all 11 in `modules_core`, none elsewhere. The trace is
  approximate (it missed `set_n_cloud_parameter.F90`, called as a function,
  and wrongly pulled 5 COSP files through shared subroutine names); the
  definitive list is whatever links a test program calling RUNES with no
  undefined symbols.
- `COPYRIGHT.txt` and `README` from the release; a short `VENDORED.md` saying
  which release, the tarball's SHA-256, how the subset was chosen, and the one
  replaced file.
- `ereport_mod`: SOCRATES's `modules_core/ereport_mod.F90` is the stand-in a
  host model replaces (the UM supplies its own). We replace it with ours,
  under `fortran/_lib/socrates/host/`, which records a fatal error (code,
  routine, message) in module variables instead of calling `STOP`. The binder
  checks that record after each RUNES or spectrum call and returns a nonzero
  `status` and the message; the Python wrapper raises. Because SOCRATES code
  after a fatal `Ereport` may keep running on bad data, the Python wrapper
  also checks beforehand everything it can (file exists and parses, gases the
  file needs are supplied, shapes), so the fatal path is a last resort.
- A Makefile in the style of `_lib/rrtmg_lw/Makefile`: an explicit object
  list in module-dependency order (generated once by a small script, kept in
  the repo), `.F90` compiled with the preprocessor on, producing
  `libsocrates.a`; wired into `_lib/Makefile` as `socrates_lib` and into
  `build_static_libraries` / `_cffi_build.py`. OpenMP on (`-fopenmp`) as for
  RRTMG.

### Binder: `fortran/_lib/socrates/binder/socrates_c_binder.f90`

Ours, not SOCRATES's. Entry points (every argument by pointer):

- `socrates_read_spectrum(char *path, int32_t *path_len, int32_t *source,
  int32_t *n_band, int32_t *status, char *message, int32_t *message_len)` —
  `source` 1 = longwave, 2 = shortwave; loads the file into SOCRATES's module
  spectrum store under the name `lw` or `sw` (replacing any earlier one), via
  `set_spectrum`. Returns the number of bands.
- `socrates_spectrum_gases(int32_t *source, int32_t *max_gases,
  int32_t *gas_ids, int32_t *n_gases)` — the SOCRATES gas identifiers
  (`gas_list_pcf` numbering) the loaded file has absorption data for, so Python
  can require exactly those.
- `socrates_longwave(...)` and `socrates_shortwave(...)`: one RUNES call for
  all columns. Inputs: `n_profile`, `n_layer`, `n_gas_ids` (the length of the
  gas axis), pressure and temperature on layers and levels, a packed gas array
  of mass mixing ratios `gas_mmr(n_profile, n_layer, n_gas_ids)` indexed by
  SOCRATES gas id (each slice passed to RUNES's named argument; zeros for
  gases the spectrum lacks), physical constants `g` and `cp` (layer mass
  `Δp/g` and heat capacity computed in the binder; no globals module), surface
  temperature (LW), cos zenith angle and top-of-atmosphere irradiance (SW),
  surface albedos (direct, diffuse; LW emissivity = 1 − albedo), and cloud
  fields: fraction, liquid and ice mass mixing ratios, liquid and ice
  effective dimensions, and cloud options (below). Outputs: all-sky and
  clear-sky upward and downward fluxes on levels, heating rates on layers, and
  optionally band-resolved upward and downward fluxes `(n_profile, n_level,
  n_band)` when a flag asks for them (the band-by-band CORK checks need
  them). Plus `status`, `message`.
- Clouds, McICA included (decided by Joy). Integer options passed by pointer:
  cloud representation (off, or combined ice and water as Giri had), overlap
  (maximum-random, random, exponential-random with a decorrelation length),
  sub-grid treatment (homogeneous, or McICA), the liquid and ice
  parametrisation types (Giri's: liquid 5, ice 8), and an `int32` random seed
  for McICA sampling. McICA needs a data file matched to the spectral file
  (`mcica_data`); a `socrates_read_mcica_data(...)` entry point (or an extra
  path argument to `socrates_read_spectrum`, builder's choice) loads it.
  ga7, ga9 and SOCRATES's `mars_dsa` directory each ship one; Giri's THAI
  files have none, so McICA on those files raises a clear error unless a
  matching file is found or made (THAI cases are cloud-free in the CORK
  checks, so this blocks nothing).
- `socrates_set_num_threads`, `socrates_get_max_threads`.

Column order: climt's arrays are `(level, column)` C order, so the Fortran
side sees `(column, level)` — RUNES's `(n_profile, n_layer)` with
`l_profile_last = .false.` and `l_invert = .true.` as Giri had (climt level 0
is at the surface).

Threading: RUNES works on the module spectrum store read-only during a call;
whether an OpenMP loop over blocks of columns is safe has to be shown, not
assumed (left to the builder; if it is not safe, the thread routines still
exist and the loop runs serially).

### Python wrapper: `fortran/climt_fortran/_socrates.py`

Same shape as `_rrtmg_lw.py`: `read_spectrum(path, source)`, `spectrum_gases(source)`,
`longwave(...)`, `shortwave(...)`, `set_num_threads`, `get_max_threads`;
argument checks with names; numba kernel; raises on nonzero `status` with
SOCRATES's message. Module docstring states shapes, units and the
thread-safety rule (do not call from two threads at once).

### climt components: `climt/_components/socrates/`

- `SocratesLongwave(spectral_file=..., ...)`, `SocratesShortwave(...)`. Input
  names follow RRTMG's components where the quantity is the same (pressure,
  temperature, surface temperature, specific humidity, `mole_fraction_of_*`,
  cloud fields, `zenith_angle`/solar input as `RRTMGShortwave` takes them).
  Gas input properties are built from the spectral file's gas list, so a
  component asks only for the gases its file absorbs with. The component
  converts mole fractions to mass mixing ratios with each gas's molar mass
  and the dry-air molar mass from sympl constants, and specific humidity to
  the water mass mixing ratio RUNES expects; it converts cloud water paths to
  mass mixing ratios with the layer mass.
- Outputs named as RRTMG's (`upwelling_longwave_flux_in_air`, …, tendency of
  `air_temperature`), plus clear-sky fluxes; band fluxes as an opt-in
  diagnostic.
- Cloud options as constructor arguments, named and defaulted like
  `RRTMGLongwave`/`RRTMGShortwave` where the concept is the same (overlap
  method, McICA on/off, seed), so the ladder can run SOCRATES and RRTMG with
  matching cloud treatment.
- Spectral files are found by name in climt's data directory
  (`climt/_data/socrates/`) or by absolute path, replacing Giri's walk over the
  unpacked tarball.

### Spectral files shipped

- Earth: SOCRATES `ga7` LW and SW (`sp_lw_ga7`, `sp_sw_ga7` and their `_k`
  files; about 1.3 MB), the default; `ga9` if its size is similar and the
  difference matters for the paper.
- TRAPPIST-1e, both lit by TRAPPIST-1: Giri's THAI files.
  `sp_lw_17_trappist1e`/`sp_sw_42_trappist1e` (N₂ atmosphere with CO₂; pairs
  with CORK `trappist1e_hab1`) and `sp_lw_17_dsa_mars`/
  `sp_sw_42_dsa_mars_trappist1` (CO₂ atmosphere; despite the name, not Mars;
  pairs with CORK `trappist1e_hab2`). Giri's commit has no generation inputs
  for the `dsa_mars` pair; its provenance note says so.
- Sun-lit Mars: SOCRATES's own `data/spectra/mars_dsa` files
  (`sp_lw_17_dsa_mars_so2`, `sp_sw_42_dsa_mars_sun_so2`, their `_k` files and
  `mcica_data`; pairs with CORK `mars`). These include SO₂ as an absorber; the
  component supplies zero SO₂ by default.
- Size: the `_k` files of the THAI and Mars sets are large (about 105 MB raw,
  roughly 25 MB with xz). They are **published as GitHub release assets**
  (decided by Joy), not committed or put in the wheel:
  - one release on `CliMT/climt` used only for data, with its own tag
    (e.g. `socrates-spectra-v1`), so the files do not move with climt
    versions (my call);
  - one xz-compressed file per spectral file;
  - climt fetches a file the first time a component names it, checks its
    SHA-256 against a table in climt, decompresses it into a user cache
    directory (overridable with an environment variable), and reuses it
    afterwards; with no network and no cached copy it raises an error that
    says which file is needed and where to put it. A small standard-library
    downloader (`urllib`, `hashlib`, `lzma`), not a new dependency (my call);
  - tests that need these files skip when they cannot be fetched;
  - publishing the release is a step for Joy to approve or do; until it
    exists, the files can be placed in the cache by hand from Giri's commit.
- The star is baked into each SW spectral file (its solar spectrum block), so
  "the TRAPPIST-1 star" means choosing `sp_sw_42_trappist1e`; the component
  takes only the total irradiance.
- Giri's generation inputs (skeleton files, `mk_sp_*` scripts, gas fractions,
  reference p–T) go into `scripts/socrates_spectral_files/` as provenance;
  HITRAN `.par` and `.cia` files do not.

### Verification

- **Link test**: a Fortran test program calls RUNES through the binder on a
  fixed column, links with no undefined symbols. Confirms the vendored subset.
- **Reproduce Giri's numbers where his inputs were right**: for a
  cloud-free column whose only absorbing gas is H₂O (Giri passes specific
  humidity, which RUNES takes as the water mass mixing ratio), the port's LW
  and SW fluxes match Giri's wrapper to round-off. Fixture recorded once from
  his build (his Makefile needs GNU `sed`; build it on Linux or with `gsed`).
- **Against the SOCRATES standalone driver**: the `runes_driver` example in
  the release, built and run on its own column, matches the port to
  round-off.
- **Earth against RRTMG**: on the standard mid-latitude column, OLR within a
  few W m⁻², SW absorbed within a few W m⁻², heating-rate profiles close in
  the troposphere; and the instantaneous CO₂-doubling forcing at the
  tropopause within 10% of RRTMG's on the same column.
- **Clouds against RRTMG (Earth)**: on a column with a low liquid and a high
  ice cloud, LW and SW cloud radiative effect at TOA and surface within a
  stated tolerance of RRTMG's with the same overlap; homogeneous clouds
  first (deterministic), then McICA, whose mean over seeds approaches the
  homogeneous maximum-random result and whose single-seed result differs from
  it (the test that sampling happens). One test checks that cloud radiative
  effect scales with cloud fraction, not its square, at fixed in-cloud water
  (catches the path/mixing-ratio conversion).
- **CORK against SOCRATES, broadband**: for TRAPPIST-1e Hab1, Hab2 and sun-lit
  Mars, OLR, absorbed SW and heating rates on the CORK test atmospheres. The
  tolerance comes from the first comparison and is written down with the
  reason: disagreement is a finding about CORK, not a failure of the port.
  Known before running: CORK's SW tables start at 3250 cm⁻¹ and so leave out
  about 14% of a 2566 K star's flux, which SOCRATES includes; this is
  reported, not tolerated silently.
- **CORK against SOCRATES, by band**: see Phase 3.
- **Argument-order test** for each entry point, as for RRTMG.
- **Error path**: a missing spectral file and a file missing a required gas
  each raise a Python exception, and the interpreter survives.
- **Speed**: per-call wrapper overhead against a bare cffi call, as in R15
  (no Cython baseline exists for SOCRATES; the gate is wrapper/bare ≤ 1.10).

### Phase 3: CORK tables on SOCRATES's band edges

CORK's planet tables use 5 LW and 5 SW bands with edges that coincide with
none of SOCRATES's inner edges (SOCRATES LW 17 bands to 3000 cm⁻¹, SW 42
bands from 500 to 50000 cm⁻¹), so bands cannot be compared directly and
SOCRATES band fluxes cannot be rebinned onto CORK's edges. Joy chose to build
CORK tables on SOCRATES's edges: for each of the three planet cases, run the
existing CORK table builder (`scripts/cork_table_builder/`, linepyline env)
with the band edges read from the SOCRATES spectral file, same gases and
p–T grid as the shipped CORK table, and compare per-band upward and downward
fluxes with SOCRATES's band outputs. These tables are diagnostic, not new
defaults; where they live (committed, or release assets like the SOCRATES
files) follows their size. This phase depends on Phases 1–2 and could become
its own plan.

## Phases

1. Vendored SOCRATES subset, host `ereport`, binder, cffi module, Python
   wrapper; link test, standalone-driver match, Giri match, argument-order,
   error path, speed. Clear sky and homogeneous clouds.
2. climt components, spectral-file fetching, McICA; Earth vs RRTMG (clear and
   cloudy), broadband CORK checks on the three planet cases.
3. CORK tables on SOCRATES's band edges and the band-by-band comparison.

## Left to the builder

- The exact vendored file list (from the link test) and the dependency-order
  script.
- Whether the OpenMP column loop is safe, and the block size.
- Whether the numba kernel or plain cffi meets the speed gate.
- Exact argument order of the binder entry points, and the molar-mass table
  for the gases.
- Whether `ga9` ships alongside `ga7`.
