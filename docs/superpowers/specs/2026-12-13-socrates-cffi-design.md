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
- Physically right inputs. Giri's version has three unit errors that the
  port fixes: RUNES takes **mass** mixing ratios of each gas, but Giri passes
  mole fractions straight from the state (CO₂ is then too small by
  44/29 ≈ 1.52); it passes in-cloud water *paths* (kg m⁻²) where RUNES takes
  gridbox-mean mass mixing ratios (kg kg⁻¹); and it passes particle sizes in
  µm where SOCRATES takes metres, so every cloud was clamped to the largest
  size the spectral file allows.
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
  host model replaces (the UM supplies its own). Ours lives in
  `fortran/_lib/socrates/host/ereport_mod.F90` and the upstream one is not
  compiled. It keeps the upstream interface and differs in what it does:
  - a fatal error (`ErrorStatus > 0`) is recorded (first one wins: code,
    routine, message) in module variables instead of calling `STOP`;
  - warnings (`ErrorStatus < 0`) are recorded too (last one, and a count),
    not printed to stdout;
  - like upstream, it resets `ErrorStatus = 0` before returning. This matters:
    several `interface_core` routines declare `integer :: ierr = i_normal`,
    which gives `ierr` the implicit `SAVE` attribute, so a status left nonzero
    would poison every later call;
  - updates to the record are inside `!$omp critical`.
  The binder clears the record before each call, reads it after, and returns
  a nonzero `status` with the message; the Python wrapper raises
  `RuntimeError` naming SOCRATES's routine and message. Because SOCRATES code
  after a fatal `Ereport` keeps running on bad data, the wrapper also checks
  beforehand everything it can (file exists, path length, gases the file needs
  are supplied, shapes, cloud inputs present when clouds are on), so the fatal
  path is a last resort.
- A Makefile in the style of `_lib/rrtmg_lw/Makefile`: an explicit object
  list in module-dependency order (generated once by a small script, kept in
  the repo), `.F90` compiled with the preprocessor on, producing
  `libsocrates.a`; wired into `_lib/Makefile` (`socrates_lib` in `all`, and in
  `clean`) and into `build_static_libraries` / `_cffi_build.py`. OpenMP on
  (`-fopenmp`) as for RRTMG.

### Binder: `fortran/_lib/socrates/binder/socrates_c_binder.f90`

Ours, not SOCRATES's. Every argument by pointer; every entry point that can
fail ends with `int32_t *status, char *message, int32_t *message_len`.

**Spectral data as handles, not SOCRATES's named slots.** SOCRATES's own
store (`spectrum_array` under names such as `'lw'`, through `set_spectrum`)
is not used: reloading a slot re-reads into arrays that `allocate_spectrum`
only allocates when unallocated, so a larger file after a smaller one
overruns them; and two components with different files would share one slot.
Instead the binder keeps its own table of `StrSpecData` (and `StrMcica`)
entries and hands out integer handles:

- `socrates_load_spectrum(char *path, int32_t *path_len, int32_t *handle,
  int32_t *n_band, ...status)` calls `set_spectrum(spectrum=<table entry>,
  spectral_file=path, l_all_gases=.true.)` with no `spectrum_name`. That
  branch of `set_spectrum` reads into the entry we own, fills the blue-band
  weights and maps k-terms to sub-bands, and with `l_all_gases` keeps every
  gas (without it, `compress_spectrum` drops all gases not flagged).
- `socrates_load_mcica(char *path, int32_t *path_len, int32_t *spectrum_handle,
  int32_t *is_sw, ...status)` reads the McICA data into the `StrMcica` entry
  of that spectrum handle with `read_mcica_data(mcica, path, sp_sw=...)` or
  `(..., sp_lw=...)` (`def_mcica.F90`; both spectra are optional arguments,
  and the structure is ours, so `set_mcica`'s named slots are not used).
- `socrates_free_spectrum(int32_t *handle)` deallocates both
  (`deallocate_spectrum`, `deallocate_mcica`) and frees the handle. A handle
  is never reloaded in place.
- `socrates_spectrum_info(int32_t *handle, int32_t *n_band,
  double *band_edges, int32_t *max_gases, int32_t *gas_ids, int32_t *n_gases)`:
  band edges (m, upper and lower per band) for VIS/NIR albedo mapping and the
  Phase 3 tables, and the absorber ids (`gas_list_pcf` numbering) the file has
  data for. An id that is not a RUNES gas argument (e.g. `IP_air = 38`) makes
  the load fail with a clear message.

Paths: SOCRATES builds the k-file name as `trim(path)//'_k'` in a
`CHARACTER(LEN=256)`, so the Python wrapper rejects paths longer than 254
bytes with `ValueError` naming the limit.

**The calls.** `socrates_longwave(...)` and `socrates_shortwave(...)`, one
RUNES call for all columns, passing `spectrum=` and `mcica_data=` from the
handle table (never `spectrum_name`). Inputs:

- sizes: `n_profile`, `n_layer`, `n_gas_ids` (length of the gas axis);
- `p_layer`, `t_layer` `(n_profile, n_layer)`; `p_level`, `t_level`
  `(n_profile, n_layer + 1)`;
- `mass` and `density` `(n_profile, n_layer)`: layer mass per area (kg m⁻²)
  and density (kg m⁻³) of moist air, computed in Python (below). Density is
  required: SOCRATES multiplies every continuum and collision-induced
  absorption coefficient by it (`radiance_calc.F90`, `rescale_continuum.F90`),
  so without it the H₂O continuum on Earth and CO₂–CO₂ / N₂–N₂ CIA on Mars and
  TRAPPIST-1e are wrong. `layer_heat_capacity = mass · cp` is formed in the
  binder from `cp`;
- `gas_mmr(n_profile, n_layer, n_gas_ids)`: mass fractions (kg gas per kg
  moist air), indexed by SOCRATES gas id, each slice passed to RUNES's named
  argument; zeros for gases the spectrum lacks;
- surface: LW `t_ground (n_profile)` and band emissivity as
  `albedo_diff (n_profile, n_band) = 1 − emissivity`; SW
  `albedo_dir`, `albedo_diff (n_profile, n_band)`; `l_grey_albedo = .false.`;
- SW forcing: `cos_zenith_angle (n_profile)`, `solar_irrad (n_profile)`
  (TOA irradiance normal to the beam, W m⁻²);
- clouds (decided by Joy: McICA included): `cloud_frac`, `liq_frac`,
  `ice_frac`, `liq_mmr`, `ice_mmr` (gridbox means), `liq_dim`, `ice_dim` (m),
  all `(n_profile, n_layer)`; integer options `i_cloud_representation` (off,
  or combined ice and water), `i_overlap` (maximum-random, random,
  exponential-random with `cloud_vertical_decorr` in Pa), `i_inhom`
  (homogeneous or McICA), `i_st_water`, `i_st_ice` (defaults: Giri's 5 and
  8), and `rand_seed (n_profile)` (`int32`, one per column; SOCRATES takes an
  array);
- control flags fixed by the binder, not left to SOCRATES's defaults:
  `l_rayleigh = .true.` for SW and `.false.` for LW (SOCRATES defaults it
  off, which silently drops Rayleigh scattering), `l_aerosol = .false.`
  (`set_control` turns it on by default), `l_mixing_ratio = .false.`
  (gas amounts are mass fractions of moist air, `mass`/`density` moist);
- `l_band_fluxes (int32)`: when 1, band-resolved upward and downward fluxes
  (and SW direct) `(n_profile, n_layer + 1, n_band)` are filled; when 0 the
  binder leaves `diag%flux_*_band` unassociated, so SOCRATES does no band
  work.

Outputs: all-sky and clear-sky upward and downward fluxes on levels, SW
direct flux, heating rates on layers, band fluxes when asked; `status`,
`message`. Plus `socrates_set_num_threads`, `socrates_get_max_threads`.

Column order: climt's arrays are `(level, column)` C order, so the Fortran
side sees `(column, level)` — RUNES's `(n_profile, n_layer)` with
`l_profile_last = .false.` and `l_invert = .true.` as Giri had (climt level 0
is at the surface).

Threading: whether an OpenMP loop over blocks of columns is safe has to be
shown, not assumed. The audit covers explicit `SAVE`, module variables, and
locals initialised on their declaration line (implicit `SAVE`; at least seven
`interface_core` routines have `ierr = i_normal`), across `radiance_core` and
`interface_core`. If not safe, the thread routines exist and the call runs
serially.

### Python wrapper: `fortran/climt_fortran/_socrates.py`

Same shape as `_rrtmg_lw.py`: `load_spectrum(path) -> handle`,
`load_mcica(path, handle, is_sw)`, `free_spectrum(handle)`, `spectrum_info(handle)`,
`longwave(...)`, `shortwave(...)`, `set_num_threads`, `get_max_threads`;
argument checks with names; numba kernel; raises on nonzero `status` with
SOCRATES's message. Module docstring states shapes, units and the
thread-safety rule (do not call from two threads at once).

### climt components: `climt/_components/socrates/`

`SocratesLongwave(spectral_file="sp_lw_ga9", ...)`,
`SocratesShortwave(spectral_file="sp_sw_ga9", ...)`. Each loads its own
spectrum handle in `__init__` (freed when the component is garbage-collected),
so components with different files coexist.

**Gas inputs** (my call, resolving review item 5). `sympl` requires every
`input_properties` key in the state, so a component cannot simply ask for
every absorber its file lists (`sp_lw_ga7` lists SO₂, CFC-113, HFC-134a and
OCS, which climt has no initialisers for; the Mars and THAI SW files list N₂
and Ar for Rayleigh scattering). Policy:
- *State gases*: H₂O (`specific_humidity`), CO₂, O₃, CH₄, N₂O, O₂, CFC-11,
  CFC-12, CFC-22 (`mole_fraction_of_cfc22_in_air`, the RRTMG name; SOCRATES
  calls it `hcfc22`), N₂ and Ar. Each is an input when the file lists it.
  climt gains initialisers for `mole_fraction_of_nitrogen_in_air` and
  `mole_fraction_of_argon_in_air` (Earth values), so
  `get_default_state([SocratesShortwave()])` works and an Earth state built
  for RRTMG plus those two runs SOCRATES.
- *Trace gases*: any other absorber in the file (SO₂, OCS, CFC-113,
  HFC-134a, …) is zero unless named in a constructor argument
  `trace_gases=("so2", ...)`, which adds `mole_fraction_of_<name>_in_air`
  to the inputs.

**Gas units.** RUNES runs with `l_mixing_ratio = .false.`, so every gas
amount is a mass fraction of moist air and `mass`/`density` are moist.
- H₂O: `specific_humidity` passed unchanged.
- Other gases, given as mole fractions of dry air `x_i`:
  `w_i = x_i · M_i / M_dry · (1 − q)`, with `M_i` from a molar-mass table in
  the component and `M_dry = molar_mass_of_dry_air` from the active
  atmospheric-properties profile. The component raises if any `w_i > 1`
  (a pure-CO₂ atmosphere run with Earth's 28.97 g mol⁻¹ gives 1.52). Hab2
  needs a profile with `M_dry = 44.01`: add
  `climt/_data/atmospheric_properties/trappist1e_hab2.toml`.
- Known SOCRATES limitation, written into the docstring: it hard-codes the
  molar mass of air (0.028966 kg mol⁻¹, `rad_ccf.F90`) in the
  self-broadening gas fraction and the H₂O foreign continuum. Small residuals
  against CORK on Hab2 and Mars can come from this and are not a wrapper bug.

**Layer mass and density.** `mass = Δp / g` from interface pressures;
`density = p / (R_dry · T_v)` with `T_v = T (1 + (R_v/R_dry − 1) q)` and
`R_dry` from the profile.

**Clouds.** climt's (RRTMG's) cloud inputs are in-cloud water paths and
sizes in µm; SOCRATES takes gridbox-mean mass mixing ratios (it divides by
cloud fraction itself) and sizes in m. So:
- `liq_mmr = cloud_frac · LWP_in_cloud / mass`, `ice_mmr` likewise. At fixed
  in-cloud path, optical depth then stays fixed and cloud radiative effect
  scales with `cloud_frac`;
- `liq_dim = cloud_water_droplet_radius · 1e-6`, `ice_dim` from
  `cloud_ice_particle_size · 1e-6`, after the builder confirms (and the
  docstring states) which ice size definition SOCRATES ice type 8 expects and
  how it relates to RRTMG's (effective radius for Ebert–Curry, generalised
  effective size for Fu). If they differ, the component converts;
- `liq_frac = cloud_frac · LWP / (LWP + IWP)`, `ice_frac` likewise (zero
  where both are zero). SOCRATES's combined ice-water representation needs
  them (fatal error without) and splits a mixed-phase layer into separate
  liquid and ice parts, where RRTMG mixes phases in one cloudy part. This is
  a real difference between the schemes, documented, and the reason
  mixed-phase layers get a looser tolerance in the RRTMG comparison than
  single-phase ones.
- Constructor options named like RRTMG's where the concept is the same:
  `cloud_overlap_method` (`clear_only`, `random`, `maximum_random`,
  `exponential_random`), `mcica` (bool), and `seed=None` (McICA seeds drawn
  per call when None, as RRTMG does; fixed when an int, for reproducible
  tests).

**Surface.**
- LW: `surface_longwave_emissivity` with dims
  `("num_longwave_bands", "*")`, as RRTMG and CORK; `__init__` calls
  `set_num_longwave_bands(n_band)`.
- SW: RRTMG's four inputs (`surface_albedo_for_direct_shortwave`,
  `…_diffuse_shortwave`, `…_direct_near_infrared`,
  `…_diffuse_near_infrared`). Each SOCRATES band takes the visible or
  near-infrared value by the position of its centre against 0.7 µm (my call;
  simple and matches RRTMG's split).
- SW forcing as `RRTMGShortwave`: `zenith_angle`, `solar_constant`,
  `flux_adjustment_for_earth_sun_distance`, and
  `grouped_parameters = {"stellar_irradiance": ...}` the same way.

**Outputs** named as RRTMG's (`upwelling_longwave_flux_in_air`, …, tendency
of `air_temperature`), plus clear-sky fluxes. Band fluxes are opt-in
(`band_fluxes=True`) and use a `num_longwave_bands` / `num_shortwave_bands`
dimension.

**Wiring** (each is a one-line change, listed so none is missed):
- `climt/_core/fortran.py` and `fortran/climt_fortran/__init__.py`:
  `MODULES` gains `"_socrates"`;
- `climt/_core/registry.py`: `FORTRAN_BACKED` gains `"SocratesLongwave"`
  and `"SocratesShortwave"` → `"_socrates"`;
- `climt/_core/column_model.py`: `_rrtmg_openmp_modules` (renamed to
  `_openmp_modules`) also returns `climt_fortran._socrates`, so
  `ColumnModel.run(threads=...)` controls SOCRATES's threads;
- `climt/__init__.py` and `climt/_components/__init__.py` export the two
  components;
- `build_column_model` (`climt/_core/compile.py`): the components work in it,
  with the band-flux option off; a test builds one;
- `pyproject.toml` `[tool.setuptools.package-data]`: add
  `"_data/socrates/*"` (package data is explicit in this repo, so the ga7
  files would otherwise be missing from wheels);
- `fortran/setup.py`: `cffi_modules` gains `"_cffi_build.py:socrates_ffi"`;
  `fortran/tests/test_climt_fortran.py`: `EXPECTED` gains `_socrates`;
- the climt-fortran release workflow runs `pytest fortran/tests` without
  climt installed, so `fortran/tests/fixtures/socrates/` carries its own
  copy of the ga9 LW and SW files and `mcica_data` (3.4 MB; the same files as
  climt's default, so the release's known-good output applies to both).

### Spectral files shipped

- Earth: SOCRATES `ga9` LW and SW (`sp_lw_ga9`, `sp_sw_ga9`, their `_k`
  files and `mcica_data`; 3.4 MB) in `climt/_data/socrates/`, the default.
  ga9 rather than ga7 (my call): it is the newer GA configuration, the same
  size, and the one the release's RUNES known-good output uses (below).
- TRAPPIST-1e, both lit by TRAPPIST-1: Giri's THAI files.
  `sp_lw_17_trappist1e`/`sp_sw_42_trappist1e` (N₂ atmosphere with CO₂; pairs
  with CORK `trappist1e_hab1`) and `sp_lw_17_dsa_mars`/
  `sp_sw_42_dsa_mars_trappist1` (CO₂ atmosphere; despite the name, not Mars;
  pairs with CORK `trappist1e_hab2`). Giri's commit has no generation inputs
  for the `dsa_mars` pair; its provenance note says so.
- Sun-lit Mars: SOCRATES's own `data/spectra/mars_dsa` files
  (`sp_lw_17_dsa_mars_so2`, `sp_sw_42_dsa_mars_sun_so2`, their `_k` files and
  `mcica_data`; pairs with CORK `mars`). These list SO₂; under the gas policy
  it is zero unless `trace_gases=("so2",)`.
- Size: the `_k` files of the THAI and Mars sets are large (about 105 MB raw,
  roughly 25 MB with xz). They are **published as GitHub release assets**
  (decided by Joy), not committed or put in the wheel:
  - one release on `CliMT/climt` used only for data, with its own tag
    `socrates-spectra-v1`, so the files do not move with climt versions (my
    call);
  - one xz-compressed file per spectral, `_k` and McICA file;
  - climt fetches a set the first time a component names it, checks each
    file's SHA-256 against a table in climt, decompresses it to a temporary
    file in the cache directory and moves it into place with `os.replace`
    (safe against interrupted downloads and parallel test workers). A file
    and its `_k` file end up in the same directory, as SOCRATES requires.
    Cache: `$CLIMT_SOCRATES_DATA_DIR`, else `$XDG_CACHE_HOME/climt/socrates`,
    else `~/.cache/climt/socrates`. With no network and no cached copy it
    raises an error naming the file and the cache directory. Standard library
    only (`urllib`, `hashlib`, `lzma`), no new dependency (my call);
  - tests that need these files skip when they cannot be fetched;
  - publishing the release is a step for Joy to approve or do; until it
    exists, the files can be placed in the cache by hand from Giri's commit
    and the SOCRATES release.
- The star is baked into each SW spectral file (its solar spectrum block), so
  "the TRAPPIST-1 star" means choosing a TRAPPIST-1 file; the component takes
  only the total irradiance.
- Giri's generation inputs (skeleton files, `mk_sp_*` scripts, gas fractions,
  reference p–T) go into `scripts/socrates_spectral_files/` as provenance;
  HITRAN `.par` and `.cia` files do not.

### Verification

- **Link test**: a Fortran test program calls RUNES through the binder on a
  fixed column, links with no undefined symbols. Confirms the vendored subset.
- **Against SOCRATES's own known-good output**: the release's
  `examples/runes` runs `src/aux/runes_driver.f90` (a 32-layer clear-sky
  column, ga9 files, SW with Rayleigh, LW with and without a skin
  temperature) and ships its output for gfortran 8.1
  (`examples/runes/gfortran_8_1_0.txt`). The driver (vendored unmodified
  under `fortran/_lib/socrates/test/`) built against our `libsocrates.a`
  reproduces that file to 1e-6 relative (the link test), and the binder fed
  the same column (bottom-up, per-band albedo equal to the driver's grey
  albedo, well-mixed gases as constant profiles) reproduces it to 1e-6 too.
  This is the primary correctness reference for the binder.
- **Reproduce Giri's numbers where his inputs were right**: a cloud-free
  column whose only absorbing gas is H₂O (he passes specific humidity, which
  is what RUNES takes), with the same `t_level`, density
  (`p / (R_dry T)`, as he computed it), albedos and Rayleigh setting, so
  round-off agreement is achievable. Fixture recorded once from his build
  (his Makefile needs GNU `sed`; build it on Linux or with `gsed`).
- **Earth against RRTMG**: on the standard mid-latitude column, OLR within a
  few W m⁻², SW absorbed within a few W m⁻², heating-rate profiles close in
  the troposphere; and the instantaneous CO₂-doubling forcing at the
  tropopause within 10% of RRTMG's on the same column.
- **Clouds against RRTMG (Earth)**: single-phase columns (a low liquid
  cloud; a high ice cloud) and a mixed-phase layer; LW and SW cloud
  radiative effect at TOA and surface within a stated tolerance of RRTMG's
  with the same overlap, looser for the mixed-phase case (see Clouds).
  Homogeneous clouds first (deterministic), then McICA: with a fixed seed it
  is reproducible; its mean over seeds approaches the homogeneous
  maximum-random result; two seeds give different results (sampling
  happens). One test checks that cloud radiative effect scales with cloud
  fraction, not its square, at fixed in-cloud water (catches the
  path-to-mixing-ratio conversion), and one that a 10 µm droplet gives a
  different result from a 20 µm droplet (catches the µm-to-m conversion).
- **Units**: a test that a pure-CO₂ column with Earth's `M_dry` raises, and
  that `w_CO2` on Earth is 1.52 times the mole fraction.
- **Rayleigh**: SW with an absorber-free atmosphere reflects more than with
  `l_rayleigh` off (a binder-level test), so the flag is really set.
- **CORK against SOCRATES, broadband**: for TRAPPIST-1e Hab1, Hab2 and
  sun-lit Mars, OLR, absorbed SW and heating rates on the CORK test
  atmospheres. The tolerance comes from the first comparison and is written
  down with the reason: disagreement is a finding about CORK, not a failure
  of the port. Known before running: CORK's SW tables start at 3250 cm⁻¹ and
  so leave out about 14% of a 2566 K star's flux, which SOCRATES includes;
  this is reported, not tolerated silently.
- **CORK against SOCRATES, by band**: see Phase 3.
- **Argument-order test** for each entry point, as for RRTMG.
- **Handles**: two spectra with different band counts (ga9 LW, 9 bands,
  and ga9 SW, 6 bands) alternate calls and each matches
  its own single-component result; loading a larger file after a smaller one
  works.
- **Error path**: a missing spectral file, a path over 254 bytes, a file
  missing a required gas, and clouds on without cloud inputs each raise a
  Python exception, and the interpreter survives; after an error the next
  good call succeeds (the record and `ierr` were reset).
- **Speed**: per-call wrapper overhead against a bare cffi call, as in R15
  (no Cython baseline exists for SOCRATES; the gate is wrapper/bare ≤ 1.10).

### Phase 3: CORK tables on SOCRATES's band edges

CORK's planet tables use a handful of bands (SW edges 3250/8000/14000/30000
cm⁻¹) whose edges do not line up with SOCRATES's (SOCRATES LW 17 bands to 3000 cm⁻¹, SW 42
bands from 500 to 50000 cm⁻¹), so bands cannot be compared directly and
SOCRATES band fluxes cannot be rebinned onto CORK's edges. Joy chose to build
CORK tables on SOCRATES's edges: for each of the three planet cases, run the
existing CORK table builder (`scripts/generate_cork_tables_linepyline.py`,
which already takes band edges per scenario, in the linepyline env) with the
edges read from the SOCRATES spectral file (`spectrum_info`), same gases and
p–T grid as the shipped CORK table, and compare per-band upward and downward
fluxes with SOCRATES's band outputs. Sun-lit Mars has no scenario in that
script yet; adding it is part of this phase. These tables are diagnostic,
not new defaults; where they live (committed, or release assets like the
SOCRATES files) follows their size. This phase depends on Phases 1–2 and
could become its own plan.

Phase 3 became its own spec and plan:
`docs/superpowers/specs/2026-12-14-socrates-phase3-cork-band-edges-design.md` and
`docs/superpowers/plans/2026-12-14-socrates-phase3-cork-band-edges.md`. Outcomes are recorded in
the consolidated CORK spec (§ SOCRATES Phase 3 outcomes) and in `debug_data/socrates_phase3/REPORT.md`.

## Phases

1. Vendored SOCRATES subset, host `ereport`, binder with handles, cffi module,
   Python wrapper; link test, standalone-driver match, Giri match,
   argument-order, handles, error path, Rayleigh flag, speed. Clear sky and
   homogeneous clouds at the binder level.
2. climt components (gas policy, units, clouds, surface), wiring, spectral-file
   fetching, McICA; Earth vs RRTMG (clear and cloudy), broadband CORK checks
   on the three planet cases.
3. CORK tables on SOCRATES's band edges and the band-by-band comparison.

## Review resolutions

agy's review (`2026-12-13-socrates-cffi-review.md`) was checked against the
SOCRATES 25.11 source and climt; every point held. Where each is resolved:
1 density → Binder, Calls; 2 spectrum reload and gas stripping → Binder,
handles; 3 cloud units, gridbox mean, liquid/ice fractions → Components,
Clouds; 4 gas units, Hab2 molar mass, SOCRATES's fixed air molar mass →
Components, Gas units; 5 gas inputs → Components, Gas inputs; 6 Rayleigh and
aerosol flags → Binder, control flags; 7 surface → Components, Surface;
8 implicit `SAVE` and `ereport` state → Vendored source and Binder,
Threading; 9 wiring and packaging → Components, Wiring; minor notes (path
length, per-column seeds, downloader, band diagnostics, Giri fixture) →
their sections.

## Left to the builder

- The exact vendored file list (from the link test) and the dependency-order
  script.
- Whether the OpenMP column loop is safe, and the block size.
- Whether the numba kernel or plain cffi meets the speed gate.
- Exact argument order of the binder entry points, and the molar-mass table
  for the gases.
- The ice-size definition SOCRATES ice type 8 expects.
- The test spectral file under `fortran/tests/fixtures/socrates/`.
