# SOCRATES in climt-fortran Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Port Giri's SOCRATES wrapper to the climt-fortran 2.0 conventions: a
`_socrates` cffi module over a vendored, unmodified RUNES subset, and
`SocratesLongwave` / `SocratesShortwave` components with correct units,
clouds (McICA included), and checks against SOCRATES's known-good output,
RRTMG and CORK.

**Architecture:** SOCRATES 25.11's `radiance_core`, `interface_core` and
`modules_core` are committed unmodified under `fortran/_lib/socrates/src/`,
with our own `ereport_mod` and a Fortran binder that keeps spectra in a
handle table and calls RUNES once for all columns. A cffi module and a numba
kernel wrapper follow `_rrtmg_lw.py`. climt components convert climt's state
(mole fractions, in-cloud paths, µm) into what RUNES takes (mass fractions of
moist air, gridbox-mean mixing ratios, m).

**Tech Stack:** gfortran (Homebrew gcc on macOS), cffi API mode, numba,
numpy, sympl, pytest. Conda env `climt-dev` (full Fortran suite; in a
worktree set `PYTHONPATH=$PWD`).

**Spec:** `docs/superpowers/specs/2026-12-13-socrates-cffi-design.md`
(review: `docs/superpowers/specs/2026-12-13-socrates-cffi-review.md`). This
plan covers the spec's Phases 1 and 2. Phase 3 (CORK tables on SOCRATES's
band edges, linepyline env) gets its own plan once this lands.

**Sources:** SOCRATES 25.11 at `~/github/other_libs/socrates_2511` (tarball
`~/github/other_libs/socrates_2511.tar.xz`). Giri's wrapper:
`git show c7ab54d6:<path>` in the main checkout (paths under
`climt/_components/socrates/` and `climt/_lib/socrates/`).

## Global Constraints

- Vendored SOCRATES files are byte-identical to 25.11. The only replaced file
  is `modules_core/ereport_mod.F90` (ours in `host/`; upstream's not compiled).
- Every `bind(c)` argument by pointer; integers `int32_t`; reals float64.
- Wrong dtype → `TypeError` naming float64; any memory layout accepted;
  read-only/strided inputs copied (R14); outputs filled in place (R2).
- Calls go through a cached `numba.njit` kernel via
  `_numba_cffi.external_function` / `run_kernel`, as `_rrtmg_lw.py`.
- RUNES control flags set by the binder: SW `l_rayleigh = .true.`, LW
  `.false.`; `l_aerosol = .false.`; `l_mixing_ratio = .false.`;
  `l_invert = .true.`; `l_profile_last = .false.`.
- Gas amounts are mass fractions of moist air; `mass` (kg m⁻²) and
  `density` (kg m⁻³) are of moist air.
- No GNU-only build tools (no `sed -i`). No netCDF.
- climt-fortran stays 2.0.0, `INTERFACE_VERSION = 2`.
- Spectral files over the repo budget come from release `socrates-spectra-v1`
  on `CliMT/climt`; cache `$CLIMT_SOCRATES_DATA_DIR`, else
  `$XDG_CACHE_HOME/climt/socrates`, else `~/.cache/climt/socrates`.
- Paths given to SOCRATES are at most 254 bytes.
- Run the climt suite with `conda run -n climt-dev env PYTHONPATH=$PWD pytest`;
  the climt-fortran suite with
  `conda run -n climt-dev env CLIMT_REQUIRE_FORTRAN=1 pytest fortran/tests`.

## Review Focus

1. **Reusing a component after a SOCRATES error.** A user who hits an error
   (bad file, missing gas) and fixes their input expects the next call to
   work. Pinned in Task 2 (`test_error_then_success`).
2. **Two SOCRATES components with different spectral files in one model**
   (LW and SW always; ga9 next to a planet file in a comparison script).
   Each must keep its own spectrum. Pinned in Task 3
   (`test_two_handles_interleaved`).
3. **An Earth state built for RRTMG fed to SOCRATES.** The ladder swaps
   components on one state; it must run once N₂ and Ar are present, with
   SOCRATES-only trace gases defaulting to zero. Pinned in Task 7
   (`test_rrtmg_state_runs_socrates`).
4. **A non-Earth atmosphere with Earth's molar mass left loaded.** Running a
   CO₂ atmosphere without loading its profile gives mass fractions above 1;
   the user expects an error naming the profile, not wrong fluxes. Pinned in
   Task 6 (`test_pure_co2_with_earth_molar_mass_raises`).
5. **Clear-sky configuration with cloud fields in the state.** With
   `cloud_overlap_method="clear_only"` the cloud fields must be ignored, not
   required or used. Pinned in Task 7 (`test_clear_only_ignores_clouds`).

---

## File Structure

```
fortran/_lib/socrates/
  src/{radiance_core,interface_core,modules_core}/   SOCRATES 25.11, unmodified
  host/ereport_mod.F90                               our Ereport (records, no STOP)
  binder/socrates_c_binder.f90                       bind(c) entry points, handle table
  test/runes_driver.f90                              upstream src/aux driver, unmodified
  test/gfortran_8_1_0.txt                            upstream known-good output
  COPYRIGHT.txt  README  VENDORED.md
  sources.mk                                         generated object list, dependency order
  Makefile                                           libsocrates.a, runes_driver target
  order_sources.py                                   regenerates sources.mk
fortran/_lib/Makefile                                + socrates_lib
fortran/_cffi_build.py                               + SOCRATES_PROTOTYPES, socrates_ffi
fortran/setup.py                                     + "_cffi_build.py:socrates_ffi"
fortran/climt_fortran/__init__.py                    MODULES + "_socrates"
fortran/climt_fortran/_socrates.py                   wrapper
fortran/tests/fixtures/socrates/                     ga9 LW/SW + _k + mcica_data
fortran/tests/test_socrates_build.py                 link test, KGO
fortran/tests/test_socrates.py                       wrapper tests
fortran/tests/test_climt_fortran.py                  EXPECTED + _socrates
fortran/README.rst                                   module list, licences, changes
climt/_core/fortran.py                               MODULES + "_socrates"
climt/_core/registry.py                              FORTRAN_BACKED
climt/_core/column_model.py                          _openmp_modules
climt/_core/initialization.py                        N₂, Ar initialisers
climt/_data/atmospheric_properties/trappist1e_hab2.toml
climt/_data/socrates/                                ga9 LW/SW + _k + mcica_data
climt/_components/socrates/__init__.py
climt/_components/socrates/_gases.py                 gas table and mass fractions
climt/_components/socrates/_column.py                mass, density, clouds, albedo bands
climt/_components/socrates/_spectral_files.py        name → path, release fetch, cache
climt/_components/socrates/_manifest.py              release file names and SHA-256
climt/_components/socrates/longwave.py               SocratesLongwave
climt/_components/socrates/shortwave.py              SocratesShortwave
climt/_components/__init__.py, climt/__init__.py     exports
pyproject.toml                                       package-data "_data/socrates/*"
scripts/socrates_spectral_files/                     Giri's generation inputs, README
tests/test_socrates_*.py
```

---

### Task 1: Vendored SOCRATES subset that builds and reproduces its own known-good output

**Files:**
- Create: `fortran/_lib/socrates/` (all of the tree above except `binder/`)
- Modify: `fortran/_lib/Makefile`
- Create: `fortran/tests/test_socrates_build.py`

**Interfaces:**
- Produces: `fortran/_lib/<system>/libsocrates.a`; make targets
  `socrates_lib` (in `all` and `clean`) in `_lib/Makefile`, and
  `runes_driver` in `_lib/socrates/Makefile` (builds
  `fortran/_lib/socrates/test/runes_driver` linked against `libsocrates.a`).

- [ ] **Step 1: Copy the release files.** `src/radiance_core`,
  `src/interface_core`, `src/modules_core` (all files, then prune in Step 5),
  `COPYRIGHT.txt`, `README`; `src/aux/runes_driver.f90` and
  `examples/runes/gfortran_8_1_0.txt` into `test/`. Write `VENDORED.md`:
  release 25.11, SHA-256 of `socrates_2511.tar.xz`, how the subset was
  chosen (link closure of `socrates_runes.F90` + binder + `runes_driver`),
  the replaced file, and that nothing else differs (`diff -r` against the
  release is the check).

- [ ] **Step 2: Write `host/ereport_mod.F90`.** Module `ereport_mod`,
  subroutine `ereport(RoutineName, ErrorStatus, Cmessage)` with upstream's
  interface. Module state: `integer :: fatal_status = 0`,
  `character(len=256) :: fatal_routine = ''`,
  `character(len=errormessagelength) :: fatal_message = ''`,
  `integer :: n_warnings = 0`, `character(len=errormessagelength) ::
  last_warning = ''`. `ErrorStatus > 0`: record if `fatal_status == 0`
  (first wins). `ErrorStatus < 0`: count and keep last. Always set
  `ErrorStatus = 0` before return. Updates inside `!$omp critical
  (socrates_ereport)`. Public `ereport_clear()` resets the record. No
  output to any unit.

- [ ] **Step 3: Write `order_sources.py` and generate `sources.mk`.** The
  script parses `module`/`use` (case-insensitive) in `src/**`, `host/` and
  `binder/` and writes `SOCRATES_SOURCES = ...` in an order where every
  module is compiled before its users, excluding
  `src/modules_core/ereport_mod.F90`. Standard library only; run with any
  Python.

- [ ] **Step 4: Write `Makefile`.** Pattern rules for `.f90` and `.F90`
  (`$(FC) $(FFLAGS) -cpp -fopenmp -O2 -fPIC -c`), objects from
  `sources.mk`, `libsocrates.a` via `ar rcs`, copied to `$(LIB_DIR)` as the
  RRTMG Makefiles do; target `runes_driver` linking `test/runes_driver.f90`
  with `libsocrates.a` and `-fopenmp`. Add `socrates_lib` to
  `_lib/Makefile` (`all` and `clean`) in the RRTMG style.

- [ ] **Step 5: Prune to the link closure.** Build `runes_driver`; remove
  source files whose objects nothing references (check with `nm` on the
  driver and `libsocrates.a`, or by removing a file and relinking); rerun
  `order_sources.py`. Expected: about 175 files; COSP files are not needed.

- [ ] **Step 6: Write the test.** `fortran/tests/test_socrates_build.py`:

```python
pytestmark = pytest.mark.skipif(shutil.which(os.environ.get("FC", "gfortran")) is None, reason="no Fortran compiler")

def test_vendored_sources_match_release():
    # every file under fortran/_lib/socrates/src equals the release copy
    # (path from SOCRATES_RELEASE_DIR, skip if unset/absent)
    ...

def test_runes_driver_reproduces_known_good_output(tmp_path):
    # make -C fortran/_lib/socrates runes_driver; copy fixtures/socrates/sp_{lw,sw}_ga9*
    # into tmp_path; run the driver there; parse both outputs as float tables
    assert_allclose(ours, known_good, rtol=1e-6, atol=1e-6)
```

- [ ] **Step 7: Add the ga9 fixture.** Copy `data/spectra/ga9/{sp_lw_ga9,
  sp_lw_ga9_k, sp_sw_ga9, sp_sw_ga9_k, mcica_data}` to
  `fortran/tests/fixtures/socrates/`; add them to `fortran/MANIFEST.in`.

- [ ] **Step 8: Run.** `conda run -n climt-dev env CLIMT_REQUIRE_FORTRAN=1
  pytest fortran/tests/test_socrates_build.py -v` → both PASS (first skips
  unless `SOCRATES_RELEASE_DIR` is set; set it once to check).

- [ ] **Step 9: Commit** `feat(socrates): vendor the SOCRATES 25.11 RUNES subset with a host ereport`.

---

### Task 2: Binder spectrum handles, cffi module, and error path

**Files:**
- Create: `fortran/_lib/socrates/binder/socrates_c_binder.f90`
- Modify: `fortran/_lib/socrates/sources.mk` (rerun script),
  `fortran/_cffi_build.py`, `fortran/setup.py`,
  `fortran/climt_fortran/__init__.py`, `climt/_core/fortran.py`,
  `fortran/tests/test_climt_fortran.py`
- Create: `fortran/climt_fortran/_socrates.py`, `fortran/tests/test_socrates.py`

**Interfaces:**
- Produces (C, in `_cffi_build.py` as `SOCRATES_PROTOTYPES`; the binder
  defines all of them now, the two calls are filled in Task 3):

```c
void socrates_num_gas_ids(int32_t *n);                      /* npd_gases = 75 */
void socrates_load_spectrum(char *path, int32_t *path_len, int32_t *handle,
    int32_t *n_band, int32_t *status, char *message, int32_t *message_len);
void socrates_load_mcica(char *path, int32_t *path_len, int32_t *handle,
    int32_t *is_sw, int32_t *status, char *message, int32_t *message_len);
void socrates_free_spectrum(int32_t *handle);
void socrates_spectrum_info(int32_t *handle, int32_t *n_band,
    double *wavelength_short, double *wavelength_long,
    int32_t *max_gases, int32_t *gas_ids, int32_t *n_gases,
    int32_t *status, char *message, int32_t *message_len);
void socrates_set_num_threads(int32_t *n);
void socrates_get_max_threads(int32_t *n);
```

  `message` is a caller buffer of `*message_len` bytes (512); on return
  `*message_len` is the message length. `status` 0 = ok.
- Produces (Python, `climt_fortran._socrates`):
  `NUM_GAS_IDS: int`; `load_spectrum(path: str) -> int`;
  `load_mcica(path: str, handle: int, is_sw: bool) -> None`;
  `free_spectrum(handle: int) -> None`;
  `spectrum_info(handle: int) -> SpectrumInfo` (NamedTuple: `n_band: int`,
  `wavelength_short: ndarray (n_band,)` m, `wavelength_long: ndarray
  (n_band,)` m, `gas_ids: tuple[int, ...]`);
  `set_num_threads(n: int)`, `get_max_threads() -> int`;
  `SocratesError(RuntimeError)` carrying SOCRATES's routine and message.
- Handle table: `socrates_load_spectrum` takes a free slot (grow as
  needed), calls `set_spectrum(spectrum=table(h)%spec,
  spectral_file=path, l_all_gases=.true.)` (no `spectrum_name`). Handles
  are positive; 0 is "none". An absorber id that is not a RUNES gas
  argument fails the load.

- [ ] **Step 1: Write the failing tests** in `fortran/tests/test_socrates.py`:

```python
FIXTURES = Path(__file__).parent / "fixtures" / "socrates"

def test_load_and_info():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    info = _socrates.spectrum_info(h)
    assert info.n_band == 9
    assert info.gas_ids == (1, 2, 3, 4, 6, 9, 14, 15, 16, 17, 19, 25)
    assert info.wavelength_short[0] < info.wavelength_long[0]
    _socrates.free_spectrum(h)

def test_sw_info():  # sp_sw_ga9: 6 bands, gases (1, 2, 3, 4, 6, 7, 9, 25)

def test_missing_file_raises_and_process_survives():
    with pytest.raises(_socrates.SocratesError, match="sp_lw_nope"):
        _socrates.load_spectrum(str(FIXTURES / "sp_lw_nope"))

def test_long_path_rejected():
    with pytest.raises(ValueError, match="254"):
        _socrates.load_spectrum("/" + "a" * 260)

def test_error_then_success():            # Review Focus 1
    with pytest.raises(_socrates.SocratesError):
        _socrates.load_spectrum(str(FIXTURES / "sp_lw_nope"))
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    assert _socrates.spectrum_info(h).n_band == 9

def test_larger_after_smaller():
    a = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9")); _socrates.free_spectrum(a)
    b = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    assert _socrates.spectrum_info(b).n_band == 9

def test_mcica_loads():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    _socrates.load_mcica(str(FIXTURES / "mcica_data"), h, is_sw=False)

def test_num_gas_ids():
    assert _socrates.NUM_GAS_IDS == 75
```

  A missing file must reach Python as `SocratesError`: if SOCRATES's file
  open does not go through `ereport`, the wrapper checks existence first and
  raises `SocratesError` itself (the test does not care which).

- [ ] **Step 2: Run** `pytest fortran/tests/test_socrates.py -v` → FAIL
  (no module).

- [ ] **Step 3: Implement** the binder entry points, `SOCRATES_PROTOTYPES`
  and `socrates_ffi = _ffi("_socrates_cffi", SOCRATES_PROTOTYPES,
  "libsocrates.a", extra_flags=["-fopenmp"])`; `cffi_modules` in
  `setup.py`; `"_socrates"` in both `MODULES` tuples and in `EXPECTED` of
  `test_climt_fortran.py`; the Python functions above (plain cffi is fine
  for these: they are not per-step calls). Each binder entry point calls
  `ereport_clear()` first and copies the record into `status`/`message`
  after.

- [ ] **Step 4: Build and run** `pip install -e ./fortran` (from the
  worktree, `climt-dev`), then the tests → PASS; then the whole
  `fortran/tests` suite → PASS.

- [ ] **Step 5: Commit** `feat(socrates): binder spectrum handles and the _socrates cffi module`.

---

### Task 3: Longwave and shortwave calls, matching SOCRATES's known-good output

**Files:**
- Modify: `fortran/_lib/socrates/binder/socrates_c_binder.f90`,
  `fortran/_cffi_build.py`, `fortran/climt_fortran/_socrates.py`,
  `fortran/tests/test_socrates.py`
- Create: `fortran/tests/test_socrates_argument_order.py`

**Interfaces:**
- Produces (C):

```c
void socrates_longwave(int32_t *handle,
    int32_t *n_profile, int32_t *n_layer, int32_t *n_band, int32_t *n_gas_ids,
    double *p_layer, double *t_layer, double *p_level, double *t_level,
    double *mass, double *density, double *cp, double *gas_mmr,
    double *t_ground, double *surface_albedo,
    int32_t *cloud_options, double *cloud_vertical_decorr, int32_t *rand_seed,
    double *cloud_frac, double *liq_frac, double *ice_frac,
    double *liq_mmr, double *ice_mmr, double *liq_dim, double *ice_dim,
    int32_t *l_band_fluxes,
    double *flux_up, double *flux_down, double *heating_rate,
    double *flux_up_clear, double *flux_down_clear, double *heating_rate_clear,
    double *flux_up_band, double *flux_down_band,
    int32_t *status, char *message, int32_t *message_len);

void socrates_shortwave(int32_t *handle,
    int32_t *n_profile, int32_t *n_layer, int32_t *n_band, int32_t *n_gas_ids,
    double *p_layer, double *t_layer, double *p_level, double *t_level,
    double *mass, double *density, double *cp, double *gas_mmr,
    double *cos_zenith_angle, double *solar_irrad,
    double *albedo_dir, double *albedo_diff,
    int32_t *cloud_options, double *cloud_vertical_decorr, int32_t *rand_seed,
    double *cloud_frac, double *liq_frac, double *ice_frac,
    double *liq_mmr, double *ice_mmr, double *liq_dim, double *ice_dim,
    int32_t *l_band_fluxes,
    double *flux_up, double *flux_down, double *flux_direct, double *heating_rate,
    double *flux_up_clear, double *flux_down_clear, double *heating_rate_clear,
    double *flux_up_band, double *flux_down_band, double *flux_direct_band,
    int32_t *status, char *message, int32_t *message_len);
```

  `cloud_options` is `int32[5]`: `i_cloud_representation` (0 off, else
  SOCRATES's `ip_cloud_representation_combine_ice_water`), `i_overlap`
  (SOCRATES `ip_overlap_*` value), `i_inhom` (`ip_homogeneous` or
  `ip_mcica`), `i_st_water`, `i_st_ice`. Python exports the SOCRATES
  constants it needs as module constants (`CLOUD_OFF`,
  `CLOUD_COMBINE_ICE_WATER`, `OVERLAP_MAX_RANDOM`, `OVERLAP_RANDOM`,
  `OVERLAP_EXPONENTIAL_RANDOM`, `INHOM_HOMOGENEOUS`, `INHOM_MCICA`), values
  copied from `rad_pcf.F90`. McICA uses the data loaded into the same
  handle by `load_mcica` (Task 2); McICA requested for a handle without it →
  `status` nonzero.
- Shapes (C order; Fortran sees the reverse): layer fields
  `(n_layer, n_profile)`; level fields `(n_layer + 1, n_profile)`;
  `gas_mmr (n_gas_ids, n_layer, n_profile)`; `t_ground`,
  `cos_zenith_angle`, `solar_irrad`, `rand_seed` `(n_profile,)`;
  `surface_albedo`, `albedo_dir`, `albedo_diff` `(n_band, n_profile)`;
  band fluxes `(n_band, n_layer + 1, n_profile)` (shape `(0, 0, 0)` allowed
  when `l_band_fluxes == 0`); level 0 is the surface (`l_invert`).
- Produces (Python): `longwave(handle, *, p_layer, t_layer,
  p_level, t_level, mass, density, cp, gas_mmr, t_ground, surface_albedo,
  cloud_options, cloud_vertical_decorr, rand_seed, cloud_frac, liq_frac,
  ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, flux_up, flux_down,
  heating_rate, flux_up_clear, flux_down_clear, heating_rate_clear,
  flux_up_band=None, flux_down_band=None) -> None` and `shortwave(...)`
  with the SW arguments in the same style; heating rates in K s⁻¹.
  Argument checking, numba kernel and copy-back exactly as `_rrtmg_lw.py`
  (`_TABLE`, `run_kernel`, `keep_alive` for the message buffer).
- Binder sets the control flags in Global Constraints; leaves
  `diag%flux_*_band` unassociated when `l_band_fluxes == 0`; computes
  `layer_heat_capacity = mass * cp`.

- [ ] **Step 1: Write the failing KGO tests** in
  `fortran/tests/test_socrates.py`. A helper `runes_driver_column()`
  returns the 32-layer column of `test/runes_driver.f90` lines 36–112
  (copy the numbers into the test module as arrays; reverse to bottom-up),
  with `mass = Δp/9.80665`, `density = p/(287.026 T)`, `cp = 1005.0`, gases
  as constant profiles (CO₂ 6.0e-4, N₂O, CH₄, O₂ as in the driver), per-band
  albedo 0.06 (SW) and 0.0 (LW), `cos_zenith_angle = cos(45°)`,
  `solar_irrad = 1361`, clouds off.

```python
def test_shortwave_matches_known_good():
    down, up, heating = known_good("SW")          # parsed from fixtures copy of gfortran_8_1_0.txt
    ...call shortwave...
    assert_allclose(flux_down[::-1][1:, 0], down, rtol=1e-6)    # driver prints levels 1..32 top-down
    assert_allclose(heating_rate[::-1][:, 0] * 86400, heating, rtol=1e-6, atol=1e-8)

def test_longwave_matches_known_good():            # the "Supplying surface skin temperature" block

def test_rayleigh_is_on_for_shortwave():
    # same column, every gas zero, surface albedo 0: without Rayleigh the
    # upward flux is exactly 0; assert TOA upward SW > 10 W m-2

def test_two_handles_interleaved():                 # Review Focus 2
    # LW (ga9 LW handle) and SW (ga9 SW handle) results computed alone,
    # then in alternation three times: identical arrays each time

def test_band_fluxes_sum_to_broadband():
    # l_band_fluxes=1: flux_up_band.sum(axis=0) == flux_up to 1e-10 relative

def test_strided_and_readonly_inputs_give_same_numbers():
def test_float32_input_raises_typeerror_naming_float64():
```

- [ ] **Step 2: Run** → FAIL.

- [ ] **Step 3: Implement** the two entry points, prototypes, and Python
  wrappers. Copy the KGO file to `fortran/tests/fixtures/socrates/`
  (the wheel tests cannot see `_lib`).

- [ ] **Step 4: Write `fortran/tests/test_socrates_argument_order.py`** in
  the pattern of `test_argument_order.py`: recorders with the two
  prototypes, distinct scalar values compared by value, arrays by address,
  for `longwave` and `shortwave`.

- [ ] **Step 5: Run** both files and the full `fortran/tests` → PASS.

- [ ] **Step 6: Commit** `feat(socrates): longwave and shortwave calls through numba kernels`.

---

### Task 4: Clouds and McICA at the binder level; threads; speed

**Files:**
- Modify: `fortran/_lib/socrates/binder/socrates_c_binder.f90`,
  `fortran/climt_fortran/_socrates.py`, `fortran/tests/test_socrates.py`,
  `fortran/tests/benchmark_calls.py`, `fortran/tests/test_openmp.py`,
  `fortran/README.rst`

**Interfaces:**
- Consumes: Task 3's calls.
- Produces: `BARE_CALLS` gains `"socrates_lw"`, `"socrates_sw"`;
  OpenMP behaviour documented in `_socrates.py`'s docstring.

- [ ] **Step 1: Write the failing tests:**

```python
def test_cloud_off_ignores_cloud_arrays():
    # cloud_options[0]=CLOUD_OFF with nonzero cloud arrays == all-zero cloud arrays

def test_liquid_cloud_reduces_olr_and_increases_sw_up():
    # one layer near 850 hPa, cloud_frac 1, liq_mmr 2e-4 kg/kg (gridbox), liq_dim 1e-5 m

def test_cloud_effect_linear_in_fraction():
    # same in-cloud mmr (liq_mmr = frac * 2e-4), frac 0.25/0.5/1.0, max-random:
    # TOA LW CRE(0.5) / CRE(1.0) == 0.5 within 1e-6 (single cloudy layer)

def test_droplet_size_matters():
    # liq_dim 1e-5 vs 2e-5 m: SW TOA up differs by > 1 W m-2

def test_mcica_seeded_reproducible_and_sampling():
    # i_inhom=INHOM_MCICA, mcica handle from fixtures: same seeds → identical;
    # different seeds → different; mean over 50 seeds of TOA LW up within
    # 1 W m-2 of the homogeneous max-random result for cloud_frac 0.5

def test_mcica_without_data_raises():
```

- [ ] **Step 2: Run** → FAIL where the binder lacks cloud handling.

- [ ] **Step 3: Implement** cloud passing (`cloud_frac`, `liq_frac`,
  `ice_frac`, `liq_mmr`, `ice_mmr`, `liq_dim`, `ice_dim`, options,
  `cloud_vertical_decorr`, `rand_seed`, `mcica_data` from the handle).

- [ ] **Step 4: OpenMP audit.** List every explicit `SAVE`, module
  variable written during a RUNES call, and declaration-initialised local in
  the vendored sources; record the result in `VENDORED.md`. If RUNES is safe
  on disjoint column blocks, add an `!$omp parallel do` over blocks in the
  binder (block size: builder's choice, documented) and a test in
  `test_openmp.py` that 1 and 4 threads give identical fluxes on 64 columns;
  otherwise the call runs serially and the docstring says why.

- [ ] **Step 5: Speed gate.** Add `socrates_lw`/`socrates_sw` to
  `BARE_CALLS` with a bare cffi call; gate wrapper/bare ≤ 1.10 under
  `CLIMT_SPEED_GATES=1` (R15, R36).

- [ ] **Step 6: README.** `fortran/README.rst`: `_socrates` in the module
  list, SOCRATES BSD-3 (British Crown Copyright, Met Office) in Licences,
  a 2.0.0 change entry.

- [ ] **Step 7: Run** the full `fortran/tests` (and the speed gate once with
  `CLIMT_SPEED_GATES=1`) → PASS.

- [ ] **Step 8: Commit** `feat(socrates): clouds, McICA and thread control`.

---

### Task 5: Giri's numbers where his inputs were right

**Files:**
- Create: `fortran/tests/fixtures/socrates/giri_h2o_column.npz`,
  `scripts/experiments/socrates_record_giri_reference.py`
- Modify: `fortran/tests/test_socrates.py`

- [ ] **Step 1: Record the fixture** on Linux (or macOS with `gsed` in
  place of `sed`) from a checkout of `c7ab54d6` built with Giri's Makefile:
  the script builds his wrapper, runs LW and SW on a cloud-free 30-layer
  column whose only absorber is H₂O (every other gas zero), and saves
  inputs and outputs (fluxes, heating rates), plus his `t_level`, density
  (`p/(R_dry T)`), albedos and Rayleigh setting. The script states the
  commit and Makefile changes in its docstring.

- [ ] **Step 2: Write `test_matches_giri_h2o_only_column`**: feed the saved
  inputs through `longwave`/`shortwave` (ga9 files Giri used, `sp_lw_ga9`
  default in his component) and `assert_allclose(..., rtol=1e-6)` (his
  build used other optimisation flags and a per-column loop).

- [ ] **Step 3: Run** → PASS (if not, the difference is a finding: report
  it with the numbers before changing anything).

- [ ] **Step 4: Commit** `test(socrates): reproduce Giri's wrapper on an H2O-only column`.

---

### Task 6: Gas table, column conversions, profiles and initialisers

**Files:**
- Create: `climt/_components/socrates/_gases.py`,
  `climt/_components/socrates/_column.py`,
  `climt/_data/atmospheric_properties/trappist1e_hab2.toml`,
  `tests/test_socrates_column.py`
- Modify: `climt/_core/initialization.py`

**Interfaces:**
- Produces (`_gases.py`):
  `Gas` NamedTuple (`socrates_id: int`, `socrates_name: str`,
  `state_name: str`, `molar_mass: float` g mol⁻¹, `state_gas: bool`);
  `GASES: dict[int, Gas]` for every RUNES gas, ids and molar masses copied
  from `gas_list_pcf.F90` (`molar_weight`); state gases exactly H₂O
  (`specific_humidity`), CO₂, O₃, CH₄, N₂O, O₂, CFC-11, CFC-12, CFC-22
  (`mole_fraction_of_cfc22_in_air`, SOCRATES `hcfc22`), N₂, Ar; others
  `mole_fraction_of_<socrates_name>_in_air`, `state_gas=False`.
  `gas_mass_fractions(state_arrays: dict[str, ndarray], gas_ids:
  Sequence[int], trace_gases: Collection[str], q: ndarray, molar_mass_dry:
  float, num_gas_ids: int) -> ndarray (num_gas_ids, n_layer, n_profile)`:
  H₂O = `q`; others `x · M_i / M_dry · (1 − q)`; absent trace gases zero;
  raises `ValueError` naming the gas, the value and
  "load_atmospheric_properties" if any fraction exceeds 1.
- Produces (`_column.py`):
  `layer_mass(p_interface, g) -> ndarray` (`Δp/g`, positive);
  `moist_density(p, T, q, R_dry, R_vapour) -> ndarray`
  (`p / (R_dry T (1 + (R_v/R_dry − 1) q))`);
  `cloud_inputs(cloud_frac, lwp_in_cloud, iwp_in_cloud, r_liq_um,
  d_ice_um, mass) -> dict` with `liq_mmr = cf · lwp/mass`, `ice_mmr`
  likewise, `liq_frac = cf · lwp/(lwp + iwp)`, `ice_frac` likewise (0 where
  both 0), `liq_dim = r_liq_um · 1e-6`, `ice_dim` = the ice size SOCRATES
  type 8 expects, in m (builder: read the type-8 parametrisation in
  `radiance_core` and state the conversion from RRTMG's
  `cloud_ice_particle_size` in the docstring);
  `band_albedos(wavelength_short, wavelength_long, vis, nir) -> ndarray
  (n_band, n_profile)`: band centre `(short + long)/2` below 0.7e-6 m takes
  `vis`, else `nir`.
- Initialisers in `climt/_core/initialization.py`:
  `mole_fraction_of_nitrogen_in_air` 0.78084, `mole_fraction_of_argon_in_air`
  0.00934, dims and units as the other `mole_fraction_of_*` entries.
- `trappist1e_hab2.toml`: copy of `trappist1e.toml` with
  `molar_mass_of_dry_air = 44.01 g/mol`, `gas_constant_of_dry_air =
  188.92 J/kg/K`, `heat_capacity_of_dry_air_at_constant_pressure` from the
  THAI protocol (Fauchez et al. 2020) for the CO₂ cases — check the value in
  the paper and cite it in a comment.

- [ ] **Step 1: Write the failing tests** (`tests/test_socrates_column.py`):

```python
def test_co2_mass_fraction_on_earth():
    w = gas_mass_fractions({...co2: 4e-4...}, [2], (), q=0, molar_mass_dry=28.97, num_gas_ids=75)
    assert w[1] == approx(4e-4 * 44.01 / 28.97, rel=1e-4)   # index = id - 1

def test_water_is_specific_humidity_unchanged():
def test_moist_factor_applies_to_other_gases():           # q=0.01 scales CO2 by 0.99
def test_pure_co2_with_earth_molar_mass_raises():         # Review Focus 4: x=1, M_dry=28.97
def test_pure_co2_with_hab2_profile_is_one():             # load_atmospheric_properties("trappist1e_hab2")
def test_trace_gas_zero_unless_requested():
def test_layer_mass_and_density():                        # 1000→900 hPa: 1019.7 kg m-2; ρ(1e5 Pa, 288 K, q=0) = 1.2096
def test_cloud_inputs_gridbox_mean_and_metres():          # cf 0.5, lwp 0.1, mass 1000 → liq_mmr 5e-5; 10 µm → 1e-5 m
def test_cloud_fractions_split_by_phase():                # lwp=iwp → liq_frac=ice_frac=cf/2
def test_band_albedos_split_at_0p7_um():
def test_default_state_has_nitrogen_and_argon():
```

- [ ] **Step 2: Run** `conda run -n climt-dev env PYTHONPATH=$PWD pytest tests/test_socrates_column.py -v` → FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** → PASS; then `pytest tests/test_initialization*.py tests/test_atmospheric_properties*.py` → PASS (the new initialisers must not break existing defaults).
- [ ] **Step 5: Commit** `feat(socrates): gas table, unit conversions and column helpers`.

---

### Task 7: Spectral files and the two components

**Files:**
- Create: `climt/_data/socrates/` (ga9 LW/SW, `_k`, `mcica_data`),
  `climt/_components/socrates/{__init__,_spectral_files,_manifest,longwave,shortwave}.py`,
  `tests/test_socrates_components.py`, `tests/test_socrates_spectral_files.py`
- Modify: `climt/_components/__init__.py`, `climt/__init__.py`,
  `climt/_core/registry.py`, `climt/_core/column_model.py`, `pyproject.toml`

**Interfaces:**
- Consumes: `climt_fortran._socrates` (Tasks 2–4), `_gases`, `_column`
  (Task 6), `climt._core.fortran.load_extension("_socrates")`.
- Produces (`_spectral_files.py`): `resolve(name_or_path: str) -> Path`
  (absolute path as given; a name found in `climt/_data/socrates/`; a name
  in `_manifest.RELEASE_FILES` fetched into the cache);
  `cache_dir() -> Path`; `fetch(name: str) -> Path`. `_manifest.py`:
  `RELEASE_TAG = "socrates-spectra-v1"`, `RELEASE_URL` template,
  `RELEASE_FILES: dict[str, str]` name → SHA-256 of the decompressed file,
  `SETS: dict[str, tuple[str, ...]]` (a spectral file → itself, its `_k`,
  its McICA file if any). Download: `urllib.request`, xz via `lzma`, write
  to a temp file in the cache dir, verify SHA-256, `os.replace`. No network
  and no cache → `FileNotFoundError` naming the file, the cache dir and
  `CLIMT_SOCRATES_DATA_DIR`.
- Produces: `SocratesLongwave(spectral_file="sp_lw_ga9",
  mcica_file=None, cloud_overlap_method="maximum_random", mcica=False,
  seed=None, trace_gases=(), band_fluxes=False, **kwargs)` and
  `SocratesShortwave(spectral_file="sp_sw_ga9", ...same...)`.
  `cloud_overlap_method` ∈ {`clear_only`, `random`, `maximum_random`,
  `exponential_random`}; `mcica_file` defaults to the McICA file of the
  spectral file's set (ga9: `mcica_data`), required when `mcica=True`.
  Inputs: `air_pressure`, `air_pressure_on_interface_levels`,
  `air_temperature`, `surface_temperature`, `specific_humidity`, the state
  gases the file lists, `mole_fraction_of_<g>_in_air` for each requested
  trace gas, and (unless `clear_only`) RRTMG's five cloud fields; LW
  `surface_longwave_emissivity` (`num_longwave_bands`, `*`); SW RRTMG's four
  surface albedos, `zenith_angle`, `flux_adjustment_for_earth_sun_distance`,
  `grouped_parameters = {"stellar_irradiance": "_solar_const"}` as
  `RRTMGShortwave`. Interface temperature with `get_interface_values` as
  RRTMG. LW passes `surface_albedo = 1 − surface_longwave_emissivity`. Outputs: RRTMG's names for fluxes and the `air_temperature`
  tendency, plus `…_assuming_clear_sky` fluxes; band fluxes when asked.
  `__init__` loads the spectrum (and McICA) handles and frees them in
  `__del__`; LW calls `set_num_longwave_bands(n_band)`.
- Wiring: `FORTRAN_BACKED["SocratesLongwave"] =
  FORTRAN_BACKED["SocratesShortwave"] = "_socrates"`;
  `_rrtmg_openmp_modules` renamed `_openmp_modules` and includes
  `climt_fortran._socrates` (update its callers); package-data
  `"_data/socrates/*"`.

- [ ] **Step 1: Write the failing tests:**

```python
# tests/test_socrates_spectral_files.py
def test_resolve_packaged_name():                 # "sp_lw_ga9" → climt/_data/socrates/sp_lw_ga9
def test_fetch_verifies_and_caches(tmp_path, monkeypatch):
    # serve an xz file from tmp_path with a file:// RELEASE_URL; first call
    # downloads, second does not (patch urlopen to fail on second call)
def test_bad_checksum_rejected_and_not_cached():
def test_offline_error_names_cache_dir():

# tests/test_socrates_components.py   (skip without climt-fortran, as RRTMG tests do)
def test_default_state_runs_lw_and_sw():
def test_rrtmg_state_runs_socrates():             # Review Focus 3
    state = get_default_state([RRTMGLongwave(), RRTMGShortwave(), SocratesLongwave(), SocratesShortwave()])
def test_clear_only_ignores_clouds():             # Review Focus 5
    # clear_only with clouds in state == clear_only with cloud fields zeroed
def test_two_lw_components_different_files_coexist():
def test_mcica_seed_reproducible():
def test_heating_rate_units_k_per_s():            # tendency × 86400 of order 1 K/day
def test_build_column_model_accepts_socrates():
def test_list_components_marks_socrates_fortran_backed():
def test_wheel_package_data_includes_socrates(): # importlib.resources finds sp_lw_ga9
```

- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement** the files and wiring above.
- [ ] **Step 4: Run** the new tests, then the full climt suite → PASS.
- [ ] **Step 5: Commit** `feat(socrates): SocratesLongwave and SocratesShortwave components`.

---

### Task 8: Earth against RRTMG, clear and cloudy

**Files:**
- Create: `tests/test_socrates_vs_rrtmg.py`

**Interfaces:**
- Consumes: the components (Task 7), `RRTMGLongwave`/`RRTMGShortwave`.

- [ ] **Step 1: Write the tests** on the default mid-latitude column, RRTMG
  and SOCRATES on one state, `mcica=False`, same overlap:

```python
def test_clear_sky_olr_within_5():               # |OLR_S − OLR_R| < 5 W m-2
def test_clear_sky_absorbed_sw_within_5():
def test_clear_sky_heating_rates_close_in_troposphere():  # p > 200 hPa: |ΔQ| < 0.3 K/day
def test_co2_doubling_forcing_within_10_percent():
    # instantaneous net flux change at the level nearest 200 hPa, 280 → 560 ppm
def test_liquid_cloud_cre_close():               # low liquid layer: |ΔCRE| < 10% (LW and SW, TOA and surface)
def test_ice_cloud_cre_close():                  # high ice layer: < 15%
def test_mixed_phase_cre_documented():           # < 25%; docstring says why (phase split vs mixing)
def test_cre_scales_with_fraction_not_square():  # component level, fixed in-cloud path
def test_mcica_mean_matches_homogeneous():       # 50 seeds, TOA LW within 1 W m-2
```

  The tolerances are starting points. If one fails, record the measured
  difference in the test's docstring and report it before widening it.

- [ ] **Step 2: Run** → PASS (or report per the note above).
- [ ] **Step 3: Commit** `test(socrates): Earth comparison with RRTMG, clear and cloudy`.

---

### Task 9: Planet files, release manifest, and broadband CORK checks

**Files:**
- Create: `scripts/socrates_spectral_files/` (Giri's `trappist_1e/`
  generation inputs, without `.par`/`.cia`; `README.md` with provenance,
  including that the `dsa_mars` pair has no inputs in his commit),
  `scripts/socrates_spectral_files/package_release_assets.py`,
  `tests/test_socrates_vs_cork.py`
- Modify: `climt/_components/socrates/_manifest.py`

**Interfaces:**
- Consumes: Task 7's fetcher, CORK components and tables.
- Produces: `RELEASE_FILES`/`SETS` entries for `sp_lw_17_trappist1e`,
  `sp_sw_42_trappist1e`, `sp_lw_17_dsa_mars`, `sp_sw_42_dsa_mars_trappist1`
  (from local branch `pr211` at `3b96ef68`, **not** Giri's `c7ab54d6`) and
  `sp_lw_17_dsa_mars_so2`, `sp_sw_42_dsa_mars_sun_so2`,
  `mcica_data_mars_dsa` (SOCRATES `data/spectra/mars_dsa`; the McICA file
  renamed on upload, mapped in `SETS`), each with its `_k` file.
  - Why `3b96ef68`: it changes only block 4 of `sp_lw_17_trappist1e`, putting
    CO₂ first in bands 6–9 and 17. SOCRATES's default gas overlap
    (`k_eqv_scl`) treats the first gas in each band as the major absorber;
    Giri's H₂O-first order gave LW stratospheric heating of the wrong sign on
    dry or CO₂-rich columns.
  - Under the default, the reordered file matches exact random overlap to
    within 1.1 W/m² and 0.08 K/day.
  - Its `_k` file and the other three THAI files are byte-identical to
    `c7ab54d6`.
  - Details: `docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md`
    on branch `worktree-socrates-spectral`.
  - Say this in the README's provenance section.

- [ ] **Step 1: Write `package_release_assets.py`**: takes source paths,
  writes `<name>.xz` files to an output dir and prints the
  `RELEASE_FILES` dict (SHA-256 of the decompressed bytes). Run it; paste
  the dict into `_manifest.py`. Do not create or upload the release: that
  is Joy's step. Write the `gh release create socrates-spectra-v1 ...`
  command into the README for her.

- [ ] **Step 2: Write the tests** (skip when a set cannot be resolved;
  locally, place the decompressed files in the cache dir by hand):

```python
@pytest.mark.parametrize("case", ["trappist1e_hab1", "trappist1e_hab2", "mars"])
def test_broadband_against_cork(case):
    # CORK and SOCRATES on CORK's test atmosphere for the case, same star
    # and profile; record OLR, absorbed SW, column heating; assert within the
    # tolerance written in CASES[case] with its reason
def test_cork_sw_misses_flux_below_3250_cm():
    # SOCRATES TOA SW down summed over bands below 3250 cm-1 / total, for
    # the TRAPPIST-1 file: 0.10 < fraction < 0.18 (spec: about 14%)
```

  Run first with no tolerance asserted, write the measured differences into
  `CASES` with a one-line reason each, then assert. Report the numbers to
  Joy in the task report: they are findings about CORK.

- [ ] **Step 3: Run** → PASS (or SKIP where files are absent).
- [ ] **Step 4: Commit** `feat(socrates): planet spectral-file sets and broadband CORK checks`.

---

### Task 10: Documentation

**Files:**
- Modify: `docs/` component reference (where RRTMG components are listed),
  `HISTORY.rst`

- [ ] **Step 1:** Add the two components to the component reference with
  the units and cloud conventions (gridbox-mean vs in-cloud, µm vs m handled
  internally), the gas policy (`trace_gases`), the release-asset cache, and
  SOCRATES's fixed air molar mass. Credit Giridharan Sankar's original
  wrapper (commits `1a26803f`, `f4675149`, `c7ab54d6`).
- [ ] **Step 2:** `HISTORY.rst` entry.
- [ ] **Step 3: Run** the docs build used by the repo (if it is part of CI)
  and the full climt and climt-fortran suites → PASS.
- [ ] **Step 4: Commit** `docs(socrates): component reference and history`.
