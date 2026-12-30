# Review: SOCRATES in climt-fortran design

Reviewed spec: `docs/superpowers/specs/2026-12-13-socrates-cffi-design.md` (commit `e0eff254`).
Verified against SOCRATES 25.11 sources in commit `c7ab54d6` and the current `develop` (`22be97ef`) implementation of `climt` and `climt-fortran`.

## Overall assessment

The architecture is sound: vendoring the unmodified RUNES subset (`radiance_core`, `interface_core`, `modules_core`) with only `ereport_mod` replaced, wrapping all-column RUNES calls behind a clean `bind(c)` binder in the RRTMG pattern, hosting the large THAI/Mars `_k` files as GitHub release assets, and phasing into core Fortran → climt components/McICA/broadband checks → band-by-band CORK tables is the right split.

However, checking the design against the actual SOCRATES 25.11 Fortran source and `climt`'s RRTMG/CORK/ColumnModel code turned up **five blockers** (physics bugs, memory corruption on reload, and API contradictions) and **several concrete integration gaps** that should be resolved in the spec before planning/implementation.

---

## Blockers (fix in the design before building)

### 1. Missing `density` in the binder breaks continuum and CIA absorption

- **Spec (lines 162–163):** lists only `g` and `cp` (*"layer mass `Δp/g` and heat capacity computed in the binder; no globals module"*) and omits layer density (`atm%density`).
- **In SOCRATES:** `radiance_calc.F90` (lines 913, 931, 1495, 1537) and `rescale_continuum.F90` directly multiply every water-vapour continuum and generalised CIA absorption coefficient by `atm%density(l, i)` (e.g., `k_esft_cont_layer(l,i,k,i_cont_band) * atm%density(l,i) * gas_1 * gas_2`). `socrates_set_atm.F90` (line 250) only populates `atm%density` if `density` is passed to `runes`; otherwise it stays unallocated/uninitialized.
- **Impact:** H₂O continuum on Earth and CO₂–CO₂ / N₂–N₂ CIA on Mars and TRAPPIST-1e will either read garbage memory or be zeroed out.
- **Fix:** pass `density(n_profile, n_layer)` (kg m⁻³) from Python into the binder (preferred over passing scalar `R`, since moist or variable-composition atmospheres have layer-varying mean molar mass / virtual temperature).

### 2. Reloading into SOCRATES's global `'lw'` / `'sw'` slots via `set_spectrum` corrupts memory and clobbers concurrent instances

- **Spec (lines 148–152, 178–179):** `socrates_read_spectrum` loads into SOCRATES's module store under `'lw'` or `'sw'` (*"replacing any earlier one"*) via `set_spectrum`.
- **In SOCRATES:**
  1. `socrates_set_spectrum.F90` (`set_spectrum`, lines 111–137) reuses the slot matching `spectrum_name` and calls `read_spectrum(spectral_file, spec)` **without calling `deallocate_spectrum(spec)`**. `def_spectrum.F90` (`allocate_spectrum`, lines 492–522) guards every allocation with `IF (.NOT. ALLOCATED(...))`, so replacing a smaller spectral file with a larger one (e.g., `ga7` 9 bands → `trappist1e` 17 bands) leaves arrays undersized and corrupts heap memory. The same applies to `set_mcica` / `mcica_data_array`.
  2. `set_spectrum` calls `compress_spectrum`, which **strips all gases** unless `l_all_gases = .true.` is explicitly passed (`socrates_set_spectrum.F90`, lines 186–270: `l_retain_all` defaults to `.false.`).
  3. Two fixed global `'lw'` / `'sw'` slots mean instantiating two `SocratesLongwave` objects with different spectral files (e.g., comparing `ga7` vs `ga9`, or Earth vs Mars in one test/session) silently overwrites the first instance's spectrum.
- **Fix:** bypass `spectrum_array` / `mcica_data_array` altogether — `runes()` accepts `spectrum = ...` and `mcica_data = ...` directly as derived-type arguments. Have the binder manage an indexed table of `(StrSpecData, StrMcica)` entries returning an integer handle (`spec_id`), always passing `l_all_gases = .true.` and calling `deallocate_spectrum` / `deallocate_mcica` when freeing or reloading a handle.

### 3. Three cloud-input mismatches between RRTMG/climt and SOCRATES

1. **Effective dimension units (`micrometer` vs `m`) — a third unit bug in Giri's code missed by the spec:**
   - Every spectral file (`ga7`, `ga9`, `mars_dsa`, THAI) defines Block 10/12 validity ranges in **meters** (`1.5e-6` to `5.0e-5 m` for liquid, `7e-6` to `3.2e-4 m` for ice).
   - Climt/RRTMG state quantities (`cloud_water_droplet_radius`, `cloud_ice_particle_size`) are in **micrometers**. Giri declared `micrometer` in `utils.py` and never converted to meters, so `socrates_set_cld_dim.F90` silently clamped every cloud to `parm_max_dim`.
   - The component must convert `μm → m` (`* 1e-6`), and verify/document how RRTMG's `cloud_ice_particle_size` (effective radius for Ebert-Curry / Key vs `dge` for Fu) maps to SOCRATES ice type 8 (scheme 12).
2. **In-cloud water path (RRTMG) vs gridbox-mean MMR (SOCRATES):**
   - In RRTMG (`rrtmg_sw_rad.nomcica.f90` lines 1004–1006; `rrtmg_lw_cldprop.f90` line 267), `mass_content_of_cloud_liquid_water_in_atmosphere_layer` and `mass_content_of_cloud_ice_in_atmosphere_layer` are **in-cloud** water paths (not divided by `cloud_frac`).
   - In SOCRATES (`socrates_set_cld.F90` lines 66, 783–787), `liq_mmr` and `ice_mmr` are **gridbox-mean** mass mixing ratios, which SOCRATES divides by `frac_cloud` internally to obtain in-cloud MMR.
   - Dividing `LWP / layer_mass` alone (spec lines 214–215) omits the `cloud_frac` factor and causes SOCRATES to divide by `cloud_frac` a second time (inflating in-cloud water by `1 / cloud_frac`). To match RRTMG's convention, the conversion must be `mmr_gridbox = cloud_frac * (LWP_incloud / layer_mass)` (and the verification test description on lines 286–288 should explicitly state this convention: at fixed in-cloud LWP, optical depth stays constant and CRE scales linearly with `cloud_frac`).
3. **`liq_frac` / `ice_frac` required by `ip_cloud_representation_combine_ice_water`:**
   - Spec line 173 specifies `ip_cloud_representation_combine_ice_water` while lines 166–167 pass only a single `cloud_frac`.
   - `socrates_set_cld.F90` (lines 483–515) raises a **fatal error** (`'Liquid and ice cloud fractions not provided.'`) for `ip_cloud_combine_ice_water` unless `liq_frac` and `ice_frac` are also passed to `runes` (Giri derived them as `liq_mmr / (liq_mmr + ice_mmr)`).
   - Also note the physics difference: `combine_ice_water` partitions a mixed-phase layer into separate non-overlapping pure-liquid and pure-ice sub-columns, whereas RRTMG mixes liquid and ice homogeneously within one cloudy fraction (SOCRATES's `ip_cloud_homogen` / `ip_cloud_combine_homogen` in `rad_pcf`, though not re-exported by `socrates_runes`). The spec should state whether the binder derives `liq_frac`/`ice_frac` for `combine_ice_water` or uses homogeneous mixed-phase clouds.

### 4. Gas unit conversion breaks on CO₂-dominated planets and misstates H₂O convention

- **Spec (lines 211–214):** *"converts mole fractions to mass mixing ratios with each gas's molar mass and the dry-air molar mass from sympl constants, and specific humidity to the water mass mixing ratio RUNES expects."*
- **Three issues:**
  1. **Water vapour:** with SOCRATES's default `control%l_mixing_ratio = .FALSE.` (`def_control.F90` line 339; `inter_pt_lookup.F90` line 213; `rescale_continuum.F90` line 162), RUNES expects **specific mass fractions** (`kg gas / kg moist air`), and `mass`/`density` are total moist-air values. `specific_humidity` (`q`) is therefore passed **unchanged** (do not convert to dry mixing ratio `q / (1 - q)` unless `l_mixing_ratio = .TRUE.` and `mass`/`density` are also dry-air).
  2. **Non-Earth bulk composition:** `climt/_data/atmospheric_properties/trappist1e.toml` sets `molar_mass_of_dry_air = 28.970 g/mol` (Hab1 N₂-dominated), and there is no separate Hab2 `.toml` profile. Applying `w_i = x_i * M_i / M_dry` on a 100% CO₂ atmosphere (TRAPPIST-1e Hab2) with Earth's `M_dry` gives `w_co2 = 44.01 / 28.97 = 1.52 > 1`! Even on moist Earth, wet vs dry mole fraction needs `(1 - q)` consistency. Specify explicitly how `M_air` is obtained (e.g., from `molar_mass_of_dry_air` with validation that `w_i <= 1` and a Hab2 profile or `M_mix` computation from major gases when present).
  3. **Known SOCRATES limitation to note for Phase 2/3:** SOCRATES hardcodes `mol_weight_air = 0.028966 kg/mol` in `rad_ccf.F90`, which enters `inter_pt_lookup.F90` (self-broadening gas fraction) and `rescale_continuum.F90` (H₂O foreign continuum). Worth flagging up front so any small Hab2/Mars self-broadening residual against CORK is understood rather than debugged as a wrapper bug.

### 5. Contradiction in dynamic gas `input_properties` and Earth/Mars compatibility

- **Spec (lines 210–211):** *"Gas input properties are built from the spectral file's gas list, so a component asks only for the gases its file absorbs with."*
- **Spec (lines 240–241):** *"These include SO₂ as an absorber; the component supplies zero SO₂ by default."*
- **Conflict & impact:** `sympl.TendencyComponent` strictly requires **every** key in `input_properties` to be present in `state`. Checking the actual Block 0 absorber lists:
  - `sp_lw_ga7` has 12 absorbers: `h2o`, `co2`, `o3`, `n2o`, `ch4`, **`so2`**, `cfc11`, `cfc12`, **`cfc113`**, `hcfc22`, **`hfc134a`**, **`ocs`**.
  - `sp_sw_ga7` has 8 absorbers: `h2o`, `co2`, `o3`, `n2o`, `ch4`, `o2`, **`so2`**, **`ocs`**.
  - `sp_sw_42_dsa_mars_sun_so2` and `sp_sw_42_dsa_mars_trappist1` have `h2o`, `co2`, **`n2`**, **`ar`** (used by per-gas Rayleigh scattering in Block 3!), and (for Mars) **`so2`**.
  - In `climt/_core/initialization.py` and `RRTMGLongwave`, CFC-22 is named `mole_fraction_of_cfc22_in_air` (not `hcfc22` as Giri wrote), and `so2`, `ocs`, `cfc113`, `hfc134a`, `ar` have **no** default initializers.
  - If all file absorbers are put into `input_properties`, `SocratesLongwave()` cannot run on an Earth state created for `RRTMGLongwave()` (violating Goal 1: the radiation ladder), and `get_default_state([SocratesLongwave()])` will fail; conversely, if a gas is omitted from `input_properties`, `sympl` won't pass it through to `array_call` unless it is explicitly opted in (e.g., via a constructor argument like `optional_gases` / `trace_gases` or `climt` default initializers).
- **Fix:** decide and document the gas-input policy explicitly:
  - Align CFC-22 to `mole_fraction_of_cfc22_in_air`.
  - Distinguish core state gases (required in `input_properties` when in the spectrum, and registered in `climt/_core/initialization.py` where needed — notably `argon` for Mars/THAI SW Rayleigh scattering!) from minor trace gases (`so2`, `ocs`, `cfc113`, `hfc134a`, etc.) that default to zero unless opted in via constructor kwargs.
  - Guard against `IP_air = 38` in `gas_list_pcf` if any future spectral file lists it (it is not a `runes` gas argument).

---

## Important design gaps and subtle traps

### 6. `runes` control flags: `l_rayleigh` defaults to `.FALSE.`, `l_aerosol` defaults to `.TRUE.`

In `def_control.F90` (lines 43, 55) and `socrates_set_control.F90` (lines 242–246):
- `l_rayleigh` is **not** defaulted to `.TRUE.` by `set_control` — omitting it silently disables Rayleigh scattering in SW (a major SW error on Earth, Mars, and TRAPPIST-1e). The binder must explicitly pass `l_rayleigh = .true.` for SW and `.false.` for LW.
- `l_aerosol` **is** defaulted to `.TRUE.` by `set_control` — since aerosols are a non-goal, the binder should explicitly pass `l_aerosol = .false.`.

### 7. Surface boundary conditions (LW emissivity and SW 4-albedo mapping) are underspecified

- **LW:** `RRTMGLongwave` and `CorkLongwaveRadiation` take `surface_longwave_emissivity` with dims `("num_longwave_bands", "*")` and call `climt._core.initialization.set_num_longwave_bands(n_band)` in `__init__` so `get_default_state()` sizes it properly. The spec should state whether `SocratesLongwave` takes band-resolved `surface_longwave_emissivity` (converting to `albedo_diff = 1 - emissivity`, `l_grey_albedo = .false.`) or a scalar/2D surface emissivity.
- **SW:** `RRTMGShortwave` takes four 2D surface albedos (`direct`/`diffuse` × `shortwave` VIS / `near_infrared` NIR) plus `flux_adjustment_for_earth_sun_distance` and `solar_constant`. The spec should specify how VIS and NIR albedos map onto SOCRATES's `n_band` SW bands (`albedo_dir(n_profile, n_band)`, `albedo_diff(n_profile, n_band)`) — e.g., weighting each band by `weight_blue` (which SOCRATES already computes in `set_spectrum` at `0.69 μm`!) or band wavelength edges against `0.7 μm`.

### 8. OpenMP thread safety: implicit `SAVE` variables in SOCRATES & `ereport_mod`

- Several `interface_core` routines declare `integer :: ierr = i_normal` (`socrates_set_control.F90`, `socrates_set_cld.F90`, `socrates_set_cld_dim.F90`, `socrates_set_cld_mcica.F90`, `socrates_cloud_abs_diag.F90`, `socrates_cloud_ext_diag.F90`, `socrates_cloud_level_diag.F90`). In Fortran, initialization on a declaration line confers an **implicit `SAVE` attribute** (static shared storage, unaffected by `-frecursive`).
- Implications:
  1. When auditing OpenMP safety, check both explicit `SAVE` and declaration-initialized locals across `radiance_core` and `interface_core`.
  2. `host/ereport_mod.F90`'s module error state must be protected (e.g., `!$omp critical`) if OpenMP is enabled.
  3. Notice upstream `ereport_mod` resets `ErrorStatus = 0` before returning (`ereport_mod.F90` line 50). If our `host/ereport_mod.F90` does *not* reset `ErrorStatus = 0`, an implicit-`SAVE` `ierr` stays permanently nonzero on subsequent calls. Resetting `ErrorStatus = 0` avoids that poisoning, while recording the first fatal error in `ereport_mod` module state; also decide whether warnings (`ErrorStatus < 0`) are silenced or captured rather than printed to stdout (`unit_warn = 6`).

### 9. Missing `climt` / `climt-fortran` wiring and packaging points

The spec should note these existing touchpoints so none are missed in the plan:
- **`climt/_core/column_model.py` (`_rrtmg_openmp_modules`, lines 168–175):** currently hardcodes `("climt_fortran._rrtmg_lw", "climt_fortran._rrtmg_sw")`. Extend it to include `"climt_fortran._socrates"` so `ColumnModel.run(threads=...)` controls SOCRATES threads as well.
- **`climt/_core/registry.py` (`FORTRAN_BACKED`, lines 12–16):** add `"SocratesLongwave": "_socrates"` and `"SocratesShortwave": "_socrates"` so `climt.list_components()` accurately marks them unavailable without `climt-fortran`.
- **`climt/_core/compile.py` & `Scenarios`:** confirm `build_column_model` compatibility with `SocratesLongwave`/`SocratesShortwave`, including dynamic `@property` `input_properties`, opt-in band-flux diagnostics (which introduce a `num_longwave_bands`/`num_shortwave_bands` dim not present in `state`), and `grouped_parameters = {"stellar_irradiance": ...}` on `SocratesShortwave` (matching `RRTMGShortwave`).
- **`pyproject.toml` (`[tool.setuptools.package-data]`, lines 48–59):** `include-package-data = false` is set, so `"_data/socrates/*"` (and any subdirs) must be added explicitly or `ga7` spectral files will be omitted from `climt` wheels.
- **`fortran/setup.py` & `fortran/tests/` & `cibuildwheel`:** add `"_cffi_build.py:socrates_ffi"` to `cffi_modules`, update `EXPECTED` in `fortran/tests/test_climt_fortran.py`, and add `socrates` to `fortran/_lib/Makefile`'s `clean` target. Crucially, `.github/workflows/release_climt_fortran.yml` runs `pytest fortran/tests` inside `cibuildwheel` **without `climt` installed**, so `fortran/tests/` must carry its own tiny test spectral fixture (or not depend on `climt/_data/socrates/`).

---

## Minor / implementation-detail notes

- **256-char path truncation in `read_spectrum.F90`:** `CHARACTER (LEN=256) :: spectral_k` (line 62) truncates `trim(file_spectral)//'_k'` if `len(path) > 254`. Validate `len(path_bytes) <= 254` in `_socrates.py` with a clear `ValueError` so long cache or worktree paths don't silently fail to locate `_k`.
- **McICA seed API:** `socrates_set_cld_mcica.F90` takes `rand_seed(n_profile)` (per-profile array, not scalar). Also note `RRTMGLongwave`/`RRTMGShortwave` don't currently take a `seed` constructor argument (they draw from `np.random.randint` on each call) — making `seed=None` (random per call, or deterministic when an int is given) keeps RRTMG compatibility while making the McICA verification tests reproducible.
- **Spectral-file downloader hygiene:** write to a temporary file in the cache directory and `os.replace` atomically (prevents half-written files on interrupted downloads or parallel `pytest` workers); ensure `<name>`, `<name>_k`, and `mcica_data` decompress into the same directory (SOCRATES looks for `<path>_k` next to `<path>`); name the cache env var (e.g., `CLIMT_SOCRATES_DATA_DIR`) and default cache path (`XDG_CACHE_HOME` / `~/.cache/climt/socrates`).
- **Band-flux diagnostics:** `socrates_def_diag.F90` already provides `flux_up_band`, `flux_down_band`, `flux_direct_band`, and clear-sky equivalents (confirming no patch to `socrates_runes.F90` is needed). Make sure the binder leaves `diag%flux_*_band` unassociated (`null()`) unless the flag is set so SOCRATES skips band-diagnostic allocation and work in normal runs. Consider also exposing `flux_direct` / `flux_direct_band` for SW if useful for CORK comparisons.
- **Giri H₂O-only verification fixture (lines 269–273):** remember that `sp_lw_ga7` / `sp_sw_ga7` also have Rayleigh scattering (`l_rayleigh = .true.`) and H₂O continuum (which uses `atm%density`, where Giri used `p / (R_dry * T)`), plus `T_level` from `get_interface_values` — make sure the fixture comparison matches those exact inputs (and `albedo_lw`/`albedo_sw`) so round-off agreement is genuinely achievable.
