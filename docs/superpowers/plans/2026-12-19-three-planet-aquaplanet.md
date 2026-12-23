# Three-planet aquaplanet suite Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One example driver that runs Earth, Titan and TRAPPIST-1e aquaplanets as a single column or as a T24 GCM from the same component list, plus the figure that sets the two side by side.

**Architecture:** `examples/aquaplanet/planets.py` holds a table of per-planet settings and the builders (`make_physics`, `make_surface`, `make_state`, `set_instellation`). The physics list contains only TendencyComponents, so the GCM passes it to `GFSDynamicalCore` and the column to `AdamsBashforth`: that one line is the difference between the modes. The slab (`CodronOcean`, transports off) is stepped by `CoupledSurface` after each step in both modes, as in `examples/simcloud_test/amip_runs.py`.

**Tech Stack:** climt (SOCRATES; CORK as a switch in Task 9, EmanuelConvectionPython, HuangCondensation, SimCloud, StableBoundaryLayer, CodronOcean, CoupledSurface), sympl, gfs_dynamical_core ≥ 0.3.2, xarray, matplotlib.

**Spec:** `docs/superpowers/specs/2026-12-19-three-planet-aquaplanet-design.md`

## Global Constraints

- Branch `feature/aquaplanet-suite`, worktree `.worktrees/aquaplanet-suite`. Nothing is pushed.
- Environment: `conda run -n climt-dev`, with `PYTHONPATH=$PWD` (worktree).
- Never run `tests/test_hd209458b_reproduction.py`; pass `--ignore=tests/test_hd209458b_reproduction.py` to every full-suite run.
- gfs_dynamical_core ≥ 0.3.2. v0.3.1 stepped gravity waves explicitly (`explicit = .true.`); the climt-dev copy at `~/github/gfs_dynamical_core` has been rebuilt with the fix.
- GCM grid: T24 = `get_grid(nx=80, ny=40, nz=25)` (GFS truncation is nlon/3 − 2).
- The component list is the same for every planet (types and order). Per planet, only the profile, spectral files, gas amounts, insolation geometry, slab liquid and initial state differ.
- The column and the GCM of a planet use the same time step, initial profile and simulated length.
- Slab: `CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False, minimum_temperature=<floor>)`, no sea ice. Floor 271.35 K for sea water (Earth, TRAPPIST-1e); Titan's `freezing_point_of_condensible`, 80 K.
- Clouds: `SimCloud(use_omega=False)` on all three planets, `qcl_val` at its default. Titan's SOCRATES runs `cloud_overlap_method="clear_only"` (no cloud optics in the DSA files); Earth and TRAPPIST-1e use `"maximum_random"`.
- Every gas amount comes from `get_default_state`, which reads it from the active profile's `[composition]` section (dry-air mole fractions); unlisted gases keep climt's defaults. No example code assigns a `mole_fraction_of_*` field, except Titan's radiation methane, set from the tracer each step.
- Titan: SOCRATES 25.11 files `sp_sw_14_dsa_titan_sun`, `sp_lw_10_dsa_titan` (with their `_k` files) from `$TITAN_SOCRATES_DIR`, default `~/github/other_libs/socrates_2511/examples/titan`; `titan.toml` composition N2 0.999, H2 0.001, and dry air N2 + H2 (molar mass 27.99 g/mol, R_d = 8314.462618/27.99 = 297.05 J/kg/K); radiation methane from the tracer, x = q / ((1 − q) M_CH4/M_dry).
- TRAPPIST-1e (THAI Hab1, Fauchez et al. 2020, Table 1): S = 900 W m⁻², p_s = 1e5 Pa, `trappist1e.toml` composition N2 0.9996, CO2 400e-6, O2 0; ocean albedo 0.06, files `sp_sw_42_trappist1e`, `sp_lw_17_trappist1e`, synchronous rotation from `trappist1e.toml`.
- Earth: S = 1361 W m⁻², climt's default gases (CO2 330e-6), GA9 files (`sp_sw_ga9`, `sp_lw_ga9`), ocean albedo 0.06.
- Titan: S = 14.9 W m⁻², p_s = 1.467e5 Pa, surface albedo 0.15.
- Instellation with one `stellar_irradiance` S per planet in both modes. GCM, Earth and Titan: zenith = |latitude|, `flux_adjustment_for_earth_sun_distance` = 1/π (diurnal-mean equinox, global mean S/4). GCM, TRAPPIST-1e: cos(zenith) = cos(lat)·cos(lon − 180°), factor 1. Column, all three: zenith 60°, factor 0.5 (S/4).
- Experiment outputs go to `--out` (default `debug_data/aquaplanet/` at the repo root), never into `examples/`.

## Review Focus

- **TRAPPIST-1e's night side:** columns with zenith > 90° must get zero shortwave heating, not negative heating. Test in Task 4.
- **A time step that does not divide the day, the radiation interval (1 h) or the ocean interval (1 h):** the driver must refuse it before building anything, not drift. Test in Task 5.
- **Titan's spectral files missing:** a clear error naming `TITAN_SOCRATES_DIR` and the path tried, raised before any component is built. Test in Task 4.
- **Building two planets in one process** (as the tests and the figure do): planet constants must not leak. Building Titan, then Earth, must give Earth's molar mass (28.97 g/mol) and R_d (287 J/kg/K). Test in Task 4.
- **The floor's heat:** `ocean_freezing_floor_heat_flux` is written in both modes for every planet (zero on Titan), so the figure can show the energy the floor adds. Test in Task 5.

---

### Task 1: Merge the condensible branch into the suite branch

**Files:**
- Modify (conflicts): `HISTORY.rst`, `references.bib`, `climt/_components/simcloud/component.py`

**Interfaces:**
- Produces: a branch with both the slab stack (`CoupledSurface`, `CodronOcean`, sea ice, constants registry 48d1a8cb) and the condensible work (fafdfc95, q_s cap 17c43fd3, SOCRATES trace-gas defaults b2bd3017, `scripts/experiments/titan_gcm_lowres.py`, `docs/user-guide/debugging_blowups.qmd`).

- [ ] **Step 1: Merge**

Run: `git merge --no-ff fix/emanuel-condensible-threshold`
Expected: conflicts in exactly the three files above (checked with `git merge-tree` on 19 Dec).

- [ ] **Step 2: Resolve**

`simcloud/component.py`: keep both import blocks (`jax_support` from this branch, the `condensibles` imports and `_rk_es_and_dlnes_dT_np` from the other). `HISTORY.rst`, `references.bib`: keep both sides' entries, no duplicates.

- [ ] **Step 3: Clean Fortran rebuild and full suite**

Run: `conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`
Expected: no failure that is not on either parent. Record pass/fail counts of both parents and the merge in the commit message.

- [ ] **Step 4: Check that SimCloud's JAX path follows the condensible or refuses it**

Add to `tests/test_condensible_components.py`:

```python
def test_simcloud_jax_follows_or_refuses_methane(titan):
    # NumPy and JAX SimCloud agree on a Titan column (rtol 1e-8),
    # or the JAX path raises NotImplementedError naming the condensible.
```

Use the module's existing Titan fixture. If they disagree, make JAX refuse non-water (the pattern of the legacy Emanuel in fafdfc95); NumPy is what the suite uses.

- [ ] **Step 5: Commit** (merge commit, then the test commit)

- [ ] **Step 6: Merge the boundary layer and the condensation change** (Joy, 20 Dec)

Run `git merge --no-ff feature/stable-boundary-layer`, then `git merge --no-ff refactor/huang-everywhere`. The first brings `StableBoundaryLayer` (Louis 1979, Shijil Amin's scheme). The simple boundary layer decouples from the surface in very cold, stable air, which matters for every TRAPPIST-1e run. The second makes every example and the tour condense with `HuangCondensation`, which has mixed-phase saturation, instead of the liquid-only `GridScaleCondensation`. Do this step once `refactor/huang-everywhere` is complete (see its plan, `docs/superpowers/plans/2026-12-20-huang-condensation-everywhere.md`). Resolve `HISTORY.rst`, `references.bib`, `AUTHORS.rst` and `docs/_quarto.yml` by keeping both sides. Rerun the full suite as in Step 3.

---

### Task 2: The surface follows methane

**Files:**
- Modify (only if a test fails): `climt/_core/surface_fluxes.py`, `climt/_components/surfaces.py`, `climt/_components/codron_ocean/kernels.py`
- Test: `tests/test_condensible_components.py`

**Interfaces:**
- Produces: `CoupledSurface` with a `CodronOcean(sea_water_density=451.0, sea_water_heat_capacity=3469.0, minimum_temperature=80.0)` works under the Titan profile: bulk latent heat and evaporation are methane's.

- [ ] **Step 1: Write the failing tests**

```python
def test_bulk_latent_heat_flux_is_methanes_under_titan(titan):
    # bulk_fluxes(latent_heat=None) over a 92 K surface at 1467 hPa:
    # latent_heat_flux / (evaporation_rate * 451.0) == pytest.approx(_lv(92.0, cond), rel=2e-2)

def test_coupled_surface_humidity_is_methane_saturation(titan):
    # one CoupledSurface call on a 1x1 sea column at 92 K, 1467 hPa:
    # surface_specific_humidity == pytest.approx(compute_qs(92 K, 1467 hPa, cond, R_d), rel=1e-6)

def test_methane_slab_steps_with_methane_heat_capacity(titan):
    # 1 W m^-2 net into a 50 m methane slab for 1 day warms it by
    # 86400 / (451.0 * 3469.0 * 50) K (rel 1e-6); no floor heat above 80 K
```

- [ ] **Step 2: Run, note which fail**

Run: `conda run -n climt-dev python -m pytest -q tests/test_condensible_components.py -k "titan and (bulk or coupled or slab)"`

- [ ] **Step 3: Fix what fails**

Follow fafdfc95: water keeps its formula and constants bit-identically; another condensible uses `get_condensible_constants()` (its L(T), liquid density). Do not rename the public `evaporation_rate` field; its docstring says "of liquid condensate".

- [ ] **Step 4: Run the tests and the Earth surface tests**

Run: `conda run -n climt-dev python -m pytest -q tests/test_condensible_components.py tests/test_coupled_surface.py tests/test_surface_fluxes.py`
Expected: PASS.

- [ ] **Step 5: Commit**

---

### Task 3: Gas amounts from the active profile

Gas amounts are quantities, so they live in climt's quantity registry (`default_values`), not in sympl's constants (Monteiro et al. 2018, Fig. 5). No `mole_fraction_of_*` name is ever passed to `set_constant`.

**Files:**
- Modify: `climt/_core/atmospheric_properties.py` (read `[composition]`, push and pop it), `climt/_core/initialization.py` (gas defaults consult the active composition; SOCRATES trace-gas fallback), `climt/_data/atmospheric_properties/titan.toml`, `climt/_data/atmospheric_properties/trappist1e.toml`
- Test: `tests/test_atmospheric_properties.py`, `tests/test_socrates_components.py`

**Interfaces:**
- Produces: after `load_atmospheric_properties(name)`, `get_default_state` gives every `mole_fraction_of_*_in_air` field the profile's `[composition]` value, else its `default_values` entry (or zero for a SOCRATES trace gas); `reset_atmospheric_properties()` restores the previous composition.
  - `[composition]` holds plain numbers (dry-air mole fractions, dimensionless), not `{value, units}` tables, and `_parse_toml_from_dict` skips the section, so none of it becomes a sympl constant.
  - `atmospheric_properties` keeps a `_composition_stack` parallel to `_snapshot_stack`; `load_atmospheric_properties` pushes the profile's composition, `reset_atmospheric_properties` pops it. `active_composition() -> dict[str, float]` returns the top (empty with no profile loaded).
  - The loader refuses (`ValueError` naming the key and the profile) any `[composition]` key that is neither a `default_values` gas nor a SOCRATES trace-gas `state_name`. So a second name for a gas already in the registry cannot be introduced through a profile.
  - `get_init_diagnostic` returns `active_composition().get(name, <registry default>)` for gas names, including the SOCRATES trace-gas fallback (from b2bd3017, merged in Task 1).
  - `titan.toml`: `[composition]` with `mole_fraction_of_nitrogen_in_air = 0.999`, `mole_fraction_of_hydrogen_in_air = 1.0e-3`; `[bulk_atmosphere]` `molar_mass_of_dry_air = 27.99` g/mol, `gas_constant_of_dry_air = 297.05` J/kg/K, comment: methane is the condensible, not part of dry air.
  - `trappist1e.toml`: `[composition]` with `mole_fraction_of_nitrogen_in_air = 0.9996`, `mole_fraction_of_carbon_dioxide_in_air = 4.0e-4`, `mole_fraction_of_oxygen_in_air = 0.0` (THAI Hab1).

- [ ] **Step 1: Write the failing tests**

```python
def test_default_state_gases_follow_the_profile():
    load_atmospheric_properties("trappist1e")
    state = get_default_state([SocratesLongwave(spectral_file="sp_lw_17_trappist1e")])
    assert np.all(state["mole_fraction_of_carbon_dioxide_in_air"].values == 4.0e-4)
    assert np.all(state["mole_fraction_of_oxygen_in_air"].values == 0.0)
    reset_atmospheric_properties()

def test_reset_restores_gas_defaults():
    load_atmospheric_properties("titan"); reset_atmospheric_properties()
    state = get_default_state([SocratesLongwave(spectral_file="sp_lw_ga9")])
    assert np.all(state["mole_fraction_of_nitrogen_in_air"].values == 0.78084)
    assert active_composition() == {}

def test_composition_is_not_a_sympl_constant():
    load_atmospheric_properties("titan")
    with pytest.raises((KeyError, ValueError)):
        get_constant("mole_fraction_of_hydrogen_in_air", "dimensionless")
    reset_atmospheric_properties()

def test_unknown_composition_key_is_refused(tmp_path):
    # a copy of titan.toml whose [composition] says mole_fraction_of_h2_in_air
    with pytest.raises(ValueError, match="mole_fraction_of_h2_in_air"):
        load_atmospheric_properties(str(tmp_path / "titan_typo.toml"))

def test_requested_trace_gas_takes_the_profile_value():
    load_atmospheric_properties("titan")
    state = get_default_state([SocratesLongwave(spectral_file=<titan lw path>, trace_gases=("h2",),
                                                cloud_overlap_method="clear_only")])
    assert np.all(state["mole_fraction_of_hydrogen_in_air"].values == 1.0e-3)
    reset_atmospheric_properties()

def test_earth_default_state_unchanged():
    # with no profile loaded, every mole_fraction_of_* field equals its value before this task
```

Skip the Titan test with a reason if `$TITAN_SOCRATES_DIR` files are absent.

- [ ] **Step 2: Run to verify they fail**

Run: `conda run -n climt-dev python -m pytest -q tests/test_atmospheric_properties.py tests/test_socrates_components.py -k "gas or trace or reset or composition"`

- [ ] **Step 3: Implement** (constants, `default_values`, the fallback, the two profiles)

- [ ] **Step 4: Full suite**

Run: `conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`
Expected: no new failures. Earth results unchanged; Titan dry-column tests that pin R_d = 303.4 or M = 27.4 are updated to 297.05 / 27.99, and each such change is listed in the commit message.

- [ ] **Step 5: Make `scripts/experiments/titan_gcm_lowres.py` read its gases and dry air from the profile** (drop its `set_constant` dry-air override and the N2/H2 assignments; keep `radiative_methane`). Commit.

---

### Task 4: Planet table and builders

**Files:**
- Create: `examples/aquaplanet/__init__.py` (empty), `examples/aquaplanet/planets.py`
- Test: `tests/test_aquaplanet_example.py` (imports `examples.aquaplanet.planets` with the repo root on `sys.path`)

**Interfaces:**
- Produces, in `planets.py`:
  - `PLANETS: dict[str, Planet]` with keys `"earth"`, `"titan"`, `"trappist1e"`; `Planet` a frozen dataclass with fields `profile: str`, `stellar_irradiance: float` (W m⁻²), `surface_pressure: float` (Pa), `surface_albedo: float`, `sw_file: str`, `lw_file: str`, `trace_gases: tuple[str, ...]`, `cloud_overlap: str`, `slab_density: float | None`, `slab_heat_capacity: float | None`, `floor: float`, `substellar: bool`, `initial_surface_temperature: float` (K). No gas amounts: they come from the profile (Task 3).
  - `activate(name: str) -> Planet`: `reset_atmospheric_properties()`, then `load_atmospheric_properties(planet.profile)`, then `stellar_irradiance` and `reference_air_pressure`. No gas or dry-air overrides. Raises `FileNotFoundError` naming `TITAN_SOCRATES_DIR` and the path if a spectral file is missing.
  - `make_physics(planet: Planet) -> list[TendencyComponent]`, in this order: `UpdateFrequencyWrapper(SocratesShortwave(...), 1 h)`, `UpdateFrequencyWrapper(SocratesLongwave(...), 1 h)`, `TimeDifferencingWrapper(HuangCondensation())`, `EmanuelConvectionPython()`, `DiagnosticAsTendency(SimCloud(use_omega=False))`, `TimeDifferencingWrapper(StableBoundaryLayer())` (bulk surface fluxes, dry static energy, long tail: its defaults).
  - `make_surface(planet: Planet) -> CoupledSurface`: `CoupledSurface([Surface(CodronOcean(...), where="sea", fluxes="state", interval=timedelta(hours=1))])`. The boundary layer computes the surface fluxes, and the slab takes them from the state.
  - `make_state(planet: Planet, grid: dict, physics: list, surface: CoupledSurface, dycore=None) -> dict`: default state for the dycore (GCM) or the physics plus the slab (column); all `area_type` "sea"; albedos, emissivity 1, surface and deep-ocean temperature (gases left as `get_default_state` gives them) `initial_surface_temperature`; air temperature and humidity profiles as in the existing column examples (Titan: `huygens_like_temperature` and the capped half-saturation methane from `titan_gcm_lowres.py`); then `set_instellation` and `radiative_methane`.
  - `set_instellation(state: dict, planet: Planet, mode: str) -> None`, mode `"column"` or `"gcm"` (values in Global Constraints).
  - `radiative_methane(state: dict) -> None`: no-op unless the planet's condensible is CH4; sets `mole_fraction_of_methane_in_air` from `specific_humidity`.

- [ ] **Step 1: Write the failing tests**

```python
def test_every_planet_has_the_same_components():
    names = {p: [type(c).__name__ + "/" + type(getattr(c, "component", c)).__name__
                 for c in make_physics(activate(p))] for p in PLANETS}
    assert names["earth"] == names["titan"] == names["trappist1e"]

@pytest.mark.parametrize("planet", list(PLANETS))
@pytest.mark.parametrize("mode", ["column", "gcm"])
def test_global_mean_instellation_is_a_quarter_of_s(planet, mode):
    # S * factor * max(cos(zenith), 0), area-weighted (cos lat) on 80x40 or the 1x1 column,
    # == pytest.approx(S / 4, rel=1e-2)

def test_trappist_night_side_gets_no_shortwave_heating():
    # one SocratesShortwave call on the GCM state: heating == 0 where zenith > pi/2

def test_missing_titan_files_name_the_variable(monkeypatch, tmp_path):
    monkeypatch.setenv("TITAN_SOCRATES_DIR", str(tmp_path))
    with pytest.raises(FileNotFoundError, match="TITAN_SOCRATES_DIR"):
        activate("titan")

@pytest.mark.parametrize("planet,name,value", [
    ("titan", "mole_fraction_of_hydrogen_in_air", 1e-3), ("titan", "mole_fraction_of_nitrogen_in_air", 0.999),
    ("trappist1e", "mole_fraction_of_carbon_dioxide_in_air", 400e-6),
    ("trappist1e", "mole_fraction_of_oxygen_in_air", 0.0),
    ("earth", "mole_fraction_of_carbon_dioxide_in_air", 330e-6)])
def test_gases_come_from_the_profile(planet, name, value):
    # column state from make_state: state[name] == value everywhere

def test_no_example_code_sets_a_gas():
    # in planets.py and run.py, every assignment to a "mole_fraction_of_" field is
    # inside radiative_methane (grep the source)

def test_planet_constants_do_not_leak():
    activate("titan"); activate("earth")
    assert get_constant("molar_mass_of_dry_air", "g/mol") == pytest.approx(28.97, rel=1e-3)
    assert get_constant("gas_constant_of_dry_air", "J/kg/K") == pytest.approx(287.0, rel=1e-3)

@pytest.mark.parametrize("planet", list(PLANETS))
def test_one_column_step_is_finite(planet):
    # activate, make_physics, make_surface, make_state on get_grid(1, 1, 25, p_surf_in_Pa=...),
    # surface.prime(state, recompute=True), one AdamsBashforth(physics) step of 30 min,
    # state.update(surface(state)): every float field finite
```

- [ ] **Step 2: Run to verify they fail**

Run: `conda run -n climt-dev python -m pytest -q tests/test_aquaplanet_example.py`
Expected: FAIL (module not found).

- [ ] **Step 3: Implement `planets.py`**

Take the Titan helpers from `scripts/experiments/titan_gcm_lowres.py` (move, don't copy; make the script import them). Take the TRAPPIST-1e state set-up from `examples/trappist1e_column_moist.py`.

- [ ] **Step 4: Run to verify they pass**

Run: `conda run -n climt-dev python -m pytest -q tests/test_aquaplanet_example.py`
Expected: PASS.

- [ ] **Step 5: Commit**

---

### Task 5: The driver

**Files:**
- Create: `examples/aquaplanet/run.py`
- Test: `tests/test_aquaplanet_example.py`

**Interfaces:**
- Consumes: Task 4's `activate`, `make_physics`, `make_surface`, `make_state`, `radiative_methane`.
- Produces: `run(planet: str, mode: str, days: int, dt_minutes: float, out: str, nx=80, ny=40, nz=25) -> str` (path of the netCDF it wrote, `{out}/{planet}_{mode}.nc`) and a CLI `python examples/aquaplanet/run.py --planet {earth,titan,trappist1e} --mode {column,gcm} --days N --dt MINUTES --out DIR`.
  - Stepper: `GFSDynamicalCore(physics, number_of_damped_levels=3)` for `"gcm"`, `AdamsBashforth(physics)` for `"column"`. Each step: `radiative_methane(state)`, the stepper, `state.update(diagnostics)`, time += dt, `state.update(surface(state))`.
  - Output, daily means: GCM zonal means of `air_temperature`, `specific_humidity`, `eastward_wind`, `cloud_area_fraction_in_atmosphere_layer` (pressure, lat) and the global means of the same profiles; column profiles; both modes `surface_temperature`, TOA net flux, `convective_precipitation_rate`, `stratiform_precipitation_rate`, `ocean_freezing_floor_heat_flux` (global mean). Attributes: planet, mode, dt, days, spectral files.

- [ ] **Step 1: Write the failing tests**

```python
def test_time_step_must_divide_the_hour(tmp_path):
    with pytest.raises(ValueError, match="divide"):
        run("earth", "column", days=1, dt_minutes=7, out=str(tmp_path))

@pytest.mark.parametrize("planet", list(PLANETS))
def test_column_day_writes_the_floor_heat_and_profiles(planet, tmp_path):
    ds = xr.open_dataset(run(planet, "column", days=1, dt_minutes=30, out=str(tmp_path)))
    assert "ocean_freezing_floor_heat_flux" in ds
    assert ds["air_temperature"].dims == ("day", "pressure")
    assert np.isfinite(ds["air_temperature"]).all()
```

- [ ] **Step 2: Run to verify they fail**

- [ ] **Step 3: Implement `run.py`**

- [ ] **Step 4: Run the tests; then one GCM day per planet by hand**

Run: `conda run -n climt-dev python examples/aquaplanet/run.py --planet titan --mode gcm --days 1 --dt 30 --out debug_data/aquaplanet/smoke` (and earth, trappist1e)
Expected: each writes its netCDF; winds finite.

- [ ] **Step 5: Commit**

---

### Task 6: Time steps and production runs

**Files:**
- Modify: `examples/aquaplanet/planets.py` (add `Planet.timestep_minutes` and `Planet.days`)
- Create: `examples/aquaplanet/run_all.sh`

- [ ] **Step 1: Find each planet's time step**

Starting at 30 minutes, run 20 days of the GCM and of the column for each planet. Halve the step while either goes non-finite, down to 5 minutes; if 5 fails, stop and report (it is a bug, not a tuning question). Record each trial in the plan's log below.

- [ ] **Step 2: Choose run lengths**

Time one GCM day per planet at its step; pick `days` per planet so all six runs fit in about 24 h on this machine, at least 365 Earth days for Earth and TRAPPIST-1e. Titan gets the same length in both modes; its spin-up length goes into the figure caption.

- [ ] **Step 3: `run_all.sh`** runs the six runs one at a time in the background lane (`taskpolicy -c background`, `NUMBA_NUM_THREADS=6`), each logging to `debug_data/aquaplanet/<planet>_<mode>.log`, with a status file as `spectral_build/*.status` does.

- [ ] **Step 4: Run it; check each log ends with "wrote"; commit the settings and the script**

---

### Task 7: The figure

**Files:**
- Create: `examples/aquaplanet/figure.py`
- Test: `tests/test_aquaplanet_example.py`

**Interfaces:**
- Consumes: the six netCDFs of Task 5/6.
- Produces: `figure(directory: str, path: str) -> None` and a CLI. Three rows (Earth, Titan, TRAPPIST-1e), three columns: temperature against log pressure (column line over the GCM's global-mean line), condensible specific humidity likewise, GCM zonal-mean zonal wind (lat, log p). Mean of the last 10% of days. Each row's title gives the planet, days simulated and the mean floor heat in W m⁻². Style of `~/github/model_tour_climate/gemini_output`; log-p axis always.

- [ ] **Step 1: Write the failing test**

```python
def test_figure_from_minimal_files(tmp_path):
    # write six tiny netCDFs with the Task 4 variable names and dims (2 days, 3 levels, 4 lats),
    # figure(tmp_path, tmp_path / "f.png"); assert the PNG exists and is non-empty
```

- [ ] **Step 2–4: Fail, implement, pass**

- [ ] **Step 5: Draw it from the production runs to `debug_data/aquaplanet/aquaplanet_suite.png`; commit the script**

---

### Task 8: Documentation and history

**Files:**
- Create: `examples/aquaplanet/README.md`
- Modify: `HISTORY.rst`

- [ ] **Step 1: README**: what the suite shows (column and GCM from one component list); the one line that differs between modes, quoted from `run.py`; how to run each planet and the figure; where the Titan spectral files come from (SOCRATES 25.11 `examples/titan`, not yet in climt's download manifest; W10 will archive them) and `TITAN_SOCRATES_DIR`; what each planet leaves out (no haze on Titan, untuned SimCloud, no sea ice, the floor's added heat; Titan is a spin-up).

- [ ] **Step 2: HISTORY entry** under the unreleased section.

- [ ] **Step 3: Commit**

### Task 9: A CORK radiation option (numba reference for the JAX demo)

Joy, 20 Dec. The JAX version of this demo (branch `feature/jax-three-planet`, design `docs/superpowers/specs/2026-12-19-jax-ports-three-planet-design.md` there) runs CORK, clear sky, because SOCRATES is Fortran and has no JAX kernel. So that it can be checked against a numba run, the driver gets a radiation switch. With `cork`, the two SOCRATES entries are replaced by CORK longwave and shortwave; every other component, setting and step stays as it is.

**Files:**
- Modify: `examples/aquaplanet/planets.py`, `examples/aquaplanet/run.py`, `examples/aquaplanet/run_all.sh`, `examples/aquaplanet/README.md`, `HISTORY.rst`
- Test: `tests/test_aquaplanet_example.py`

**Interfaces:**
- Consumes: Tasks 4–6 as built.
- Produces:
  - `Planet` gains `cork_lw_table: str` and `cork_sw_table: str`: Earth `earth_low_res_lw` / `earth_low_res_sw`, TRAPPIST-1e `trappist1e_hab1_lw` / `trappist1e_hab1_sw`, Titan `titan_lw` / `titan_sw`. These are the tables the JAX tests use (`CORK_TABLES` in `tests/jax_cases.py` on `feature/jax-three-planet`); keep the two lists the same.
  - `RADIATION = ("socrates", "cork")`.
  - `activate(name: str, radiation: str = "socrates") -> Planet`: the SOCRATES file check (and its `TITAN_SOCRATES_DIR` error) runs only for `"socrates"`.
  - `make_physics(planet: Planet, radiation: str = "socrates") -> list`: for `"cork"`, the first two entries are `UpdateFrequencyWrapper(CorkShortwaveRadiation(optics="correlated_k", table=planet.cork_sw_table), 1 h)` and `UpdateFrequencyWrapper(CorkLongwaveRadiation(optics="correlated_k", table=planet.cork_lw_table), 1 h)`. The rest of the list is the same objects' types in the same order. Any other value raises `ValueError` naming `RADIATION`.
  - `run(..., radiation: str = "socrates")` and the CLI flag `--radiation {socrates,cork}`. A CORK run writes `{out}/{planet}_{mode}_cork.nc` (SOCRATES keeps `{planet}_{mode}.nc`), with attributes `radiation` and the two table names in place of the spectral files.

**What CORK leaves fixed (write this in the README, and as a netCDF attribute `radiation_note` on CORK runs):**
- **Titan's methane has a fixed radiative effect.** `titan_lw` and `titan_sw` are premixed for 95 % N₂ + 5 % CH₄ (see `climt/_data/cork/correlated_k/MANIFEST.md`) and have no methane axis. `radiative_methane` still sets `mole_fraction_of_methane_in_air` from the tracer each step, but CORK does not read it, so methane that evaporates, condenses or rains out changes nothing in the radiation. In the SOCRATES run it does.
- **TRAPPIST-1e's CO₂ is fixed** by the `trappist1e_hab1` tables, which have an H₂O axis but no CO₂ axis.
- **Clear sky on every planet.** SimCloud still runs and writes its cloud fraction, but nothing turns cloud water into CORK's band optics, so clouds have no radiative effect. Compare with SOCRATES runs knowing that their clouds do.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("planet", list(PLANETS))
def test_cork_swaps_only_the_radiation(planet):
    p = activate(planet, radiation="cork")
    soc = [type(getattr(c, "component", c)).__name__ for c in make_physics(activate(planet))]
    cork = [type(getattr(c, "component", c)).__name__ for c in make_physics(p, radiation="cork")]
    assert cork[:2] == ["CorkShortwaveRadiation", "CorkLongwaveRadiation"]
    assert cork[2:] == soc[2:]

def test_unknown_radiation_is_refused():
    with pytest.raises(ValueError, match="socrates"):
        make_physics(activate("earth"), radiation="rrtmg")

def test_cork_titan_needs_no_socrates_files(monkeypatch, tmp_path):
    monkeypatch.setenv("TITAN_SOCRATES_DIR", str(tmp_path))
    activate("titan", radiation="cork")   # no FileNotFoundError

def test_cork_titan_radiation_ignores_methane():
    # Titan column state (make_state with radiation="cork"); one call of the bare
    # CorkLongwaveRadiation and CorkShortwaveRadiation; double
    # mole_fraction_of_methane_in_air everywhere; call again:
    # both heating rates unchanged (rtol 1e-12). Pins the note above: if this fails,
    # CORK has started reading methane and the note is wrong.

def test_cork_trappist_night_side_gets_no_shortwave_heating():
    # as test_trappist_night_side_gets_no_shortwave_heating, with CorkShortwaveRadiation

@pytest.mark.parametrize("planet", list(PLANETS))
def test_cork_column_day(planet, tmp_path):
    path = run(planet, "column", days=1, dt_minutes=30, out=str(tmp_path), radiation="cork")
    assert path.endswith(f"{planet}_column_cork.nc")
    ds = xr.open_dataset(path)
    assert ds.attrs["radiation"] == "cork" and "radiation_note" in ds.attrs
    assert np.isfinite(ds["air_temperature"]).all()
```

- [ ] **Step 2: Run to verify they fail**

Run: `conda run -n climt-dev python -m pytest -q tests/test_aquaplanet_example.py -k cork`
Expected: FAIL (`radiation` is not a keyword yet).

- [ ] **Step 3: Implement the switch in `planets.py` and `run.py`**

If a numba CORK component refuses a planet's table layout or state, stop and report it with the error: the JAX branch's parity tests (`tests/test_cork_jax_planets.py`, `tests/test_cork_sw_jax.py` on `feature/jax-three-planet`) run the numba CORK on all three planets' tables, so a refusal here is a finding, not something to work around.

- [ ] **Step 4: Run the tests; then one GCM day per planet with CORK by hand**

Run: `conda run -n climt-dev python -m pytest -q tests/test_aquaplanet_example.py` (all of it, SOCRATES tests included), then `conda run -n climt-dev python examples/aquaplanet/run.py --planet trappist1e --mode gcm --days 1 --dt 30 --radiation cork --out debug_data/aquaplanet/smoke` (and earth, titan).
Expected: all pass; each GCM day writes its `_cork.nc` with finite winds.

- [ ] **Step 5: Production runs**

Add the six CORK runs to `run_all.sh` after the six SOCRATES runs, same time step and length per planet as Task 6 chose. If the twelve no longer fit in about 24 h, run the CORK six as a second batch rather than shortening anything. In the Log below, record per planet and mode the last-10 %-mean surface temperature and TOA net flux of both radiation schemes and their difference. Do not explain the differences; Joy decides what to make of them.

- [ ] **Step 6: README section "CORK instead of SOCRATES"** (why it exists, the flag, the three fixed things above, the table names) and a HISTORY line. Commit.

---

## Log

(Task 6 time-step trials and timings go here.)

- Task 2: Ruling: CodronOcean reads `density_of_liquid_phase` and `heat_capacity_of_liquid_phase` from the constants registry when the active condensible is not water, rather than taking `sea_water_density`/`sea_water_heat_capacity` constructor kwargs - commit `e874767f` removed those constructor keywords per `AGENTS.md` ("Never pass a physical constant as a constructor keyword"). Earth/water keeps `density_of_sea_water` and `heat_capacity_of_sea_water` bit-identically.
- Task 3: Ruling: SOCRATES dynamically includes only gases present in its spectral file in `input_properties` (`sp_lw_17_trappist1e` has CO2 and N2, not O2; `sp_lw_ga9` has no N2). In `test_default_state_gases_follow_the_profile` and `test_reset_restores_gas_defaults`, we check O2 against `SocratesShortwave(spectral_file="sp_sw_ga9")` and N2 against `SocratesLongwave(spectral_file="sp_lw_17_trappist1e")` rather than expecting absent spectral gases in `get_default_state`.
- Task 4: Ruling: Created an empty `examples/__init__.py` alongside `examples/aquaplanet/__init__.py` because the editable-installed `gfs_dynamical_core` has its own `examples/__init__.py` that otherwise shadows the namespace package `examples`. `pyproject.toml` restricts wheel discovery to `["climt", "climt.*"]`, so `examples` is not packaged. Also applied the Task 3 ruling in `test_gases_come_from_the_profile` for `trappist1e`'s `mole_fraction_of_oxygen_in_air` (verified via `active_composition()` and `sp_sw_ga9`).
- Task 6: Ruling: Local validation runs are set to 730 days (2 Earth years) per planet per user instruction ("do the 2 year runs locally so that we know things are ok. the longer runs giri can do"); `run_all.sh` runs the 6 SOCRATES runs first and the 6 CORK runs as a second batch (`run_all.sh [socrates|cork|all]`).
- Final Review: Ruling: Removed dead `Planet.slab_density` and `Planet.slab_heat_capacity` fields from `examples/aquaplanet/planets.py` - after Task 2's ruling (`CodronOcean` reads liquid density/heat capacity from the active profile's constants registry per `e874767f`), those fields duplicated `titan.toml` values without any reader. Also added `deactivate()` in `planets.py` so `stellar_irradiance` and `reference_air_pressure` are restored without popping outer profile snapshots, and made `CodronOcean._array_call_jax` refuse non-water condensibles with `NotImplementedError`.
- Review (Claude, 20 Dec): `run.py` rewrites its netCDF every 30 days (`--checkpoint-every`) and on any error, with the days completed (attribute `days_completed`), written to a temporary file and renamed; a blow-up usually shows first as `CoupledSurface` refusing a non-finite flux, not as the driver's finite check. `run_all.sh` no longer stops the queue at the first failed run: it records the failure and exits non-zero at the end.
- Review (Claude, 20 Dec): the 730-day TRAPPIST-1e column (dt = 15 min) went to q = −2.25 g/kg at 987 hPa on day 32, step 67, and with the old `set -e` stopped the queue. Cause: sympl's order-3 `AdamsBashforth` extrapolated the `TimeDifferencingWrapper` tendencies of `StableBoundaryLayer` (Emanuel joined in), growing a 2Δt sawtooth between the two lowest levels by ~1.4× per step. Order 1 ran 90 days cleanly, order 2 ran but still jumped. Joy's ruling: Steppers step themselves in the column (GFS steps physics with Euler, so the GCM was already right). After the change, 120 days of TRAPPIST-1e (15 min), 60 of Earth (5 min) and 120 of Titan (30 min) ran; the 20-day trials above used the old column stepping, so the column time steps can be re-trialled.

### Task 6 Time-step trials (20-day runs, SOCRATES radiation)

| Planet | Mode | `dt` (min) | Result | Notes |
|---|---|---|---|---|
| Earth | column | 30 | FAIL | Day 1+, `specific_humidity` blew up (H2O mass fraction > 1) |
| Earth | column | 15 | FAIL | Day 10+, non-finite `surface_upward_sensible_heat_flux` |
| Earth | column | 10 | FAIL | Day 15+, non-finite `surface_upward_sensible_heat_flux` |
| Earth | column | 5 | PASS | 20 d in 83.8 s (`Ts=288.70 K`, `TOA=+48.10 W m^-2`) |
| Earth | GCM | 5 | PASS | 20 d in 813.1 s (`38.2 s/day` post-compile, `Ts=288.83 K`, `TOA=+56.47 W m^-2`) |
| Titan | column | 30 | PASS | 20 d in 17.9 s (`Ts=92.76 K`, `TOA=-0.33 W m^-2`) |
| Titan | GCM | 30 | PASS | 20 d in 480.9 s (`21.7 s/day` post-compile, `Ts=92.78 K`, `TOA=-0.14 W m^-2`) |
| TRAPPIST-1e | column | 30 | FAIL | Day 5+, negative `specific_humidity` -> N2 mass fraction > 1 |
| TRAPPIST-1e | column | 15 | PASS | 20 d in 35.7 s (`Ts=280.07 K`, `TOA=-20.23 W m^-2`) |
| TRAPPIST-1e | GCM | 15 | PASS | 20 d in 5224.7 s (`260.2 s/day` post-compile, `Ts=279.55 K`, `TOA=-64.29 W m^-2`) |

Chosen time steps and lengths: Earth `dt = 5 min`, Titan `dt = 30 min`, TRAPPIST-1e `dt = 15 min`; `days = 730` (2 Earth years local validation; longer production runs assigned to Giri).

### Timings (1-day GCM smoke runs at `dt = 30 min`, including day-1 numba JIT compile)

- SOCRATES: Titan `68.9 s`, Earth `63.0 s`, TRAPPIST-1e `241.8 s`.
- CORK: Titan `96.0 s`, Earth `92.7 s`, TRAPPIST-1e `363.4 s`.
- Steady-state post-compile GCM rates (20-day SOCRATES trials, `NUMBA_NUM_THREADS=3` with 3 parallel jobs): Titan `21.7 s/day`, Earth `38.2 s/day`, TRAPPIST-1e `260.2 s/day`.

### Task 9 CORK vs SOCRATES comparison (recorded without interpretation)

20-day column runs (mean of last 10% = days 19–20; Earth `dt=5`, Titan `dt=30`, TRAPPIST-1e `dt=15`):

| Planet | Mode | SOCRATES `Ts` (K) | CORK `Ts` (K) | `ΔTs` (CORK − SOC) | SOCRATES TOA (W m⁻²) | CORK TOA (W m⁻²) | `ΔTOA` (CORK − SOC) |
|---|---|---|---|---|---|---|---|
| Earth | column | 288.68 | 288.82 | +0.14 | +48.12 | +37.78 | −10.34 |
| Titan | column | 92.77 | 92.76 | −0.01 | −0.33 | +0.09 | +0.43 |
| TRAPPIST-1e | column | 280.07 | 279.91 | −0.16 | −19.83 | −35.28 | −15.46 |

1-day GCM smoke runs (`dt = 30 min`; full 730-day GCM comparison will be added once the background runs complete):

| Planet | Mode | SOCRATES `Ts` (K) | CORK `Ts` (K) | `ΔTs` (CORK − SOC) | SOCRATES TOA (W m⁻²) | CORK TOA (W m⁻²) | `ΔTOA` (CORK − SOC) |
|---|---|---|---|---|---|---|---|
| Earth | GCM | 288.03 | 288.03 | −0.00 | +50.00 | +42.10 | −7.90 |
| Titan | GCM | 93.65 | 93.59 | −0.06 | −0.16 | +0.24 | +0.40 |
| TRAPPIST-1e | GCM | 280.01 | 280.00 | −0.01 | −34.34 | −43.77 | −9.43 |
