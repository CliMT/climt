# Planet Time and KeplerInstellation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A planet's day and year from its profile, offered as lengths of time and as planet dates, and a component that puts the star in the sky of any planet, in the numba and the compiled JAX models.

**Architecture:** Each profile gets an `[orbit]` section of sympl constants. A new module `climt/_core/planet_time.py` holds the Kepler solution (one implementation written against `xp`, run with NumPy or `jax.numpy`), the epoch, and the helpers. `KeplerInstellation` calls that solution. `CoupledSurface` counts coupling boundaries from the epoch. The compiled JAX models carry seconds since the epoch and pass them to every component.

**Tech Stack:** Python, sympl, NumPy, JAX (x64), pytest, Quarto docs.

**Spec:** `docs/superpowers/specs/2026-12-20-planet-time-and-instellation-design.md`

## Global Constraints

- Branch `feature/planet-time` in worktree `/Users/joymonteiro/github/climt/.worktrees/planet-time`, cut from `feature/jax-build`; it merges after `feature/jax-build`.
- Run everything as `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest …`. Never run `tests/test_hd209458b_reproduction.py`.
- Full suite (AGENTS.md): `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`.
- The clock (`state["time"]`), `timedelta` and the `day` unit stay SI (86 400 s). No profile may set `seconds_per_day`.
- `EPOCH` is 2000-01-01 00:00 in the calendar of the time it is compared with: `type(time)(2000, 1, 1)`.
- Orbit constant names, verbatim: `orbital_period`, `obliquity`, `eccentricity`, `longitude_of_perihelion`, `solar_longitude_at_epoch`, `subsolar_longitude_at_epoch`; flag `synchronous_rotation` (TOML boolean in `[orbit]`, not a constant).
- Angle units in profiles: `degrees` (never `degrees_east`: sympl cannot convert it).
- Diagnostic names that already exist, reused as they are: `solar_zenith_angle`, `flux_adjustment_for_earth_sun_distance` (dims `[]`), `solar_insolation`.
- No physical constant as a constructor keyword; components read constants with `get_constant` when built.
- Earth results must not move. The only values that move are TRAPPIST-1e's Ω (derived from its orbital period) and the hot Jupiter's (less than 1e-7 relative). The final commit message states both.
- Every name added goes in the docs and `HISTORY.rst`.
- **A change from the spec:** the spec asks for a numba kernel plus a JAX twin. The work per call is one scalar Kepler solve plus an elementwise cos z, so this plan writes **one** implementation against `xp` (NumPy or `jax.numpy`), as climt-fv does. That avoids a second copy of the physics. The parity test then compares the NumPy and JAX runs of that one code.

## Review Focus

- **Times before the epoch** (an AMIP run starting in 1979): negative seconds. `planet_date` should give negative years and the component should work. Test in Task 2.
- **cftime calendars** (`DatetimeNoLeap`): the helpers, the component and `CoupledSurface` should accept them as they accept `datetime`. Tests in Tasks 2 and 4.
- **A retrograde rotator** (custom profile with negative Ω, Venus-like): `planet_day()` should be positive, and the star should rise in the west. Test in Task 2.
- **ν₀ = 180°** (`solar_longitude_at_epoch − longitude_of_perihelion = 180°`): a tan(ν/2) conversion blows up there, so use the atan2 form. Test in Task 2.
- **A profile with no `[orbit]` reaching the component or the helpers:** they should raise an error naming `[orbit]`, not use the previous planet's orbit. Tests in Tasks 2 and 3.

---

### Task 0: Bring in develop and record the baseline

**Files:** none created.

- [ ] **Step 1: Merge develop**

Run: `git merge --no-ff develop -m "Merge develop into feature/planet-time"`
Expected: a clean merge, or conflicts only in files both branches touched. If a conflict needs a decision about JAX-builder behaviour, stop and report BLOCKED with the conflicting hunks.

- [ ] **Step 2: Run the full suite and record the baseline**

Run the full-suite command from Global Constraints and save the list of failing test ids to `debug_data/planet_time_baseline_failures.txt` in the main checkout (`/Users/joymonteiro/github/climt/debug_data/`). It is not committed. Later tasks compare against this list.

---

### Task 1: Orbits in the profiles and the loader

**Files:**
- Modify: `climt/_core/atmospheric_properties.py` (loader state, `[orbit]`, the synchronous derivation, refusing `seconds_per_day`)
- Modify: `climt/_core/constants.py` (Earth's six orbit constants in `CLIMT_CONSTANTS`)
- Modify: `climt/_data/atmospheric_properties/{earth,mars,titan,trappist1e,trappist1e_hab2,hot_jupiter}.toml`
- Modify: `docs/user-guide/configuration.qmd` (orbit table with sources), `HISTORY.rst`
- Test: `tests/test_planet_orbit_profiles.py` (new)

**Interfaces:**
- Produces, in `climt._core.atmospheric_properties`:
  - `active_orbit_defined() -> bool`: True when no profile is loaded (Earth's orbit from `CLIMT_CONSTANTS`) or the active profile has `[orbit]`.
  - `active_rotation_is_synchronous() -> bool`
  - Both follow `load_atmospheric_properties` / `reset_atmospheric_properties` through a stack parallel to `_condensible_stack`.
- Produces constants (via `get_constant`): the six orbit names, and for a synchronous profile `planetary_rotation_rate = 2π / orbital_period`.

- [ ] **Step 1: Source the values**

Find each value and its citation, using Zotero first (`mcp__zotero__search`) and then the paper. Take Earth's epoch phases from `Instellation`'s own kernel at 2000-01-01 00:00 UTC, with `julian_centuries = -0.5/36525`:
- `solar_longitude_at_epoch` = `_sun_ecliptic_longitude_jit` in degrees, mod 360 (≈ 280°);
- `subsolar_longitude_at_epoch` = (right ascension − `_gmst_jit`) in degrees, mod 360 (≈ 180.75°).

Targets (check each against its source and keep the source's digits):

| Profile | period | obliquity | e | perihelion L_s | epoch L_s / subsolar | synchronous |
|---|---|---|---|---|---|---|
| earth | 365.24219 day (tropical) | 23.44 | 0.0167 | 282.9 | from `Instellation` (above) | no |
| mars | 686.98 day | 25.19 | 0.0934 | 251.0 | Allison & McEwen (2000) at 2000-01-01 00:00 UTC | no |
| titan | 10759.22 day (Saturn) | 26.73 | 0.0565 | ≈ 279 | a published Saturn/Titan season ephemeris, else 0 / 180 | no (keep Ω 4.56e-6) |
| trappist1e, trappist1e_hab2 | THAI Hab1's period (Fauchez et al. 2020), else Agol et al. (2021) 6.101 day | 0 | 0 | 0 | 0 / 180 | yes, and delete their `planetary_rotation_rate` |
| hot_jupiter | `305008.9954941547` s (2π / 2.06e-5) | 0 | 0 | 0 | 0 / 180 | yes, and delete its `planetary_rotation_rate` |

If the TRAPPIST-1e period you use differs from the spec's table (6.099), correct the spec's table in this task's commit.

- [ ] **Step 2: Write the failing tests** in `tests/test_planet_orbit_profiles.py`

```python
BUILTIN = ["earth", "mars", "titan", "trappist1e", "trappist1e_hab2", "hot_jupiter"]
ORBIT = ["orbital_period", "obliquity", "eccentricity", "longitude_of_perihelion",
         "solar_longitude_at_epoch", "subsolar_longitude_at_epoch"]

@pytest.mark.parametrize("name", BUILTIN)
def test_every_builtin_profile_has_a_complete_orbit(name):
    # load, then: every ORBIT name readable in its units; active_orbit_defined() is True; reset

def test_earth_orbit_available_without_a_profile():
    # get_constant("orbital_period", "day") == pytest.approx(365.24219, abs=1e-5)
    # get_constant("obliquity", "degrees") == pytest.approx(23.44, abs=0.01)

def test_synchronous_profile_derives_rotation_rate():
    # load trappist1e: Ω == 2π / get_constant("orbital_period", "s") to 1e-15 relative;
    # active_rotation_is_synchronous() is True; after reset, Ω == 7.292e-5 and flag False

def test_hot_jupiter_rotation_rate_unchanged():
    # load hot_jupiter: abs(Ω / 2.06e-5 - 1) < 1e-7

def test_synchronous_profile_stating_rotation_rate_is_refused(tmp_path):
    # TOML with [planetary] planetary_rotation_rate and [orbit] synchronous_rotation = true
    # -> ValueError whose message contains "synchronous_rotation" and "planetary_rotation_rate"

def test_seconds_per_day_is_refused(tmp_path):
    # TOML with seconds_per_day in any section -> ValueError mentioning "planet_day"

def test_profile_without_orbit_loads_but_has_no_orbit(tmp_path):
    # custom TOML without [orbit] loads; active_orbit_defined() is False; after reset True
```

- [ ] **Step 3: Run them to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_planet_orbit_profiles.py -v`
Expected: FAIL (`active_orbit_defined` not importable; constants missing).

- [ ] **Step 4: Implement the loader changes**

The existing `_parse_toml_from_dict` already turns `[orbit]` `{value, units}` entries into constants. Add:
- reading `raw.get("orbit", {}).get("synchronous_rotation", False)`;
- refusing a profile that has the flag and also states `planetary_rotation_rate`;
- refusing `seconds_per_day` with the message "seconds_per_day is a unit conversion (86400 s), not a planet's day; use climt.planet_day()";
- for a synchronous profile, putting `planetary_rotation_rate` into the snapshot keys before applying, then setting it to `2π / get_constant("orbital_period", "s")` after the constants are applied, so that a reset restores Ω;
- `_active_orbit = {"defined": True, "synchronous": False}` with a stack, plus the two accessors.

Add Earth's six values (Step 1) to `CLIMT_CONSTANTS`, each with a source comment, and the same values in `earth.toml`.

- [ ] **Step 5: Run the tests to verify they pass, then the profile tests**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_planet_orbit_profiles.py tests/test_atmospheric_properties.py -v`
Expected: PASS.

- [ ] **Step 6: Docs**

In `docs/user-guide/configuration.qmd`, add an `[orbit]` subsection: the table of names and meanings from the spec, one row per built-in profile with its sources, the synchronous rule, and the line "`seconds_per_day` is a unit conversion, not the planet's day". Add a `HISTORY.rst` entry.

- [ ] **Step 7: Commit**

```bash
git add climt/_core/atmospheric_properties.py climt/_core/constants.py climt/_data/atmospheric_properties/*.toml tests/test_planet_orbit_profiles.py docs/user-guide/configuration.qmd HISTORY.rst docs/superpowers/specs/2026-12-20-planet-time-and-instellation-design.md
git commit -m "feat(profiles): orbits in every planet profile; synchronous rotation derives Ω"
```

---

### Task 2: The Kepler solution and the planet-time helpers

**Files:**
- Create: `climt/_core/planet_time.py`
- Modify: `climt/_core/__init__.py`, `climt/__init__.py` (export `planet_day`, `planet_year`, `planet_date`, `PlanetDate`)
- Modify: `HISTORY.rst`
- Test: `tests/test_planet_time.py` (new)

**Interfaces:**
- Consumes: Task 1's constants and `active_orbit_defined()`, `active_rotation_is_synchronous()`.
- Produces, in `climt._core.planet_time`:
  - `epoch_for(time) -> datetime-like`: `type(time)(2000, 1, 1)`.
  - `seconds_since_epoch(time) -> float`: `(time - epoch_for(time)).total_seconds()`.
  - `class OrbitNotDefinedError(ValueError)`: its message names `[orbit]` and the active profile.
  - `@dataclass(frozen=True) class Orbit`: fields `period` (s), `obliquity` (rad), `eccentricity`, `perihelion` (rad, L_s of perihelion), `solar_longitude_epoch` (rad), `subsolar_longitude_epoch` (rad), `rotation_rate` (s⁻¹, signed), `synchronous` (bool). `Orbit.from_registry() -> Orbit` raises `OrbitNotDefinedError` when `active_orbit_defined()` is False.
  - `star_position(t, orbit, xp=np) -> tuple(declination, subsolar_longitude, solar_longitude, distance_factor)`: all in radians except `distance_factor` = (a/r)². `t` is seconds since the epoch, a float or a 0-d array (NumPy or JAX).
  - `planet_day() -> timedelta`, `planet_year() -> timedelta`, both rounded to whole seconds.
  - `@dataclass(frozen=True) class PlanetDate`: `year: int`, `day: float`, `solar_longitude: float` (degrees). `str()` is `"year 3, day 12.4, Ls 87°"` (day to 1 decimal, L_s to whole degrees).
  - `planet_date(time) -> PlanetDate`.

- [ ] **Step 1: Write the failing tests** in `tests/test_planet_time.py`

```python
def test_earth_day_and_year():
    assert abs(planet_day().total_seconds() - 86400.0) < 2.0       # 86 401.4 s from sympl's rounded Ω
    assert planet_year() == timedelta(seconds=round(365.24219 * 86400))

@pytest.mark.parametrize("name, seconds, tol", [("mars", 88778.0, 5.0),
                                                ("titan", 15.97 * 86400, 0.01 * 86400)])
def test_planet_days(name, seconds, tol): ...

def test_synchronous_day_is_the_year():                  # trappist1e
    assert planet_day() == planet_year()

def test_days_are_whole_seconds():                       # every built-in profile
    assert planet_day().microseconds == 0 and planet_year().microseconds == 0

def test_retrograde_day_is_positive(tmp_path):
    # custom profile: Ω = -2.99e-7 s^-1, P = 224.7 day, e = 0, ε = 0 -> planet_day ≈ 116.75 day (±0.05)
    # and the subsolar longitude increases with time (the star rises in the west)

def test_planet_date_round_trip():
    # trappist1e (e = 0): planet_date(EPOCH + 3*planet_year() + 0.4*planet_day()) -> year 3, day ≈ 0.4
    # mars: planet_date(EPOCH + 2*planet_year() + 12.4*planet_day()) -> year 2, day ≈ 12.4 (1e-6)
    # its solar_longitude equals degrees(star_position(t, Orbit.from_registry())[2]) mod 360

def test_planet_date_before_epoch():
    assert planet_date(datetime(1999, 1, 1)).year == -1

def test_cftime_noleap_time_accepted():
    # seconds_since_epoch(cftime.DatetimeNoLeap(2001, 1, 1)) == 365 * 86400

def test_kepler_at_true_anomaly_180():
    # orbit with e = 0.3, solar_longitude_epoch - perihelion = π: star_position(0.0, orbit)
    # gives solar_longitude == solar_longitude_epoch (1e-12) and, at aphelion (r/a = 1 + e),
    # distance_factor == 1 / (1 + e)**2 (1e-12); all values finite

def test_declination_reaches_obliquity():                 # mars, 4000 points over one year
    assert max(declination) == pytest.approx(radians(25.19), abs=1e-4)

def test_mean_distance_factor():                          # mars, uniform t over one period, 20 000 points
    assert mean(distance_factor) == pytest.approx(1 / sqrt(1 - e**2), rel=1e-5)

def test_no_orbit_raises(tmp_path):
    # custom profile without [orbit]: planet_day(), planet_year(), planet_date(...) raise OrbitNotDefinedError

@pytest.mark.jax
def test_numpy_and_jax_agree():                            # mars and trappist1e, 50 times
    # star_position(t, orbit, xp=jnp) under jax.jit equals the NumPy result to 1e-12
```

- [ ] **Step 2: Run them to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_planet_time.py -v`
Expected: FAIL (module missing).

- [ ] **Step 3: Implement `climt/_core/planet_time.py`**

`star_position` follows spec section *The Kepler solution*, with two choices fixed here:
- ν → E by `E = 2·atan2(√(1−e)·sin(ν/2), √(1+e)·cos(ν/2))`, which is finite at ν = π.
- Kepler's equation is solved by 8 fixed Newton steps from `E = M + e·sin M` (traceable under JAX). Use `xp` functions only, with no Python branching on traced values.

`planet_day`: `2π / |Ω − n|`, or `2π / |Ω|` if `synchronous`; round to whole seconds. `planet_date`: `year = floor(t / P)`; `day = (t − year·P) / planet_day` (in seconds, before rounding); `solar_longitude` from `star_position`. Do not import jax at module level.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_planet_time.py -v`
Expected: PASS.

- [ ] **Step 5: Export, history, commit**

Export the four public names from `climt`. Add a `HISTORY.rst` entry.
```bash
git add climt/_core/planet_time.py climt/_core/__init__.py climt/__init__.py tests/test_planet_time.py HISTORY.rst
git commit -m "feat(planet-time): planet_day, planet_year, planet_date and the Kepler solution"
```

---

### Task 3: `KeplerInstellation`

**Files:**
- Create: `climt/_components/kepler_instellation/__init__.py`, `climt/_components/kepler_instellation/component.py`
- Modify: `climt/_components/__init__.py`, `climt/__init__.py` (export)
- Modify: `climt/_components/berger_solar_insolation.py` (`eccentricity` units → `dimensionless`)
- Modify: `tests/test_quantity_names.py` (`test_both_insolation_components_feed_shortwave_radiation` loops over all three writers; rename it `test_insolation_components_feed_shortwave_radiation`)
- Create: `docs/api/KeplerInstellation.qmd`; modify `docs/user-guide/insolation.qmd`, `docs/api/index.qmd`, `HISTORY.rst`
- Test: `tests/test_kepler_instellation.py` (new)

**Interfaces:**
- Consumes: `Orbit.from_registry()`, `star_position(t, orbit, xp)`, `seconds_since_epoch(time)` (Task 2).
- Produces: `climt.KeplerInstellation(**kwargs)`, a `DiagnosticComponent` with `has_jax_kernel = True`.
  - inputs: `latitude` (`["*"]`, `degrees_north`), `longitude` (`["*"]`, `degrees_east`); reads `state["time"]`, which may be a datetime, a cftime datetime, or seconds since the epoch (float, NumPy or JAX 0-d).
  - diagnostics: `solar_zenith_angle` (`["*"]`, radians, clamped to π/2 at night), `flux_adjustment_for_earth_sun_distance` (dims `[]`, dimensionless, (a/r)²), `solar_insolation` (`["*"]`, `W m^-2`, S₀·(a/r)²·max(cos z, 0), with S₀ = `get_constant("stellar_irradiance", "W/m^2")` read at build).
  - uses `jax.numpy` when `latitude`, `longitude` or the time is a JAX array, otherwise NumPy.

- [ ] **Step 1: Write the failing tests** in `tests/test_kepler_instellation.py`

```python
def test_trappist_substellar_point_fixed():
    # load trappist1e; 5° grid; 12 times over one planet_year(): the column at (0°, 180°)
    # has cos z == 1 (1e-12) at every time, and argmin zenith is that column

def test_earth_matches_instellation():
    # set Ω = 7.2921159e-5 for this test only (restore after); 10° lat x 20° lon grid;
    # hourly from EPOCH through 2000-12-31 23:00; max |cos z_kepler - cos z_instellation| < 0.01

def test_daily_mean_insolation_matches_formula():
    # earth profile, around 2000-06-21: mean of solar_insolation over one planet_day()
    # at 288 steps, at latitudes -80, -40, 0, 40, 80, equals
    # (S0/π)(a/r)²(h0 sinφ sinδ + cosφ cosδ sin h0), h0 = arccos(clip(-tanφ tanδ, -1, 1)),
    # with δ and (a/r)² taken at mid-day: relative error < 1% (absolute < 1 W m^-2 where Q < 100)

def test_global_mean_insolation_is_a_quarter():
    # mars, 1° grid, cos-latitude weights, at 6 times: area-mean solar_insolation
    # == S0 * flux_adjustment / 4 to 1e-3 relative

def test_time_as_seconds_equals_datetime():
    # array_call with state["time"] = datetime and = seconds_since_epoch(datetime) give equal outputs

def test_reads_profile_when_built():
    # build under earth, load mars: the earlier instance still gives Earth's declination;
    # a new one gives Mars's

def test_profile_without_orbit_refused(tmp_path):
    # custom profile without [orbit]: KeplerInstellation() raises OrbitNotDefinedError

def test_before_epoch_and_noleap():
    # times datetime(1979, 1, 1) and cftime.DatetimeNoLeap(2001, 6, 1) run and give finite fields

@pytest.mark.jax
def test_numpy_and_jax_agree():
    # mars and trappist1e: array_call with jnp lat/lon and a jnp float time under jax.jit
    # equals the NumPy call to 1e-12 for all three diagnostics
```

- [ ] **Step 2: Run them to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_kepler_instellation.py tests/test_quantity_names.py -v`
Expected: FAIL (`KeplerInstellation` missing).

- [ ] **Step 3: Implement the component**

`__init__` reads `Orbit.from_registry()` and S₀ and keeps them. `array_call` converts a datetime or cftime time with `seconds_since_epoch`, calls `star_position`, and computes the hour angle and cos z as in spec step 6. Fix Berger's `eccentricity` units in the same commit.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_kepler_instellation.py tests/test_quantity_names.py tests/test_berger_insolation_optimization.py -v`
Expected: PASS.

- [ ] **Step 5: Docs**

`docs/user-guide/insolation.qmd`:
- a `KeplerInstellation` section: the geometry in a few equations, its state table, and when to use which of the three components;
- a "Time on other planets" subsection: the clock and `day` unit are SI; `planet_day()` and `planet_year()` for run lengths; `planet_date()` for labels; the safe pattern `dt = climt.planet_day() / 48`, then `interval = 2 * dt`, then `n_steps = round(run_for / dt)`.

Add the API page, the index entry and a `HISTORY.rst` entry (including Berger's units).

- [ ] **Step 6: Commit**

```bash
git add climt/_components/kepler_instellation climt/_components/__init__.py climt/__init__.py climt/_components/berger_solar_insolation.py tests/test_kepler_instellation.py tests/test_quantity_names.py docs/api/KeplerInstellation.qmd docs/api/index.qmd docs/user-guide/insolation.qmd HISTORY.rst
git commit -m "feat: KeplerInstellation, the star in the sky of any planet"
```

---

### Task 4: Coupling boundaries counted from the epoch

**Files:**
- Modify: `climt/_components/coupled_surface.py` (`_boundary_at_or_after`, constructor check, docstrings; remove `_DAY` if unused)
- Modify: `climt/_components/surfaces.py:52,121,196-198` (`Surface` interval check and docstring; import list)
- Modify: `HISTORY.rst`
- Test: `tests/test_coupled_surface.py`

**Interfaces:**
- Consumes: `epoch_for(time)` (Task 2).
- Produces: `_boundary_at_or_after(time, interval)` returns the first `epoch_for(time) + k·interval` at or after `time` (k an integer, possibly negative). `CoupledSurface` and `Surface` accept any positive `timedelta` interval. `surface_coupling.py:307` keeps calling it unchanged.

- [ ] **Step 1: Write the failing tests** in `tests/test_coupled_surface.py`

```python
@pytest.mark.parametrize("interval", [timedelta(minutes=30), timedelta(hours=1),
                                      timedelta(hours=3), timedelta(days=1)])
def test_day_divisor_boundaries_unchanged(interval):
    # 200 random times in 1990-2030 (seeded), datetime and cftime.DatetimeNoLeap:
    # _boundary_at_or_after equals the old midnight formula
    # (midnight + ceil((time - midnight) / interval) * interval)

def test_planet_day_interval_accepted():
    # load titan; interval = planet_day() / 24; CoupledSurface(<the file's usual component>, interval=interval)
    # constructs; with dt = interval / 8, stepping 8 calls from a boundary steps exactly once
```

Update `test_constructor_checks`: a non-divisor such as `timedelta(hours=7)` is now accepted; zero, negative and non-`timedelta` intervals are still refused.

- [ ] **Step 2: Run them to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_coupled_surface.py -v`
Expected: `test_planet_day_interval_accepted` and the updated `test_constructor_checks` FAIL; `test_day_divisor_boundaries_unchanged` passes before and after (it guards the change).

- [ ] **Step 3: Implement**

Rewrite `_boundary_at_or_after` with `epoch_for(time)` in place of midnight. Drop the divides-a-day condition in both constructors. Change both error messages to "interval must be a positive timedelta", and both docstrings to "boundaries fall on multiples of `interval` after 2000-01-01 00:00".

- [ ] **Step 4: Run the surface tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_coupled_surface.py tests/test_surfaces*.py tests/test_column_model*.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/coupled_surface.py climt/_components/surfaces.py tests/test_coupled_surface.py HISTORY.rst
git commit -m "feat(coupled-surface): any coupling interval, boundaries counted from the epoch"
```

---

### Task 5: Time in the compiled JAX models

**Files:**
- Modify: `climt/_core/column_model_jax.py` (`_run_scheduled_entry`, `run_physics_step`, `JaxColumnModel.initial_carry` and `_step`)
- Modify: `climt/_core/gcm_jax.py` (`JaxGCM.initial_carry` and `_step`)
- Modify: `climt/_core/compile.py` (`CompiledComponent.__call__` docstring: `time` is a datetime in numba models and seconds since the epoch, a float64 scalar, in JAX models)
- Modify: `docs/user-guide/compiled_models_jax.qmd` (a "Time inside compiled models" section), `HISTORY.rst`
- Test: `tests/test_column_model_jax.py`, `tests/test_build_gcm_jax.py`

**Interfaces:**
- Consumes: `seconds_since_epoch` (Task 2), `KeplerInstellation` (Task 3).
- Produces:
  - `_run_scheduled_entry(entry, raw, dt, step_index, params, cached, static_inputs, time)`, which passes `time` to `call_scheduled`.
  - `run_physics_step(..., dt, static_inputs, time)`, with `time` keyword-only and required.
  - Both carries gain `"time_seconds"`: `jnp.asarray(seconds_since_epoch(self.time), dtype=jnp.float64)`, computed when `initial_carry()` is called. Each `_step` passes `carry["time_seconds"]` and returns it plus `dt`.

- [ ] **Step 1: Write the failing tests**

In `tests/test_column_model_jax.py`:
```python
def test_kepler_instellation_matches_numba_column():
    # mars, one column at lat 20°, lon 0°; the same components built with backend="numba" and "jax";
    # dt = 1 h, 48 steps, record solar_zenith_angle and flux_adjustment_for_earth_sun_distance every step:
    # equal to 1e-10

def test_periodic_kepler_instellation_sees_its_step_time():
    # UpdateFrequencyWrapper(KeplerInstellation(), timedelta(hours=3)), dt = 1 h, 12 steps:
    # JAX record equals the numba record (constant within each 3-step window)

def test_time_carry_two_runs_equal_one():
    # run(24) then run(24) gives the same zenith record as run(48); carry["time_seconds"]
    # == seconds_since_epoch(start) + 48 * 3600
```
In `tests/test_build_gcm_jax.py`:
```python
def test_gcm_kepler_instellation_follows_time():
    # small GL grid (the file's _gcm_state helper) on trappist1e and mars with KeplerInstellation
    # among the diagnostics; 3 steps: solar_zenith_angle after step k equals the NumPy
    # component evaluated at start + k*dt, to 1e-10
```

- [ ] **Step 2: Run them to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_column_model_jax.py tests/test_build_gcm_jax.py -k "kepler or time_carry" -v`
Expected: FAIL (the JAX models pass no time, so `KeplerInstellation` gets `None`).

- [ ] **Step 3: Implement** the carry entry and the `time` threading in both models, plus the docstring and the docs section (from spec section *Time in the compiled JAX models*: the time is a number, the contract for components that read the time, and that the Earth components which read the time have no JAX version).

- [ ] **Step 4: Run the JAX test files to verify they pass and nothing else moved**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_column_model_jax.py tests/test_column_model_jax_gradients.py tests/test_build_gcm_jax.py tests/test_compile.py tests/test_compile_component_jax.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_core/column_model_jax.py climt/_core/gcm_jax.py climt/_core/compile.py tests/test_column_model_jax.py tests/test_build_gcm_jax.py docs/user-guide/compiled_models_jax.qmd HISTORY.rst
git commit -m "feat(jax): compiled JAX models carry the time and pass it to components"
```

---

### Task 6: Full suite and what moved

- [ ] **Step 1: Run the full suite**

Run the full-suite command from Global Constraints.
Expected: no failures beyond `debug_data/planet_time_baseline_failures.txt` (Task 0).

- [ ] **Step 2: Check the cached outputs**

Run: `git status tests/cached_component_output`, and look for failures in tests that use trappist1e or hot_jupiter (`tests/jax_cases.py` `PLANETS` includes trappist1e). Regenerate only the caches whose values moved because of TRAPPIST-1e's Ω. Record the size of the change: the largest relative change in each regenerated field.

- [ ] **Step 3: Commit, stating what moved**

```bash
git commit -am "test: regenerate caches moved by TRAPPIST-1e's derived rotation rate

TRAPPIST-1e's Ω is now 2π/orbital_period: <old> -> <new> s^-1 (<x> %).
Hot Jupiter's Ω moves by <y> (< 1e-7 relative). Earth results unchanged.
<list of regenerated caches and their largest relative change>"
```
If nothing moved, skip the commit and say so in the report.
