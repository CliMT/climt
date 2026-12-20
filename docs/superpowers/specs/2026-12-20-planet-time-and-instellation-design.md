# Planet time and a planet-generic instellation component

Date: 2026-12-20. Branch: `feature/planet-time` (worktree `.worktrees/planet-time`),
cut from `feature/jax-build` because this change wires time into its compiled
JAX models (see *Time in the compiled JAX models*). `feature/jax-build` does not
yet contain `develop`'s last 11 commits; the plan's first step merges `develop`
into this branch. This branch merges after `feature/jax-build`.

## Intent

Someone running a simulation thinks only about their own planet. If they ask for a
day or a year of simulation, they should get one day or one year of *that* planet:
a Titan day is 15.97 Earth days, a Mars year is 687 Earth days. Today every length
of time in climt is an Earth length: `timedelta(days=1)` is 86 400 s, the
aquaplanet suite runs "730 days" on every planet (about 46 Titan days), and the
only components that put the star in the sky (`Instellation`,
`BergerSolarInsolation`) know only Earth's orbit. So no planet but Earth has a
diurnal or seasonal cycle unless a script sets the zenith angle by hand
(`examples/aquaplanet/planets.py:set_instellation`).

This change gives climt the planet's day, the planet's year and the planet's sky,
all from the planet profile.

## What "day" means in climt, and what changes

The word does three jobs. Only the third becomes planetary.

1. **A unit.** `degK day^-1`, `mm day^-1`, the `* 86400.0` in CORK, Emanuel and
   Held–Suarez. Unchanged: the units library defines a day as 86 400 s, so these
   labels are already correct on any planet. sympl's `seconds_per_day` is filed
   under "planetary", which invites someone to set it per planet. That would make
   RRTMG and SOCRATES (which read it) report K per Titan day under a label the
   units library reads as K per 86 400 s, and disagree with CORK (which writes
   86400). No profile may set it (see *Profiles*).
2. **The clock.** `state["time"]` stays a datetime in SI seconds; `timedelta` stays
   Earth's. cftime has no calendar with a day other than 86 400 s, and sympl,
   xarray and netCDF output all assume one.
3. **The planet's day and year.** New: derived from the profile, offered as
   lengths of time (`timedelta`) and as a planet date for labels.

## Goals

- `climt.planet_day()` and `climt.planet_year()` return the active planet's day and
  year as `timedelta`s, so a user writes `run_for = 2 * climt.planet_year()` and
  `radiation_interval = climt.planet_day() / 48`.
- `climt.planet_date(time)` turns a model time into the planet's year, day and
  season (solar longitude), for plot labels and file names.
- A new component, `KeplerInstellation`, puts the star in the sky of any planet
  in a profile: diurnal cycle from the planet's rotation, seasons from its orbit,
  a fixed substellar point for a synchronously rotating planet.
- Every built-in profile states its orbit, with a source for every value.
- `CoupledSurface` accepts any coupling interval, so `planet_day() / 24` works on
  Titan (today the interval must divide 24 h).
- `KeplerInstellation` works inside the compiled JAX models (`build_gcm`, the
  JAX `build_column_model`), so they get the diurnal and seasonal cycle too.

## Non-goals

- A planet calendar for `state["time"]` itself, or planet dates on the saved time
  axis. Decided: lengths of time only; this may come later.
- Replacing `Instellation` or `BergerSolarInsolation`. Decided: they stay for
  real-date Earth runs (AMIP needs the Sun where it actually was) and paleo runs
  (Berger's time-varying orbit). `KeplerInstellation` holds the orbit fixed.
- A diurnal-mean mode. `flux_adjustment_for_earth_sun_distance` is a scalar
  (RRTMG reads it with `.item()`), so it cannot carry a per-latitude daylight
  fraction; a diurnal-mean mode needs a different interface and is left out.
- Eclipses (Titan behind Saturn), ring shadows, libration of a moon about its
  planet, precession of the orbit.
- Switching the aquaplanet suite or the column examples to the new helpers and
  component. Their results would move; that is a separate change for the people
  running them.

## Anti-goals

- A second value for any constant, or a second name for a quantity that has one.
- A component that is Earth's by default: `KeplerInstellation` reads every orbit
  value from the registry when it is built, so loading a profile changes it.
- Earth results moving. Nothing that runs today changes its output, except
  TRAPPIST-1e's and the hot Jupiter's rotation rate (see *Synchronous rotation*),
  which the commit message must state with its size.

## Approaches considered

1. **The orbit as constants in each profile (chosen).** An `[orbit]` section in
   each profile holds the orbital period, obliquity, eccentricity, longitude of
   perihelion and two epoch phases as sympl constants, like
   `planetary_rotation_rate`. `KeplerInstellation` reads them with
   `get_constant` when built (AGENTS.md); the helpers read the same constants.
   One source, and loading a profile changes everything at once. The cost is a
   fixed orbit for the run, which is Berger's job anyway.
2. **The orbit as state fields.** Scalar registry fields filled from the profile;
   the component reads them from the state, and Berger could later feed it a
   time-varying orbit. Rejected: the helpers are called before any state exists,
   so they would still need the profile's values, splitting the source in two,
   and it puts constants in the state.
3. **The orbit as constructor keywords.** Rejected: AGENTS.md forbids physical
   constants as keywords, and a loaded profile would not reach the component.

## Design

### Profiles

Each built-in profile gets an `[orbit]` section. Values are `{value, units}`
tables like the rest, so the existing loader turns them into sympl constants.

| Constant | Units | Meaning |
|---|---|---|
| `orbital_period` | `day` | One orbit around the star, i.e. the planet's year. For a moon, its host planet's orbit around the star. |
| `obliquity` | `degrees` | Angle between the spin axis and the orbit normal. |
| `eccentricity` | `dimensionless` | Orbit eccentricity. |
| `longitude_of_perihelion` | `degrees` | Solar longitude L_s of perihelion: the star's longitude, seen from the planet and measured from the northern spring equinox, when the planet is at perihelion. This is 180° plus the heliocentric ϖ that Berger uses (Earth: 282.9°, Berger's ϖ is 102.9°). |
| `solar_longitude_at_epoch` | `degrees` | L_s at the planet-time epoch. |
| `subsolar_longitude_at_epoch` | `degrees` (east positive; sympl cannot convert `degrees_east` to radians) | Longitude of the subsolar point at the epoch. |

and optionally `synchronous_rotation = true` (a plain boolean, like
`[condensible] species`).

`obliquity` and `eccentricity` are also `BergerSolarInsolation` diagnostics,
where they are the time-varying values of the same quantities. One quantity, one
name: they keep it. Berger labels `eccentricity` in radians; fix it to
`dimensionless` in this change.

"Solar" means the host star throughout, as in `solar_zenith_angle`.

**Values.** The builder sources each value and writes the source in the TOML
(`# Source: …`) and in the multiplanet docs. Expected values, to be checked
against the sources:

| Profile | `orbital_period` (day) | `obliquity` | `eccentricity` | `longitude_of_perihelion` | epoch phases | synchronous |
|---|---|---|---|---|---|---|
| earth | 365.24219 (tropical year, so seasons stay on the Gregorian calendar) | 23.44° | 0.0167 | 282.9° | real, at 2000-01-01 00:00 UTC, taken from `Instellation`'s kernel at that instant (L_s ≈ 280°, subsolar ≈ 180.75° E: the Sun crosses Greenwich at about 12:03 UT on 1 January) | no |
| mars | 686.98 | 25.19° | 0.0934 | 251.0° | real, from Allison & McEwen (2000) | no |
| titan | 10 759.22 (Saturn's orbit) | 26.73° | 0.0565 | ≈ 279° | real if a published Saturn ephemeris gives them, else L_s 0°, subsolar 180° | no (it is synchronous with Saturn, not with its orbit around the Sun; Ω stays 4.56e-6 s⁻¹) |
| trappist1e, trappist1e_hab2 | 6.1 (Fauchez et al. 2020, THAI Table 1; Agol et al. 2021 reports 6.101013 ± 0.000035 d) | 0° | 0 | 0° | L_s 0°, subsolar 180° | yes |
| hot_jupiter | 2π / 2.06e-5 s⁻¹ = 3.5301967 (generic planet: the period is chosen from its Ω, to enough digits that Ω moves by less than 1e-7 relative) | 0° | 0 | 0° | L_s 0°, subsolar 180° | yes |

Subsolar 180° at the epoch matches the substellar point the aquaplanet suite
already uses (`cos z = cos φ cos(λ − π)`).

**Earth before any profile is loaded.** climt does not load `earth.toml` at
import; Earth's values come from sympl and `CLIMT_CONSTANTS`. Earth's six orbit
constants go into `CLIMT_CONSTANTS` (as `reference_air_temperature`, Earth's
value, already does), and `earth.toml` states them too, as it already restates
Earth's g, radius and Ω. The style-refactor plan, which makes `earth.toml` the
one source, collapses this later.

**A profile with no `[orbit]`** (custom and test profiles today) still loads.
The loader records that the active profile has no orbit and clears the
previous profile's orbit from its active state, and `planet_day()`,
`planet_year()`, `planet_date()` and `KeplerInstellation` raise an error naming
the missing section, rather than silently using Earth's or the last planet's
orbit. With no profile loaded at all, Earth's orbit from `CLIMT_CONSTANTS` is
the active one. (Builder's call; refusing such profiles would break existing
user and test profiles, and the style-refactor plan makes every profile
authoritative later.)

**`stellar_irradiance`.** Not part of this change. No profile states it today;
the aquaplanet scripts set it. `KeplerInstellation`'s `solar_insolation` reads
the same constant the shortwave schemes read, so it is always consistent with
them. Putting sourced S₀ values in the profiles is already in the
style-refactor plan (accepted 2026-12-16), where moving results is expected.

**`seconds_per_day`.** The loader refuses a profile that sets it, with a message
saying it is a unit conversion, not a planet's day, and pointing to
`climt.planet_day()`.

### Synchronous rotation

For a synchronously rotating planet, Ω equals the orbital mean motion
n = 2π/`orbital_period` exactly, and the solar day is infinite. The profiles
store Ω rounded (TRAPPIST-1e's 1.19e-5 s⁻¹ against n = 1.19216e-5 s⁻¹), which
would give a solar day of 2π/(Ω − n) ≈ −8 Earth years. So:

- A profile with `synchronous_rotation = true` must not state
  `planetary_rotation_rate`; the loader derives Ω = 2π/`orbital_period`, as it
  derives condensible constants (`derive_condensible_constants`). A profile that
  states both is refused.
- The loader records the flag in its active-profile state (as it records the
  condensible), restores it on `reset_atmospheric_properties()`, and exposes it
  to the helpers.
- TRAPPIST-1e's Ω moves from 1.19e-5 to 1.19216e-5 s⁻¹ (+0.18 %). The hot Jupiter's
  period is chosen from its Ω to 8 digits, so its Ω moves by less than 1e-7
  relative. State both in the commit message.

### Planet time helpers

New module `climt/_core/planet_time.py`, exported from `climt`:

- `EPOCH`: 2000-01-01 00:00, built in the calendar of the time it is compared
  with (`type(time)(2000, 1, 1)`), so cftime calendars work as they do today in
  `CoupledSurface`. The planet-time epoch: the time climt's
  initial state already uses. Planet time counts from it, not from the start of
  a run, so a restarted run keeps counting the same way.
- `planet_year() -> timedelta`: `orbital_period`, rounded to whole seconds.
- `planet_day() -> timedelta`: rounded to whole seconds; the mean solar day, 2π / |Ω − n| with
  n = 2π/`orbital_period` (a negative Ω, for a retrograde rotator, gives the right
  answer). For a synchronous rotator, the rotation period 2π/Ω, which equals
  the year: a "day" on TRAPPIST-1e is 6.1 Earth days. Earth gives 86 401.4 s,
  not 86 400 s, because sympl rounds Earth's Ω to 7.292e-5 s⁻¹ (the measured
  7.2921159e-5 gives 86 400.0 s); Ω is not changed here, since every Earth run
  would move. Mars gives 88 778 s.
- `planet_date(time) -> PlanetDate`: a small frozen dataclass with
  `year: int` (whole orbits since the epoch, floor, so negative before 2000),
  `day: float` (solar days since the start of that year) and
  `solar_longitude: float` (L_s in degrees, from the same Kepler solution the
  component uses). `str()` gives e.g. `"year 3, day 12.4, Ls 87°"`. Years count
  from the epoch, not from an equinox; L_s is there for the season.

Rounding: a `timedelta` holds whole microseconds, so `planet_day() / 24` and
`planet_day() / 48` round separately and the second need not divide the first.
The docs show the safe pattern: choose the timestep first
(`dt = climt.planet_day() / 48`) and build every longer interval and the run
length as whole multiples of it (`interval = 2 * dt`,
`n_steps = round(run_for / dt)`).

All three read the registry each time they are called, so they follow the
profile that is loaded now. They accept a `datetime` or a cftime datetime.

### The Kepler solution

Shared by the helpers and the component, in `planet_time.py` (numba kernel plus
a JAX twin, see *Kernels*). With t the time since the epoch in seconds,
n = 2π/P, e the eccentricity, ε the obliquity, L_p the longitude of perihelion:

1. The epoch's orbital position: ν₀ = L_s,epoch − L_p, converted to the
   eccentric anomaly E₀ = 2 atan(√((1−e)/(1+e)) tan(ν₀/2)) and the mean anomaly
   M₀ = E₀ − e sin E₀.
2. The mean anomaly now: M = M₀ + n t. Solve Kepler's equation E − e sin E = M by
   Newton iteration (converges in a few steps for e < 0.3; fixed iteration count
   so the JAX version stays traceable).
3. True anomaly ν from E; the star's solar longitude L_s = ν + L_p; the distance
   r/a = 1 − e cos E.
4. Declination: sin δ = sin ε sin L_s. Right ascension of the star:
   α = atan2(cos ε sin L_s, cos L_s).
5. Subsolar longitude: λ_ss = λ_ss,epoch − Ω t + (α − α₀), where α₀ is α at the
   epoch. The planet turns east at Ω; the star moves east along the sky with α.
   For a synchronous rotator on a circular orbit, α − α₀ = n t = Ω t and the
   subsolar point stays put. With e ≠ 0 it librates, which is the right physics.
6. At a column with latitude φ and longitude λ: hour angle h = λ − λ_ss, and
   cos z = sin φ sin δ + cos φ cos δ cos h.

This keeps the equation of time (true, not mean, solar time), so Earth's
`KeplerInstellation` agrees with `Instellation` closely (see *Tests*).

### `KeplerInstellation`

A `DiagnosticComponent` in `climt/_components/kepler_instellation/`.

- Inputs: `latitude`, `longitude` (as `Instellation`), and `state["time"]`.
- Diagnostics:
  - `solar_zenith_angle` (radians, `["*"]`): arccos of cos z, clamped to π/2 on
    the night side, the convention `Instellation` uses.
  - `flux_adjustment_for_earth_sun_distance` (scalar): (a/r)². It is the name
    the shortwave schemes read; the name stays even though it is Earth's
    (AGENTS.md: use the existing name).
  - `solar_insolation` (W m⁻², `["*"]`): S₀ (a/r)² max(cos z, 0), with S₀ =
    `stellar_irradiance`, the name Berger already writes. A diagnostic for
    plots; the shortwave schemes do not read it.
- Constructor: no physical constants. It reads the six orbit constants and Ω
  with `get_constant` when built and passes them to the kernel. It does not
  need the synchronous flag: with Ω = n, step 5 already holds the subsolar
  point still.
- Docstring and a docs page (`docs/user-guide/insolation.qmd` gets a section;
  `docs/api/KeplerInstellation.qmd`): the geometry above, when to use which of
  the three components, and that the orbit is fixed for the run.

### `CoupledSurface` intervals

Today `_boundary_at_or_after` aligns coupling boundaries to midnight, so the
interval must divide 24 h. Change it to align boundaries to `EPOCH`: boundary k
is `EPOCH + k · interval`. Any positive interval is then allowed (the
atmosphere's timestep must still divide it, as now). Because `EPOCH` is a
midnight, every interval that divides 24 h gives the same boundaries as today,
so existing runs are bit-identical; a test checks this. Update the error message
and docstring.

### Kernels

numba kernel in the usual `jit_compile` form (as `Instellation`), and a JAX twin,
so `build_gcm` (JAX-only) can use the component. Parity test between the two.

### Time in the compiled JAX models

On `feature/jax-build`, a compiled component already takes the time:
`CompiledComponent.__call__(raw, timestep=None, time=None, xp=np)` puts `time` in
`state["time"]` before `array_call`, and `schedule.call_scheduled` passes it on.
The numba `ColumnModel` passes the real datetime (`column_model.py`). The JAX
models pass nothing: `column_model_jax._run_scheduled_entry` calls
`call_scheduled(..., xp=jnp)` with no time, and neither `JaxColumnModel` nor
`JaxGCM` keeps one in its scan carry. A datetime cannot be traced, so:

- **The time in a compiled JAX model is a number:** seconds since `EPOCH`, a
  float64 scalar. (Float64 resolves 1e-6 s at 3e10 s, about a thousand Earth
  years, and climt's JAX models already require x64.)
- **The carry holds it.** `initial_carry()` of `JaxColumnModel` and `JaxGCM` gets
  `"time_seconds": (self.time − EPOCH).total_seconds()`, computed when
  `initial_carry` is called (so a fresh carry after `run()` starts from the
  advanced `self.time`). Each `_step` passes `carry["time_seconds"]` (the time at
  the start of the step, as the numba model passes `self.time`) and returns it
  plus `dt`.
- **It reaches every scheduled entry.** `run_physics_step` and
  `_run_scheduled_entry` take a `time` argument and pass it to `call_scheduled`.
  A component that ignores `state["time"]` sees no change; a periodic entry
  (`every > 1`) gets the time of the step it actually runs on.
- **The contract for time-reading components:** a component whose kernel reads
  `state["time"]` under JAX must accept seconds since `EPOCH`.
  `KeplerInstellation.array_call` accepts both: a datetime or cftime datetime is
  converted to seconds since `EPOCH` on the host, a number is used as it is. The
  Earth components that read the time (`Instellation`, `BergerSolarInsolation`,
  `DataOcean`, RRTMG) have no JAX version and are untouched; under JAX they got
  `None` before and would get a tracer now, failing either way, so nothing that
  works today breaks.
- **Document it** in `docs/user-guide/compiled_models_jax.qmd` and in
  `CompiledComponent.__call__`'s docstring.

Tests: a JAX column and a small `build_gcm` run with `KeplerInstellation` match
the numba column model's `solar_zenith_angle` step by step; `time_seconds`
advances by `dt` per step and survives `run()` called twice (same result as one
run of the summed length); a periodic `KeplerInstellation` (radiation every N
steps) sees the time of the step it runs on.

## Tests

- **Helpers.** Earth: `planet_day()` within 2 s of 86 400 s (86 401.4 s, see
  *Planet time helpers*), `planet_year()`
  equal to 365.24219 days. Mars: day 88 778 ± 5 s. Titan: day 15.97 ± 0.01 Earth
  days. TRAPPIST-1e: day equals year. `planet_date` round-trips: the date of
  `EPOCH + 3·planet_year() + 12.4·planet_day()` is year 3, day 12.4 (circular
  orbit) and its L_s matches the Kepler solution. Loading and resetting a profile
  changes and restores all of them.
- **Loader.** Refuses `seconds_per_day`; refuses a synchronous profile that
  states Ω; derives Ω for a synchronous one; every built-in profile has a
  complete `[orbit]`.
- **Earth against `Instellation`.** Over one year at hourly steps on a coarse
  grid, with Ω set to the measured 7.2921159e-5 s⁻¹ for this test only (sympl's
  rounded 7.292e-5 drifts the subsolar point 2.1° in a year, cos z error ≈ 0.04),
  `KeplerInstellation` with Earth's constants and `Instellation` agree in cos z
  to a bound the test states (expected well under 0.01; the differences are the
  fixed orbit and the simpler ephemeris). This test could fail and would mean
  the epoch phases or the sign of step 5 are wrong.
- **Geometry.** Subsolar point fixed over a year for TRAPPIST-1e; cos z = 1 at
  the subsolar point; daily-mean insolation at the equator and poles at the
  solstices matches the textbook formula Q = (S₀/π)(a/r)²(h₀ sin φ sin δ +
  cos φ cos δ sin h₀); declination reaches ±ε at the solstices.
- **Energy.** Global-mean `solar_insolation` over one year equals
  S₀ / (4 √(1 − e²)) to round-off of the quadrature.
- **Kernels.** numba and JAX agree to round-off.
- **CoupledSurface.** Boundaries for intervals dividing 24 h unchanged; an
  interval of `planet_day()/24` on Titan accepted and stepped.
- **Names.** `tests/test_quantity_names.py`: `KeplerInstellation` writes what
  RRTMG, CORK and SOCRATES shortwave read (extend
  `test_both_insolation_components_feed_shortwave_radiation`).
- Full suite as AGENTS.md states; cached outputs should not move except where
  TRAPPIST-1e's Ω enters a cached test.

## Docs and history

- `docs/user-guide/insolation.qmd`: new section, plus a short "time on other
  planets" note: the clock and the `day` unit are SI; use `planet_day()` /
  `planet_year()` for run lengths; `planet_date()` for labels.
- Multiplanet docs: the orbit table with sources.
- `HISTORY.rst`: the new constants, helpers and component; Berger's
  eccentricity units; `CoupledSurface` intervals; TRAPPIST-1e's Ω.

## Left to the builder

- Exact sourced values and their citations (Zotero where available).
- Newton iteration count and the starting guess for Kepler's equation.
- `PlanetDate` formatting details beyond the example.
- How the loader exposes the synchronous flag (a function beside
  `get_active_condensible`).

## Follow-ups (not this change)

- JAX versions of the Earth time-reading components, which would then take the
  seconds-since-`EPOCH` time.
- Switch the aquaplanet suite and `examples/*_column_*.py` (Titan's column uses
  `DAYS_PER_YEAR = 365`) to `planet_year()` / `planet_day()` and, where wanted,
  `KeplerInstellation`.
- A diurnal-mean mode, with an interface that carries the daylight fraction.
- Planet dates on the saved time axis.
