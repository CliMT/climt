"""Tests for climt._core.planet_time and public planet-time helpers."""
from contextlib import contextmanager
from datetime import datetime, timedelta
import math

import numpy as np
import pytest

import climt
from climt import (
    PlanetDate,
    load_atmospheric_properties,
    planet_date,
    planet_day,
    planet_year,
    reset_atmospheric_properties,
)
from climt._core.planet_time import (
    Orbit,
    OrbitNotDefinedError,
    _solar_day_seconds,
    epoch_for,
    seconds_since_epoch,
    star_position,
)
from tests.profile_text import complete

EPOCH = datetime(2000, 1, 1)
BUILTIN_PROFILES = (
    "earth",
    "mars",
    "titan",
    "trappist1e",
    "trappist1e_hab2",
    "hot_jupiter",
)


@contextmanager
def _active_profile(name_or_path):
    load_atmospheric_properties(name_or_path)
    try:
        yield
    finally:
        reset_atmospheric_properties()


def test_earth_day_and_year():
    assert abs(planet_day().total_seconds() - 86400.0) < 2.0  # 86401.4 s from sympl's rounded Ω
    assert planet_year() == timedelta(seconds=round(365.24219 * 86400))


@pytest.mark.parametrize(
    "name, seconds, tol",
    [
        ("mars", 88778.0, 5.0),
        ("titan", 15.97 * 86400, 0.01 * 86400),
    ],
)
def test_planet_days(name, seconds, tol):
    with _active_profile(name):
        assert planet_day().total_seconds() == pytest.approx(seconds, abs=tol)


def test_synchronous_day_is_the_year():
    with _active_profile("trappist1e"):
        assert planet_day() == planet_year()


@pytest.mark.parametrize("name", BUILTIN_PROFILES)
def test_days_are_whole_seconds(name):
    with _active_profile(name):
        assert planet_day().microseconds == 0 and planet_year().microseconds == 0


def test_retrograde_day_is_positive(tmp_path):
    profile = tmp_path / "venus_like.toml"
    profile.write_text(
        complete("""
[planetary]
planetary_rotation_rate = { value = -2.99e-7, units = "s^-1" }

[orbit]
orbital_period = { value = 224.7, units = "day" }
obliquity = { value = 0.0, units = "degrees" }
eccentricity = { value = 0.0, units = "dimensionless" }
longitude_of_perihelion = { value = 0.0, units = "degrees" }
solar_longitude_at_epoch = { value = 0.0, units = "degrees" }
subsolar_longitude_at_epoch = { value = 180.0, units = "degrees" }
"""),
        encoding="utf-8",
    )
    with _active_profile(str(profile)):
        day_s = planet_day().total_seconds()
        assert day_s > 0.0
        assert day_s / 86400.0 == pytest.approx(116.75, abs=0.05)

        orbit = Orbit.from_registry()
        times = np.linspace(0.0, 1000.0, 11)
        subsolar = [star_position(float(t), orbit)[1] for t in times]
        assert np.all(np.diff(subsolar) > 0.0)


def test_planet_date_round_trip():
    with _active_profile("trappist1e"):
        t_time = EPOCH + 3 * planet_year() + 0.4 * planet_day()
        d = planet_date(t_time)
        assert d.year == 3
        assert d.day == pytest.approx(0.4, abs=1e-12)
        expected_ls = math.degrees(
            star_position(seconds_since_epoch(t_time), Orbit.from_registry())[2]
        ) % 360.0
        assert d.solar_longitude == pytest.approx(expected_ls, abs=1e-12)

    with _active_profile("mars"):
        orbit = Orbit.from_registry()
        # Rounded timedelta round-trip (Mars solar day is 88777.9813 s vs 88778 s)
        t_rounded = EPOCH + 2 * planet_year() + 12.4 * planet_day()
        d_rounded = planet_date(t_rounded)
        assert d_rounded.year == 2
        assert d_rounded.day == pytest.approx(12.4, abs=1e-4)
        expected_ls_rounded = math.degrees(
            star_position(seconds_since_epoch(t_rounded), orbit)[2]
        ) % 360.0
        assert d_rounded.solar_longitude == pytest.approx(expected_ls_rounded, abs=1e-12)

        # Exact unrounded seconds round-trip (datetime.timedelta quantizes to 1 us,
        # which is 0.5e-6 / 88778 ~= 5.6e-12 Mars days).
        n = 2.0 * math.pi / orbit.period
        exact_day_s = 2.0 * math.pi / abs(orbit.rotation_rate - n)
        t_exact = EPOCH + timedelta(seconds=2 * orbit.period + 12.4 * exact_day_s)
        d_exact = planet_date(t_exact)
        assert d_exact.year == 2
        expected_day_exact = (seconds_since_epoch(t_exact) - 2 * orbit.period) / exact_day_s
        assert d_exact.day == pytest.approx(expected_day_exact, abs=1e-12)
        assert d_exact.day == pytest.approx(12.4, abs=1e-11)


def test_planet_date_str_formatting():
    assert str(PlanetDate(year=3, day=12.4, solar_longitude=87.2)) == "year 3, day 12.4, Ls 87°"
    assert str(PlanetDate(year=3, day=12.44, solar_longitude=359.6)) == "year 3, day 12.4, Ls 0°"


def test_planet_date_before_epoch():
    assert planet_date(datetime(1999, 1, 1)).year == -1


def test_cftime_noleap_time_accepted():
    cftime = pytest.importorskip("cftime")
    t = cftime.DatetimeNoLeap(2001, 1, 1)
    assert epoch_for(t) == cftime.DatetimeNoLeap(2000, 1, 1)
    assert seconds_since_epoch(t) == 365 * 86400
    d = planet_date(t)
    assert isinstance(d, PlanetDate)
    assert d.year == 0


def test_kepler_at_true_anomaly_180():
    e = 0.3
    perihelion = 1.2
    solar_longitude_epoch = perihelion + math.pi
    orbit = Orbit(
        period=100.0 * 86400.0,
        obliquity=math.radians(23.5),
        eccentricity=e,
        perihelion=perihelion,
        solar_longitude_epoch=solar_longitude_epoch,
        subsolar_longitude_epoch=math.pi,
        rotation_rate=7.0e-5,
        synchronous=False,
    )
    dec, subsolar, ls, distance_factor = star_position(0.0, orbit)
    assert all(np.isfinite(val) for val in (dec, subsolar, ls, distance_factor))
    assert float(ls) == pytest.approx(solar_longitude_epoch, abs=1e-12)
    assert float(distance_factor) == pytest.approx(1.0 / (1.0 + e) ** 2, abs=1e-12)


def test_declination_reaches_obliquity():
    with _active_profile("mars"):
        orbit = Orbit.from_registry()
        times = np.linspace(0.0, orbit.period, 4000, endpoint=False)
        declination = np.array([star_position(float(t), orbit)[0] for t in times])
        assert np.max(declination) == pytest.approx(math.radians(25.19), abs=1e-4)
        assert np.min(declination) == pytest.approx(-math.radians(25.19), abs=1e-4)


def test_mean_distance_factor():
    with _active_profile("mars"):
        orbit = Orbit.from_registry()
        times = np.linspace(0.0, orbit.period, 20000, endpoint=False)
        distance_factor = star_position(times, orbit)[3]
        expected = 1.0 / math.sqrt(1.0 - orbit.eccentricity ** 2)
        assert np.mean(distance_factor) == pytest.approx(expected, rel=1e-5)


def test_no_orbit_raises(tmp_path):
    profile = tmp_path / "no_orbit.toml"
    profile.write_text(
        complete("""
[planetary]
gravitational_acceleration = { value = 9.81, units = "m/s^2" }
"""),
        encoding="utf-8",
    )
    with _active_profile(str(profile)):
        for fn in (planet_day, planet_year, lambda: planet_date(EPOCH)):
            with pytest.raises(OrbitNotDefinedError, match=r"\[orbit\]") as exc_info:
                fn()
            assert "no_orbit" in str(exc_info.value)


def test_undefined_solar_day_raises_value_error(tmp_path):
    period_s = 10.0 * 86400.0
    mean_motion = 2.0 * math.pi / period_s
    profile = tmp_path / "unsync_locked.toml"
    profile.write_text(
        complete(f"""
[planetary]
planetary_rotation_rate = {{ value = {mean_motion!r}, units = "s^-1" }}

[orbit]
orbital_period = {{ value = {period_s!r}, units = "s" }}
obliquity = {{ value = 0.0, units = "degrees" }}
eccentricity = {{ value = 0.0, units = "dimensionless" }}
longitude_of_perihelion = {{ value = 0.0, units = "degrees" }}
solar_longitude_at_epoch = {{ value = 0.0, units = "degrees" }}
subsolar_longitude_at_epoch = {{ value = 180.0, units = "degrees" }}
"""),
        encoding="utf-8",
    )
    with _active_profile(str(profile)):
        for fn in (planet_day, lambda: planet_date(EPOCH)):
            with pytest.raises(ValueError, match="synchronous_rotation = true"):
                fn()

    sync_zero = Orbit(
        period=period_s,
        obliquity=0.0,
        eccentricity=0.0,
        perihelion=0.0,
        solar_longitude_epoch=0.0,
        subsolar_longitude_epoch=math.pi,
        rotation_rate=0.0,
        synchronous=True,
    )
    with pytest.raises(ValueError, match="planetary_rotation_rate == 0"):
        _solar_day_seconds(sync_zero)

    non_sync_zero = Orbit(
        period=period_s,
        obliquity=0.0,
        eccentricity=0.0,
        perihelion=0.0,
        solar_longitude_epoch=0.0,
        subsolar_longitude_epoch=math.pi,
        rotation_rate=0.0,
        synchronous=False,
    )
    assert _solar_day_seconds(non_sync_zero) == pytest.approx(period_s, rel=1e-12)


def test_public_exports():
    for name in ("planet_day", "planet_year", "planet_date", "PlanetDate"):
        assert hasattr(climt, name)


@pytest.mark.parametrize(
    "field, bad_value",
    [
        ("period", 0.0),
        ("period", -100.0),
        ("period", math.nan),
        ("period", math.inf),
        ("eccentricity", -0.01),
        ("eccentricity", 1.0),
        ("eccentricity", 1.2),
        ("eccentricity", math.nan),
        ("eccentricity", math.inf),
        ("obliquity", math.nan),
        ("perihelion", math.inf),
        ("solar_longitude_epoch", -math.inf),
        ("subsolar_longitude_epoch", math.nan),
        ("rotation_rate", math.inf),
    ],
)
def test_orbit_domain_validation(field, bad_value):
    kwargs = dict(
        period=86400.0,
        obliquity=0.0,
        eccentricity=0.0,
        perihelion=0.0,
        solar_longitude_epoch=0.0,
        subsolar_longitude_epoch=math.pi,
        rotation_rate=7.0e-5,
        synchronous=False,
    )
    kwargs[field] = bad_value
    with pytest.raises(ValueError, match=field):
        Orbit(**kwargs)


@pytest.mark.jax
def test_numpy_and_jax_agree():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    for name in ("mars", "trappist1e"):
        with _active_profile(name):
            orbit = Orbit.from_registry()
            times = np.linspace(0.0, 2.5 * orbit.period, 50)
            jit_pos = jax.jit(lambda t: star_position(t, orbit, xp=jnp))
            for t in times:
                np_out = star_position(float(t), orbit, xp=np)
                jax_out = jit_pos(jnp.asarray(t))
                for ref, got in zip(np_out, jax_out):
                    assert isinstance(got, jax.Array)
                    np.testing.assert_allclose(np.asarray(got), ref, rtol=1e-12, atol=1e-12)


def _almanac_sun(date):
    """Declination and subsolar longitude (degrees) at noon UTC, from the
    Astronomical Almanac's low-precision formulae for the Sun."""
    n = (date - datetime(2000, 1, 1, 12)).total_seconds() / 86400.0
    mean_longitude = 280.460 + 0.9856474 * n
    anomaly = math.radians(357.528 + 0.9856003 * n)
    ecliptic = math.radians(
        mean_longitude + 1.915 * math.sin(anomaly) + 0.020 * math.sin(2.0 * anomaly))
    obliquity = math.radians(23.439 - 0.0000004 * n)
    right_ascension = math.degrees(math.atan2(
        math.cos(obliquity) * math.sin(ecliptic), math.cos(ecliptic)))
    declination = math.degrees(math.asin(math.sin(obliquity) * math.sin(ecliptic)))
    # At 12 UTC the subsolar longitude is minus the equation of time, RA - L.
    longitude = (right_ascension - mean_longitude + 180.0) % 360.0 - 180.0
    return declination, longitude


def test_subsolar_longitude_keeps_calendar_time():
    with _active_profile("earth"):
        orbit = Orbit.from_registry()
        for year in range(2000, 2015):
            for month in range(1, 13):
                date = datetime(year, month, 1, 12)
                dec, subsolar, _, _ = star_position(seconds_since_epoch(date), orbit)
                expected_dec, expected_lon = _almanac_sun(date)
                assert math.degrees(dec) == pytest.approx(expected_dec, abs=0.1), date
                error = (math.degrees(subsolar) - expected_lon + 180.0) % 360.0 - 180.0
                assert abs(error) < 0.5, (date, error)
