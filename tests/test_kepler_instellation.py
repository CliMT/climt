"""Tests for climt.KeplerInstellation."""
from contextlib import contextmanager
from datetime import datetime, timedelta
import math

import numpy as np
import pytest
import sympl

import climt
from climt import (
    KeplerInstellation,
    get_default_state,
    load_atmospheric_properties,
    planet_day,
    planet_year,
    reset_atmospheric_properties,
)
from climt._core.planet_time import (
    Orbit,
    OrbitNotDefinedError,
    seconds_since_epoch,
    star_position,
)
from tests.profile_text import complete

EPOCH = datetime(2000, 1, 1)


@contextmanager
def _active_profile(name_or_path):
    load_atmospheric_properties(name_or_path)
    try:
        yield
    finally:
        reset_atmospheric_properties()


@contextmanager
def _temporary_constant(name, value, units):
    prev = sympl.get_constant(name, units)
    sympl.set_constant(name, value, units)
    try:
        yield
    finally:
        sympl.set_constant(name, prev, units)


def test_trappist_substellar_point_fixed():
    with _active_profile("trappist1e"):
        comp = KeplerInstellation()
        lats = np.arange(-90.0, 91.0, 5.0)
        lons = np.arange(0.0, 360.0, 5.0)
        lon_2d, lat_2d = np.meshgrid(lons, lats)
        sub_idx = (np.where(lats == 0.0)[0][0], np.where(lons == 180.0)[0][0])
        s0 = sympl.get_constant("stellar_irradiance", "W/m^2")
        year_s = planet_year().total_seconds()

        for k in range(12):
            t = EPOCH + timedelta(seconds=year_s * k / 12.0)
            out = comp.array_call(
                {"latitude": lat_2d, "longitude": lon_2d, "time": t}
            )
            zenith = out["solar_zenith_angle"]
            cos_z_sub = math.cos(float(zenith[sub_idx]))
            assert cos_z_sub == pytest.approx(1.0, abs=1e-12)
            assert np.unravel_index(np.argmin(zenith), zenith.shape) == sub_idx
            assert float(out["flux_adjustment_for_earth_sun_distance"]) == pytest.approx(
                1.0, abs=1e-12
            )
            assert float(out["solar_insolation"][sub_idx]) == pytest.approx(
                s0, rel=1e-12
            )


def test_earth_matches_instellation():
    # sympl stores Earth's rotation rate rounded to 7.292e-5 s^-1, which drifts
    # ~2.1 deg over a year; use the measured sidereal rate for this test only.
    with _temporary_constant("planetary_rotation_rate", 7.2921159e-5, "s^-1"):
        kepler = KeplerInstellation()
        inst = climt.Instellation()
        lats = np.arange(-90.0, 91.0, 10.0)
        lons = np.arange(0.0, 360.0, 20.0)
        lon_2d, lat_2d = np.meshgrid(lons, lats)

        max_diff = 0.0
        t = EPOCH
        end = datetime(2000, 12, 31, 23, 0)
        step = timedelta(hours=1)
        while t <= end:
            state = {"latitude": lat_2d, "longitude": lon_2d, "time": t}
            cos_k = np.cos(kepler.array_call(state)["solar_zenith_angle"])
            cos_i = np.cos(inst.array_call(state)["solar_zenith_angle"])
            diff = float(np.max(np.abs(cos_k - cos_i)))
            if diff > max_diff:
                max_diff = diff
            t += step

        assert max_diff < 0.01, f"max |cos z_kepler - cos z_instellation| = {max_diff}"


def test_daily_mean_insolation_matches_formula():
    with _active_profile("earth"):
        comp = KeplerInstellation()
        orbit = Orbit.from_registry()
        s0 = sympl.get_constant("stellar_irradiance", "W/m^2")
        lats = np.array([-80.0, -40.0, 0.0, 40.0, 80.0])
        lons = np.zeros_like(lats)
        t0 = datetime(2000, 6, 21)
        day_s = planet_day().total_seconds()
        n_steps = 288

        total = np.zeros_like(lats)
        for i in range(n_steps):
            t = t0 + timedelta(seconds=day_s * i / n_steps)
            out = comp.array_call({"latitude": lats, "longitude": lons, "time": t})
            total += out["solar_insolation"]
        daily_mean = total / n_steps

        t_mid = seconds_since_epoch(t0) + 0.5 * day_s
        dec, _, _, dist_factor = star_position(t_mid, orbit)
        phi = np.deg2rad(lats)
        h0 = np.arccos(np.clip(-np.tan(phi) * np.tan(dec), -1.0, 1.0))
        expected = (
            (s0 / np.pi)
            * dist_factor
            * (h0 * np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.sin(h0))
        )

        for q_got, q_exp in zip(daily_mean, expected):
            if q_exp < 100.0:
                assert abs(q_got - q_exp) < 1.0
            else:
                assert q_got == pytest.approx(q_exp, rel=0.01)


def test_global_mean_insolation_is_a_quarter():
    with _active_profile("mars"):
        comp = KeplerInstellation()
        s0 = sympl.get_constant("stellar_irradiance", "W/m^2")
        lats = np.arange(-89.5, 90.0, 1.0)
        lons = np.arange(0.5, 360.0, 1.0)
        lon_2d, lat_2d = np.meshgrid(lons, lats)
        weights = np.cos(np.deg2rad(lat_2d))
        year_s = planet_year().total_seconds()

        for k in range(6):
            t = EPOCH + timedelta(seconds=year_s * k / 6.0)
            out = comp.array_call(
                {"latitude": lat_2d, "longitude": lon_2d, "time": t}
            )
            area_mean = float(np.average(out["solar_insolation"], weights=weights))
            expected = s0 * float(out["flux_adjustment_for_earth_sun_distance"]) / 4.0
            assert area_mean == pytest.approx(expected, rel=1e-3)


def test_time_as_seconds_equals_datetime():
    with _active_profile("mars"):
        comp = KeplerInstellation()
        lats = np.array([-60.0, 0.0, 35.0, 75.0])
        lons = np.array([10.0, 90.0, 180.0, 270.0])
        dt = datetime(2003, 8, 27, 9, 51, 14)
        out_dt = comp.array_call({"latitude": lats, "longitude": lons, "time": dt})
        out_s = comp.array_call(
            {"latitude": lats, "longitude": lons, "time": seconds_since_epoch(dt)}
        )
        for key in (
            "solar_zenith_angle",
            "flux_adjustment_for_earth_sun_distance",
            "solar_insolation",
        ):
            np.testing.assert_allclose(out_s[key], out_dt[key], rtol=1e-15, atol=1e-15)


def test_reads_profile_when_built():
    with _active_profile("earth"):
        earth_comp = KeplerInstellation()
        with _active_profile("mars"):
            mars_comp = KeplerInstellation()

    lats = np.array([0.0, 45.0, -45.0])
    lons = np.array([0.0, 120.0, 240.0])
    t = datetime(2000, 6, 21, 12, 0)
    earth_out = earth_comp.array_call({"latitude": lats, "longitude": lons, "time": t})
    mars_out = mars_comp.array_call({"latitude": lats, "longitude": lons, "time": t})

    earth_dec = star_position(seconds_since_epoch(t), earth_comp._orbit)[0]
    mars_dec = star_position(seconds_since_epoch(t), mars_comp._orbit)[0]
    assert abs(earth_dec - mars_dec) > 0.05
    assert not np.allclose(
        earth_out["solar_zenith_angle"], mars_out["solar_zenith_angle"]
    )
    assert not np.isclose(
        earth_out["flux_adjustment_for_earth_sun_distance"],
        mars_out["flux_adjustment_for_earth_sun_distance"],
    )


def test_profile_without_orbit_refused(tmp_path):
    profile = tmp_path / "no_orbit.toml"
    profile.write_text(
        complete("""
[planetary]
gravitational_acceleration = { value = 9.81, units = "m/s^2" }
"""),
        encoding="utf-8",
    )
    with _active_profile(str(profile)):
        with pytest.raises(OrbitNotDefinedError, match=r"\[orbit\]") as exc_info:
            KeplerInstellation()
        assert "no_orbit" in str(exc_info.value)


def test_before_epoch_and_noleap():
    cftime = pytest.importorskip("cftime")
    comp = KeplerInstellation()
    lats = np.array([-30.0, 0.0, 45.0])
    lons = np.array([0.0, 120.0, 240.0])

    for t in (datetime(1979, 1, 1), cftime.DatetimeNoLeap(2001, 6, 1)):
        out = comp.array_call({"latitude": lats, "longitude": lons, "time": t})
        for key in (
            "solar_zenith_angle",
            "flux_adjustment_for_earth_sun_distance",
            "solar_insolation",
        ):
            assert np.all(np.isfinite(out[key]))


def test_missing_or_none_time_raises():
    comp = KeplerInstellation()
    lats = np.array([0.0])
    lons = np.array([0.0])
    with pytest.raises(ValueError, match="time"):
        comp.array_call({"latitude": lats, "longitude": lons, "time": None})
    with pytest.raises(ValueError, match="time"):
        comp.array_call({"latitude": lats, "longitude": lons})


@pytest.mark.parametrize(
    "bad_time",
    [
        True,
        False,
        np.bool_(True),
        np.array(True),
        np.array([0.0, 1.0]),
        np.complex128(1 + 2j),
        1 + 2j,
        np.array("2000-01-01"),
        np.array(object(), dtype=object),
    ],
)
def test_invalid_time_values_refused(bad_time):
    comp = KeplerInstellation()
    with pytest.raises(ValueError, match="time"):
        comp.array_call(
            {"latitude": np.array([0.0]), "longitude": np.array([0.0]), "time": bad_time}
        )


@pytest.mark.jax
def test_invalid_jax_time_values_refused():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    comp = KeplerInstellation()
    lats = jnp.array([0.0])
    lons = jnp.array([0.0])
    for bad_time in (jnp.array(True), jnp.array([0.0, 1.0]), jnp.array(1 + 2j)):
        with pytest.raises(ValueError, match="time"):
            comp.array_call({"latitude": lats, "longitude": lons, "time": bad_time})


def test_sympl_call_and_scalar_diagnostic_on_both_backends():
    comp = KeplerInstellation()
    prev_backend = sympl.get_backend()
    try:
        for backend in (sympl.DataArrayBackend(), climt.UnytBackend()):
            sympl.set_backend(backend)
            grid = climt.get_grid(nx=4, ny=2, nz=10)
            state = get_default_state([comp], grid_state=grid)
            state["time"] = datetime(2000, 3, 20, 12, 0)
            diag = comp(state)
            assert set(diag) == {
                "solar_zenith_angle",
                "flux_adjustment_for_earth_sun_distance",
                "solar_insolation",
            }
            assert diag["flux_adjustment_for_earth_sun_distance"].dims == ()
            assert np.all(np.isfinite(diag["solar_insolation"].values))
            assert np.isfinite(float(diag["flux_adjustment_for_earth_sun_distance"].values))
    finally:
        sympl.set_backend(prev_backend)


@pytest.mark.jax
def test_numpy_and_jax_agree():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    lats = np.array([-60.0, -20.0, 0.0, 20.0, 60.0])
    lons = np.array([0.0, 72.0, 144.0, 216.0, 288.0])
    lon_2d, lat_2d = np.meshgrid(lons, lats)

    for name in ("mars", "trappist1e"):
        with _active_profile(name):
            comp = KeplerInstellation()
            jit_call = jax.jit(
                lambda lat, lon, t: comp.array_call(
                    {"latitude": lat, "longitude": lon, "time": t}
                )
            )
            year_s = planet_year().total_seconds()
            for t_val in np.linspace(-0.25 * year_s, 1.5 * year_s, 8):
                np_out = comp.array_call(
                    {"latitude": lat_2d, "longitude": lon_2d, "time": float(t_val)}
                )
                jax_out = jit_call(
                    jnp.asarray(lat_2d), jnp.asarray(lon_2d), jnp.asarray(float(t_val))
                )
                for key in (
                    "solar_zenith_angle",
                    "flux_adjustment_for_earth_sun_distance",
                    "solar_insolation",
                ):
                    assert isinstance(jax_out[key], jax.Array)
                    # XLA can fuse subsolar_longitude_epoch - rotation_rate * t (1 ULP at
                    # ~1000 rad ~= 2.3e-13 rad), which scales by S0 near the terminator.
                    atol = 1e-12 * comp._stellar_irradiance if key == "solar_insolation" else 1e-12
                    np.testing.assert_allclose(
                        np.asarray(jax_out[key]), np_out[key], rtol=1e-12, atol=atol
                    )


@pytest.mark.jax
def test_compile_component_with_jax():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    comp = KeplerInstellation()
    grid = climt.get_grid(nx=4, ny=2, nz=10)
    state = get_default_state([comp], grid_state=grid)
    compiled = climt.compile_component(comp, state)
    raw_np = compiled.extract(state)
    raw_jax = {k: jnp.asarray(v) for k, v in raw_np.items()}
    t_s = seconds_since_epoch(datetime(2000, 6, 21, 12, 0))
    _, diag_np = compiled(raw_np, time=t_s, xp=np)
    _, diag_jax = jax.jit(lambda r, t: compiled(r, time=t, xp=jnp))(
        raw_jax, jnp.asarray(t_s)
    )
    assert diag_jax["flux_adjustment_for_earth_sun_distance"].shape == ()
    for key in (
        "solar_zenith_angle",
        "flux_adjustment_for_earth_sun_distance",
        "solar_insolation",
    ):
        assert isinstance(diag_jax[key], jax.Array)
        atol = 1e-12 * comp._stellar_irradiance if key == "solar_insolation" else 1e-12
        np.testing.assert_allclose(
            np.asarray(diag_jax[key]), diag_np[key], rtol=1e-12, atol=atol
        )


def test_import_and_build_stay_jax_free():
    import subprocess
    import sys

    code = (
        "import sys, climt\n"
        "climt.KeplerInstellation()\n"
        "assert 'jax' not in sys.modules, 'jax was imported!'\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr
