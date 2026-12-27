import math

import pytest
from sympl import get_constant

from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._core import atmospheric_properties as ap
from climt._core.atmospheric_properties import (
    active_orbit_defined,
    active_rotation_is_synchronous,
)
from tests.profile_text import complete

BUILTIN = ["earth", "mars", "titan", "trappist1e", "trappist1e_hab2", "hot_jupiter"]
ORBIT = [
    ("orbital_period", "day"),
    ("obliquity", "degrees"),
    ("eccentricity", "dimensionless"),
    ("longitude_of_perihelion", "degrees"),
    ("solar_longitude_at_epoch", "degrees"),
    ("subsolar_longitude_at_epoch", "degrees"),
]

_COMPLETE_ORBIT_TOML = """
[orbit]
orbital_period = { value = 10.0, units = "day" }
obliquity = { value = 0.0, units = "degrees" }
eccentricity = { value = 0.0, units = "dimensionless" }
longitude_of_perihelion = { value = 0.0, units = "degrees" }
solar_longitude_at_epoch = { value = 0.0, units = "degrees" }
subsolar_longitude_at_epoch = { value = 180.0, units = "degrees" }
"""


@pytest.mark.parametrize("name", BUILTIN)
def test_every_builtin_profile_has_a_complete_orbit(name):
    load_atmospheric_properties(name)
    try:
        assert active_orbit_defined() is True
        assert active_rotation_is_synchronous() is (
            name in {"trappist1e", "trappist1e_hab2", "hot_jupiter"}
        )
        for const_name, units in ORBIT:
            value = get_constant(const_name, units)
            assert math.isfinite(value)
        assert get_constant("orbital_period", "day") > 0.0
    finally:
        reset_atmospheric_properties()


def test_earth_orbit_available_without_a_profile():
    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False
    assert get_constant("orbital_period", "day") == pytest.approx(365.24219, abs=1e-5)
    assert get_constant("obliquity", "degrees") == pytest.approx(23.44, abs=0.01)
    assert get_constant("eccentricity", "dimensionless") == pytest.approx(
        0.0167, abs=1e-4
    )
    assert get_constant("longitude_of_perihelion", "degrees") == pytest.approx(
        282.9, abs=0.1
    )
    assert get_constant("solar_longitude_at_epoch", "degrees") == pytest.approx(
        279.8725257879992, abs=1e-6
    )
    assert get_constant("subsolar_longitude_at_epoch", "degrees") == pytest.approx(
        180.7728279285288, abs=1e-6
    )


@pytest.mark.parametrize("name", ["trappist1e", "trappist1e_hab2"])
def test_synchronous_profile_derives_rotation_rate(name):
    omega_before = get_constant("planetary_rotation_rate", "s^-1")
    load_atmospheric_properties(name)
    try:
        omega = get_constant("planetary_rotation_rate", "s^-1")
        expected = 2.0 * math.pi / get_constant("orbital_period", "s")
        assert omega == pytest.approx(expected, rel=1e-15, abs=0.0)
        assert active_rotation_is_synchronous() is True
    finally:
        reset_atmospheric_properties()
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        omega_before, rel=1e-15, abs=0.0
    )
    assert omega_before == pytest.approx(7.292e-5, rel=1e-12)
    assert active_rotation_is_synchronous() is False


def test_hot_jupiter_rotation_rate_unchanged():
    load_atmospheric_properties("hot_jupiter")
    try:
        omega = get_constant("planetary_rotation_rate", "s^-1")
        assert abs(omega / 2.06e-5 - 1.0) < 1e-7
        assert active_rotation_is_synchronous() is True
    finally:
        reset_atmospheric_properties()
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        7.292e-5, rel=1e-12
    )
    assert active_rotation_is_synchronous() is False


def test_synchronous_profile_stating_rotation_rate_is_refused(tmp_path):
    profile = tmp_path / "bad_sync.toml"
    profile.write_text(
        "[planetary]\n"
        'planetary_rotation_rate = { value = 1.0e-5, units = "s^-1" }\n'
        + _COMPLETE_ORBIT_TOML
        + "synchronous_rotation = true\n"
    )
    with pytest.raises(ValueError, match=r"(?s)synchronous_rotation.*planetary_rotation_rate|planetary_rotation_rate.*synchronous_rotation"):
        load_atmospheric_properties(str(profile))
    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        7.292e-5, rel=1e-12
    )


@pytest.mark.parametrize(
    "toml_body",
    [
        '[planetary]\nseconds_per_day = { value = 88775.0, units = "dimensionless" }\n',
        '[orbit]\nseconds_per_day = { value = 88775.0, units = "s" }\n',
        "[custom]\nseconds_per_day = 88775.0\n",
        "seconds_per_day = 88775.0\n",
    ],
)
def test_seconds_per_day_is_refused(tmp_path, toml_body):
    profile = tmp_path / "bad_spd.toml"
    profile.write_text(toml_body)
    with pytest.raises(
        ValueError,
        match=(
            r"seconds_per_day is a unit conversion \(86400 s\), "
            r"not a planet's day; use climt\.planet_day\(\)"
        ),
    ):
        load_atmospheric_properties(str(profile))


def test_profile_without_orbit_loads_but_has_no_orbit(tmp_path):
    profile = tmp_path / "no_orbit.toml"
    profile.write_text(
        complete("[planetary]\n"
                 'gravitational_acceleration = { value = 10.0, units = "m/s^2" }\n')
    )
    load_atmospheric_properties(str(profile))
    try:
        assert active_orbit_defined() is False
        assert active_rotation_is_synchronous() is False
    finally:
        reset_atmospheric_properties()
    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False


def test_partial_orbit_section_is_refused(tmp_path):
    profile = tmp_path / "partial_orbit.toml"
    profile.write_text(
        "[orbit]\n"
        'orbital_period = { value = 400.0, units = "day" }\n'
        'obliquity = { value = 15.0, units = "degrees" }\n'
    )
    with pytest.raises(ValueError) as exc_info:
        load_atmospheric_properties(str(profile))
    msg = str(exc_info.value)
    for missing in (
        "eccentricity",
        "longitude_of_perihelion",
        "solar_longitude_at_epoch",
        "subsolar_longitude_at_epoch",
    ):
        assert missing in msg
    assert active_orbit_defined() is True
    assert get_constant("orbital_period", "day") == pytest.approx(365.24219, abs=1e-5)


def test_nested_load_restores_orbit_and_rotation_rate(tmp_path):
    no_orbit = tmp_path / "no_orbit.toml"
    no_orbit.write_text(
        complete("[planetary]\n"
                 'gravitational_acceleration = { value = 10.0, units = "m/s^2" }\n')
    )

    load_atmospheric_properties("mars")
    try:
        mars_omega = get_constant("planetary_rotation_rate", "s^-1")
        mars_period = get_constant("orbital_period", "day")
        assert active_orbit_defined() is True
        assert active_rotation_is_synchronous() is False

        load_atmospheric_properties("trappist1e")
        try:
            t1e_omega = 2.0 * math.pi / get_constant("orbital_period", "s")
            assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
                t1e_omega, rel=1e-15, abs=0.0
            )
            assert active_orbit_defined() is True
            assert active_rotation_is_synchronous() is True

            load_atmospheric_properties(str(no_orbit))
            try:
                assert active_orbit_defined() is False
                assert active_rotation_is_synchronous() is False
            finally:
                reset_atmospheric_properties()

            assert active_orbit_defined() is True
            assert active_rotation_is_synchronous() is True
            assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
                t1e_omega, rel=1e-15, abs=0.0
            )
        finally:
            reset_atmospheric_properties()

        assert active_orbit_defined() is True
        assert active_rotation_is_synchronous() is False
        assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
            mars_omega, rel=1e-15, abs=0.0
        )
        assert get_constant("orbital_period", "day") == pytest.approx(
            mars_period, rel=1e-12
        )
    finally:
        reset_atmospheric_properties()

    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        7.292e-5, rel=1e-12
    )


@pytest.mark.parametrize(
    "period_literal",
    ["nan", "inf", "-inf", "0.0", "-6.1", "true", '"6.1"'],
)
def test_invalid_orbital_period_value_is_refused(tmp_path, period_literal):
    profile = tmp_path / "bad_period.toml"
    profile.write_text(
        "[orbit]\n"
        f'orbital_period = {{ value = {period_literal}, units = "day" }}\n'
        'obliquity = { value = 0.0, units = "degrees" }\n'
        'eccentricity = { value = 0.0, units = "dimensionless" }\n'
        'longitude_of_perihelion = { value = 0.0, units = "degrees" }\n'
        'solar_longitude_at_epoch = { value = 0.0, units = "degrees" }\n'
        'subsolar_longitude_at_epoch = { value = 180.0, units = "degrees" }\n'
        "synchronous_rotation = true\n"
    )
    snap_len = len(ap._snapshot_stack)
    cond_len = len(ap._condensible_stack)
    comp_len = len(ap._composition_stack)
    orbit_len = len(ap._orbit_stack)
    period_before = get_constant("orbital_period", "day")
    omega_before = get_constant("planetary_rotation_rate", "s^-1")

    with pytest.raises(ValueError) as exc_info:
        load_atmospheric_properties(str(profile))

    msg = str(exc_info.value)
    assert str(profile) in msg
    assert "orbital_period" in msg
    assert len(ap._snapshot_stack) == snap_len
    assert len(ap._condensible_stack) == cond_len
    assert len(ap._composition_stack) == comp_len
    assert len(ap._orbit_stack) == orbit_len
    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False
    assert get_constant("orbital_period", "day") == pytest.approx(
        period_before, rel=1e-15, abs=0.0
    )
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        omega_before, rel=1e-15, abs=0.0
    )


@pytest.mark.parametrize("bad_units", ["degrees", "bogus"])
def test_synchronous_profile_incompatible_period_units_leaves_state_unchanged(
    tmp_path, bad_units
):
    profile = tmp_path / "bad_units.toml"
    profile.write_text(
        "[orbit]\n"
        f'orbital_period = {{ value = 6.1, units = "{bad_units}" }}\n'
        'obliquity = { value = 12.0, units = "degrees" }\n'
        'eccentricity = { value = 0.0, units = "dimensionless" }\n'
        'longitude_of_perihelion = { value = 0.0, units = "degrees" }\n'
        'solar_longitude_at_epoch = { value = 0.0, units = "degrees" }\n'
        'subsolar_longitude_at_epoch = { value = 180.0, units = "degrees" }\n'
        "synchronous_rotation = true\n"
    )
    snap_len = len(ap._snapshot_stack)
    cond_len = len(ap._condensible_stack)
    comp_len = len(ap._composition_stack)
    orbit_len = len(ap._orbit_stack)
    period_before = get_constant("orbital_period", "day")
    obliquity_before = get_constant("obliquity", "degrees")
    omega_before = get_constant("planetary_rotation_rate", "s^-1")
    active_profile_before = dict(ap._active_profile)

    with pytest.raises(ValueError) as exc_info:
        load_atmospheric_properties(str(profile))

    msg = str(exc_info.value)
    assert str(profile) in msg
    assert "orbital_period" in msg
    assert len(ap._snapshot_stack) == snap_len
    assert len(ap._condensible_stack) == cond_len
    assert len(ap._composition_stack) == comp_len
    assert len(ap._orbit_stack) == orbit_len
    assert ap._active_profile == active_profile_before
    assert active_orbit_defined() is True
    assert active_rotation_is_synchronous() is False
    assert get_constant("orbital_period", "day") == pytest.approx(
        period_before, rel=1e-15, abs=0.0
    )
    assert get_constant("obliquity", "degrees") == pytest.approx(
        obliquity_before, rel=1e-15, abs=0.0
    )
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(
        omega_before, rel=1e-15, abs=0.0
    )
