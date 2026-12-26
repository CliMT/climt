"""Viscosity, conductivity, diffusion volumes and the reference air: one value each, never another planet's."""
import numpy as np
import pytest
from sympl import get_constant, set_constant

import climt
from climt._core.atmospheric_properties import dry_air_transport_properties, reference_air
from climt._core.cloud_physics import rain_constants
from climt._core.condensibles import condensible_constant
from climt._core.constants import CLIMT_CONSTANTS
from climt._core.exceptions import ConstantNotFoundError

EARTH = (1.77e-5, 0.026, 19.7)
TITAN = (6.3e-6, 8.8e-3, 18.5)


@pytest.fixture
def load():
    """load_atmospheric_properties, undone after the test."""
    loaded = []

    def one(profile):
        climt.load_atmospheric_properties(profile)
        loaded.append(profile)

    yield one
    for _ in loaded:
        climt.reset_atmospheric_properties()


def test_earth_without_a_profile():
    assert dry_air_transport_properties() == EARTH
    assert condensible_constant("diffusion_volume") == 13.1


def test_titan(load):
    load("titan")
    assert dry_air_transport_properties() == TITAN
    assert condensible_constant("diffusion_volume") == 25.14


def test_earth_after_titan(load):
    load("titan")
    load("earth")
    assert dry_air_transport_properties() == EARTH


@pytest.mark.parametrize("first", ("earth", "titan"))
def test_a_profile_without_them_is_refused_and_not_given_the_planet_before(load, first):
    load(first)
    load("mars")
    with pytest.raises(ConstantNotFoundError, match="(?s)dynamic_viscosity_of_dry_air.*mars"):
        dry_air_transport_properties()


def test_a_value_set_by_hand_counts(load):
    """On a planet whose profile has none."""
    load("mars")
    for name, value, units in (("dynamic_viscosity_of_dry_air", 1.1e-5, "Pa s"),
                               ("thermal_conductivity_of_dry_air", 1.0e-2, "W/m/degK"),
                               ("diffusion_volume_of_dry_air", 26.9, "cm^3/mol")):
        set_constant(name, value, units)
    assert dry_air_transport_properties() == (1.1e-5, 1.0e-2, 26.9)


def test_the_planet_before_is_back_after_a_reset(load):
    load("titan")
    climt.load_atmospheric_properties("mars")
    climt.reset_atmospheric_properties()
    assert dry_air_transport_properties() == TITAN


def test_the_earth_profile_and_the_default_agree(load):
    default = {name: get_constant(name, units) for name, (_, units) in CLIMT_CONSTANTS.items()
               if name in ("dynamic_viscosity_of_dry_air", "diffusion_volume_of_dry_air")}
    conductivity = get_constant("thermal_conductivity_of_dry_air", "W/m/degK")
    load("earth")
    assert len(default) == 2
    for name, value in default.items():
        assert get_constant(name, CLIMT_CONSTANTS[name][1]) == value
    assert get_constant("thermal_conductivity_of_dry_air", "W/m/degK") == conductivity


# ---- the reference air, which the fit of the rain starts from ----------------------

def test_earth_after_titan_has_its_own_reference_air(load):
    default = reference_air()
    load("titan")
    assert reference_air() == (146700., 93.65)
    load("earth")
    assert reference_air() == default == (101320., 288.15)


def test_a_profile_without_reference_air_is_refused(load, tmp_path):
    """Also one that states all about its air that the drops need."""
    load("titan")
    load("trappist1e")
    with pytest.raises(ConstantNotFoundError, match="(?s)reference_air_pressure.*trappist1e"):
        reference_air()
    set_constant("reference_air_pressure", 1e5, "Pa")
    set_constant("reference_air_temperature", 230., "degK")
    assert reference_air() == (1e5, 230.)


def test_rain_and_box_use_the_reference_air_of_the_loaded_planet(load):
    plain = rain_constants().fit
    load("titan")
    load("earth")
    np.testing.assert_allclose(np.hstack(rain_constants().fit), np.hstack(plain), rtol=2e-3)
