"""A profile that leaves out a constant every planet has is refused, and changes nothing."""
import pathlib

import pytest
from sympl import get_constant, set_constant

import climt
from climt._core import atmospheric_properties as ap
from climt._core.condensibles import condensible_constant
from tests.profile_text import REST_OF_THE_PLANET, complete

FOLDER = pathlib.Path(ap._BUILTIN_DIR)
ORBIT = """
[orbit]
orbital_period = { value = 10.0, units = "day" }
obliquity = { value = 0.0, units = "degrees" }
eccentricity = { value = 0.0, units = "dimensionless" }
longitude_of_perihelion = { value = 0.0, units = "degrees" }
solar_longitude_at_epoch = { value = 0.0, units = "degrees" }
subsolar_longitude_at_epoch = { value = 180.0, units = "degrees" }
synchronous_rotation = true
"""


@pytest.fixture
def write(tmp_path):
    def one(leave_out=(), extra=""):
        path = tmp_path / "custom.toml"
        path.write_text(complete(extra, leave_out))
        return str(path)
    return one


def values():
    return [get_constant(name, units) for name, (_, units) in REST_OF_THE_PLANET.items()]


def reduced(tmp_path, planet, *names):
    """``planet``'s profile without the constants ``names``."""
    path = tmp_path / ("reduced_%s.toml" % planet)
    path.write_text("".join(line for line in (FOLDER / (planet + ".toml")).read_text().splitlines(True)
                            if not line.startswith(names)))
    return str(path)


def test_a_complete_profile_loads(write):
    climt.load_atmospheric_properties(write())
    assert ap.reference_air() == (2e5, 250.)


@pytest.mark.parametrize("name", sorted(REST_OF_THE_PLANET))
def test_a_profile_without_one_is_refused_and_changes_nothing(write, name):
    climt.load_atmospheric_properties("titan")
    before = values()
    stack, active = len(ap._snapshot_stack), dict(ap._active_profile)
    with pytest.raises(ValueError, match="(?s)custom.toml.*" + name):
        climt.load_atmospheric_properties(write(leave_out=[name]))
    assert values() == before
    assert len(ap._snapshot_stack) == stack and ap._active_profile == active
    assert ap.get_active_condensible() == "methane"


def test_the_error_names_all_that_is_missing(write):
    with pytest.raises(ValueError) as error:
        climt.load_atmospheric_properties(write(leave_out=REST_OF_THE_PLANET))
    for name in REST_OF_THE_PLANET:
        assert name in str(error.value)


def test_synchronous_rotation_stands_for_the_rotation_rate(write):
    climt.load_atmospheric_properties(write(leave_out=["planetary_rotation_rate"], extra=ORBIT))
    assert get_constant("planetary_rotation_rate", "s^-1") == pytest.approx(7.2722e-6, rel=1e-4)


def test_a_reset_brings_back_the_name_of_the_planet_before(write):
    climt.load_atmospheric_properties("titan")
    climt.load_atmospheric_properties("mars")
    climt.reset_atmospheric_properties()
    assert ap._active_profile == {"name": "titan", "path": str(FOLDER / "titan.toml")}
    climt.reset_atmospheric_properties()
    assert ap._active_profile == {"name": None, "path": None}


def test_reference_air_set_by_hand_counts_whatever_its_value():
    climt.load_atmospheric_properties("trappist1e")
    set_constant("reference_air_pressure", 101320., "Pa")
    assert ap.reference_air() == (101320., 288.15)


def test_a_condensible_needs_its_own_constants_also_after_another_planet_had_them(tmp_path):
    """They stayed in the registry when the planet was reset."""
    climt.load_atmospheric_properties("titan")
    climt.reset_atmospheric_properties()
    with pytest.raises(ValueError, match="triple_point_pressure_of_methane"):
        climt.load_atmospheric_properties(reduced(tmp_path, "titan", "triple_point_pressure_of_methane"))


@pytest.mark.parametrize("planet", ("titan", "mars"))
def test_a_planet_loaded_twice_is_the_same_planet(planet):
    kinds = ("molar_mass", "latent_heat_reference_temperature", "homogeneous_freezing_temperature")
    climt.load_atmospheric_properties(planet)
    once = [condensible_constant(kind) for kind in kinds] + [get_constant("gas_constant_of_vapor_phase", "J/kg/K")]
    climt.load_atmospheric_properties(planet)
    twice = [condensible_constant(kind) for kind in kinds] + [get_constant("gas_constant_of_vapor_phase", "J/kg/K")]
    assert once == twice


@pytest.mark.parametrize("after_the_planet", (False, True))
@pytest.mark.parametrize("planet, names", (
    # Titan's freezing points are those of its drops with nitrogen, not those of methane
    ("titan", ("freezing_temperature_of_liquid_methane", "latent_heat_of_vaporization_of_methane",
               "density_of_liquid_methane", "heat_capacity_of_liquid_methane",
               "heat_capacity_of_methane_vapor_at_constant_pressure", "latent_heat_of_fusion_of_methane",
               "surface_tension_of_liquid_methane")),
    ("mars", ("freezing_temperature_of_liquid_carbon_dioxide", "latent_heat_of_sublimation_of_carbon_dioxide",
              "density_of_solid_carbon_dioxide_as_ice", "heat_capacity_of_solid_carbon_dioxide_as_ice",
              "heat_capacity_of_carbon_dioxide_vapor_at_constant_pressure",
              "latent_heat_of_fusion_of_carbon_dioxide", "surface_tension_of_liquid_carbon_dioxide"))))
def test_a_condensible_without_its_measured_constants_is_refused(tmp_path, planet, names, after_the_planet):
    if after_the_planet:
        climt.load_atmospheric_properties(planet)
        climt.reset_atmospheric_properties()
    with pytest.raises(ValueError) as error:
        climt.load_atmospheric_properties(reduced(tmp_path, planet, *names))
    for name in names:
        assert name in str(error.value)
    with pytest.raises(ValueError, match=names[0]):
        climt.load_atmospheric_properties(reduced(tmp_path, planet, names[0]))
