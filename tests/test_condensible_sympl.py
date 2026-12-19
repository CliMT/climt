"""The condensible goes through sympl's constants (Monteiro et al. 2018, sect. 5.2):
one value per constant, stored under the species' own name, read through sympl's
``*_phase`` aliases, which ``set_condensible_name`` switches."""
import textwrap

import pytest
from sympl import get_constant

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._core import get_active_condensible
from climt._core.condensibles import condensible_has_liquid, get_condensible_params

OLD_NAMES = [
    "gas_constant_of_condensible_vapor", "heat_capacity_of_condensible_vapor",
    "heat_capacity_of_condensible_liquid", "latent_heat_of_condensible_vaporization",
    "latent_heat_of_condensible_fusion", "density_of_condensible_liquid",
    "freezing_point_of_condensible", "molar_mass_of_condensible",
    "latent_heat_reference_temperature_of_condensible",
    "homogeneous_freezing_temperature_of_condensible",
    "saturation_reference_temperature_of_condensible",
    "saturation_reference_pressure_of_condensible", "surface_tension_of_condensible_liquid",
    "reference_surface_air_pressure", "reference_surface_air_temperature",
    "reference_surface_air_density",
]


@pytest.mark.parametrize("name", OLD_NAMES)
def test_climt_has_no_parallel_condensible_constants(name):
    with pytest.raises((KeyError, ValueError)):
        get_constant(name, "dimensionless")


def test_water_is_the_default_and_has_one_value_per_constant():
    assert get_active_condensible() == "water"
    cond = get_condensible_params()
    assert cond.CPV == get_constant("heat_capacity_of_water_vapor_at_constant_pressure", "J/kg/K")
    assert cond.LV0 == get_constant("latent_heat_of_vaporization_of_water", "J/kg")
    assert cond.CL == get_constant("heat_capacity_of_liquid_water", "J/kg/K")
    assert cond.T_freeze == 273.15
    assert condensible_has_liquid()


def test_titan_switches_every_alias_to_methane_and_reset_switches_back():
    load_atmospheric_properties("titan")
    try:
        assert get_active_condensible() == "methane"
        # GFS, dry convection and the others read these aliases: no script override.
        assert get_constant("gas_constant_of_vapor_phase", "J/kg/K") == pytest.approx(
            8.314462618 / 16.043e-3)
        assert get_constant("heat_capacity_of_vapor_phase", "J/kg/K") == 2232.0
        assert get_constant("density_of_liquid_phase", "kg/m^3") == 451.0
        assert get_constant("reference_air_pressure", "Pa") == 146700.0
        assert condensible_has_liquid()
        cond = get_condensible_params()
        assert (cond.CL, cond.LV0, cond.ROWL) == (3469.0, 5.1e5, 451.0)
    finally:
        reset_atmospheric_properties()
    assert get_active_condensible() == "water"
    assert get_constant("gas_constant_of_vapor_phase", "J/kg/K") == 461.5


def test_mars_carbon_dioxide_condenses_as_ice():
    """Mars's surface pressure (610 Pa) is far below CO2's triple point (5.18 bar):
    the condensate is the solid, with the latent heat of sublimation."""
    load_atmospheric_properties("mars")
    try:
        assert get_active_condensible() == "carbon_dioxide"
        assert not condensible_has_liquid()
        cond = get_condensible_params()
        assert (cond.CL, cond.LV0, cond.ROWL) == (709.0, 5.71e5, 1562.0)
    finally:
        reset_atmospheric_properties()


def test_liquid_surface_models_refuse_a_condensible_without_liquid():
    load_atmospheric_properties("mars")
    try:
        for cls in (climt.LandIce, climt.SeaIce, climt.BucketHydrology):
            with pytest.raises(ValueError, match="triple point"):
                cls()
    finally:
        reset_atmospheric_properties()
    climt.LandIce()
    climt.SeaIce()
    climt.BucketHydrology()


def test_legacy_profile_keys_are_refused_with_the_new_name(tmp_path):
    path = tmp_path / "old.toml"
    path.write_text(textwrap.dedent("""
        [condensible]
        species = "ch4"
    """))
    with pytest.raises(ValueError, match="methane"):
        load_atmospheric_properties(str(path))
    path.write_text(textwrap.dedent("""
        [condensible_properties]
        heat_capacity_of_condensible_vapor = { value = 2232.0, units = "J/kg/K" }
    """))
    with pytest.raises(ValueError, match="heat_capacity_of_water_vapor_at_constant_pressure"):
        load_atmospheric_properties(str(path))


def test_emanuel_condensate_heat_capacity_is_a_constructor_argument():
    from climt import EmanuelConvectionPython
    assert EmanuelConvectionPython()._cond.CL == 2500.0     # Emanuel's value for water
    assert EmanuelConvectionPython(condensate_heat_capacity=4000.0)._cond.CL == 4000.0
    load_atmospheric_properties("titan")
    try:
        assert EmanuelConvectionPython()._cond.CL == 3469.0  # liquid methane
    finally:
        reset_atmospheric_properties()
