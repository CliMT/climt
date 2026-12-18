"""climt's constants: one registry value per physical constant, read by the sea ice,
CodronOcean and the default state when they are created."""
import dataclasses

import pytest
import sympl
from sympl import get_constant, set_constant

import climt
from climt._components.codron_ocean.kernels import OceanParameters
from climt._components.sea_ice_itd.params import SeaIceParameters
from climt._core.constants import CLIMT_CONSTANTS, register_climt_constants


def test_registered_values():
    # Joy's rulings (2026-12-18), pinned on purpose.
    assert get_constant("heat_capacity_of_sea_water", "J/kg/degK") == 3991.87   # TEOS-10 cp0
    assert get_constant("density_of_sea_water", "kg/m^3") == 1026.0
    assert get_constant("freezing_temperature_of_sea_water", "degK") == 271.35
    assert get_constant("density_of_snow_on_sea_ice", "kg/m^3") == 300.0
    assert get_constant("thermal_conductivity_of_snow_on_sea_ice", "W/m/degK") == 0.31


def test_every_alias_of_the_melting_point_reads_273_15():
    for name in ("freezing_temperature_of_liquid_phase", "freezing_temperature_of_liquid_water"):
        assert get_constant(name, "degK") == 273.15, name
    assert get_constant("freezing_point_of_condensible", "degK") == 273.15


def test_snow_on_sea_ice_is_not_fresh_snow():
    """The fresh-snow entries (LandIce's) keep their values; snow on sea ice is its own."""
    assert get_constant("density_of_solid_phase_as_snow", "kg/m^3") == 100.0
    assert get_constant("thermal_conductivity_of_solid_phase_as_snow", "W/m/degK") == 0.2
    p = SeaIceParameters()
    assert p.snow_density == get_constant("density_of_snow_on_sea_ice", "kg/m^3")
    assert p.snow_conductivity == get_constant("thermal_conductivity_of_snow_on_sea_ice",
                                               "W/m/degK")


def test_register_restores_after_reset():
    sympl.reset_constants()
    assert get_constant("freezing_temperature_of_liquid_phase", "degK") == 273.0   # sympl's
    register_climt_constants()
    for name, (value, units) in CLIMT_CONSTANTS.items():
        assert get_constant(name, units) == value, name


def test_sea_ice_parameters_come_from_the_registry():
    p = SeaIceParameters()
    expected = {
        "freezing_temperature": ("freezing_temperature_of_sea_water", "degK"),
        "melting_temperature": ("freezing_temperature_of_liquid_phase", "degK"),
        "ice_density": ("density_of_solid_phase_as_ice", "kg m^-3"),
        "snow_density": ("density_of_snow_on_sea_ice", "kg m^-3"),
        "sea_water_density": ("density_of_sea_water", "kg m^-3"),
        "sea_water_heat_capacity": ("heat_capacity_of_sea_water", "J kg^-1 K^-1"),
        "liquid_water_density": ("density_of_liquid_water", "kg m^-3"),
        "ice_conductivity": ("thermal_conductivity_of_solid_phase_as_ice", "W m^-1 K^-1"),
        "snow_conductivity": ("thermal_conductivity_of_snow_on_sea_ice", "W m^-1 K^-1"),
        "latent_heat_of_fusion": ("latent_heat_of_fusion", "J kg^-1"),
    }
    for field, (name, units) in expected.items():
        assert getattr(p, field) == get_constant(name, units), field
    assert p.snowfall_temperature == p.melting_temperature
    # Every physical constant field defaults through the registry, none to a literal.
    by_factory = {f.name for f in dataclasses.fields(SeaIceParameters)
                  if f.default_factory is not dataclasses.MISSING}
    assert by_factory == set(expected)


def test_snowfall_temperature_follows_melting_temperature():
    assert SeaIceParameters(melting_temperature=272.0).snowfall_temperature == 272.0
    assert SeaIceParameters(snowfall_temperature=270.0).snowfall_temperature == 270.0


def test_set_constant_before_creation_changes_the_models():
    set_constant("density_of_sea_water", 1025.0, "kg/m^3")
    set_constant("heat_capacity_of_sea_water", 4000.0, "J/kg/degK")
    set_constant("freezing_temperature_of_sea_water", 271.2, "degK")
    p = SeaIceParameters()
    assert (p.sea_water_density, p.sea_water_heat_capacity, p.freezing_temperature) == (
        1025.0, 4000.0, 271.2)
    ocean = climt.CodronOcean()._params
    assert (ocean.sea_water_density, ocean.sea_water_heat_capacity) == (1025.0, 4000.0)
    assert OceanParameters().sea_water_density == 1025.0
    assert climt.CodronOcean(sea_water_density=1030.0)._params.sea_water_density == 1030.0
    state = climt.get_default_state([climt.SlabSurface()])
    assert float(state["sea_water_density"].values.ravel()[0]) == 1025.0


def test_ocean_parameters_keep_type_through_replace_and_per_column():
    from climt._core.parameters import per_column
    params = OceanParameters()._replace(mixed_layer_depth=30.0)
    assert type(params) is OceanParameters
    assert params.sea_water_density == get_constant("density_of_sea_water", "kg m^-3")
    columns = per_column(params, 3)
    assert type(columns) is OceanParameters and columns.sea_water_density.shape == (3,)


def test_default_state_sea_water_density_is_the_registry_value():
    state = climt.get_default_state([climt.SlabSurface()])
    assert float(state["sea_water_density"].values.ravel()[0]) == pytest.approx(1026.0, abs=0)
