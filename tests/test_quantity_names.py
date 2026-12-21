"""One name per quantity: the pairs that once had two names keep one.

Each test names a quantity that two components, or a component and the
registry, used to call differently, and checks that the writer's name is the
reader's. The removed names must not come back into the registry.
"""
import pytest

import climt
from climt._core.initialization import default_values

REMOVED = (
    "zenith_angle",                           # -> solar_zenith_angle
    "prescribed_ocean_heat_convergence",      # -> ocean_heat_transport_convergence
    "surface_drag_coefficient_for_heat",      # -> ..._for_heat_in_air
    "surface_drag_coefficient_for_momentum",  # -> ..._for_momentum_in_air
    "mole_fraction_of_h2_in_air",             # -> mole_fraction_of_hydrogen_in_air
    "eastward_wind_stress",                   # -> surface_downward_eastward_stress
    "northward_wind_stress",                  # -> surface_downward_northward_stress
    "sea_ice_mean_thickness",                 # -> sea_ice_thickness
    "snow_depth_on_sea_ice",                  # -> surface_snow_thickness
)


@pytest.mark.parametrize("name", REMOVED)
def test_removed_names_are_not_registered(name):
    assert name not in default_values


def test_insolation_components_feed_shortwave_radiation():
    readers = [climt.RRTMGShortwave(), climt.CorkShortwaveRadiation()]
    for writer in (
        climt.BergerSolarInsolation(),
        climt.Instellation(),
        climt.KeplerInstellation(),
    ):
        assert "solar_zenith_angle" in writer.diagnostic_properties
        for reader in readers:
            assert "solar_zenith_angle" in reader.input_properties, type(reader).__name__


def test_slab_and_codron_read_one_prescribed_q_flux():
    slab = climt.SlabSurface()
    codron = climt.CodronOcean(prescribed_heat_convergence=True)
    assert "ocean_heat_transport_convergence" in slab.input_properties
    assert "ocean_heat_transport_convergence" in codron.input_properties
    # SlabSurface must not write it back: a diagnostic of the same name
    # replaces the input when diagnostics are merged into the state.
    assert "ocean_heat_transport_convergence" not in slab.diagnostic_properties


def test_second_best_drag_diagnostics_are_registered_names():
    diagnostics = climt.SecondBEST().diagnostic_properties
    expected = (
        "surface_drag_coefficient_for_heat_in_air",
        "surface_drag_coefficient_for_momentum_in_air",
        "surface_albedo_for_direct_shortwave",
        "surface_albedo_for_diffuse_shortwave",
        "surface_albedo_for_direct_near_infrared",
        "surface_albedo_for_diffuse_near_infrared",
        "surface_roughness_length",
    )
    for name in expected:
        assert name in diagnostics, name
        assert name in default_values, name


def test_boundary_layer_stress_is_what_the_surfaces_read():
    stress = ("surface_downward_eastward_stress", "surface_downward_northward_stress")
    writer = climt.SimpleBoundaryLayer()
    for name in stress:
        assert name in writer.diagnostic_properties
    for reader in (climt.CodronOcean(), climt.ThicknessDistributionSeaIce()):
        for name in stress:
            assert name in reader.input_properties, type(reader).__name__


def test_thickness_distribution_reports_sea_ice_names():
    diagnostics = climt.ThicknessDistributionSeaIce().diagnostic_properties
    for name in ("sea_ice_thickness", "surface_snow_thickness"):
        assert name in diagnostics and name in default_values
        assert name in climt.SeaIce().output_properties
