"""One name per quantity: the pairs that once had two names keep one.

Each test names a quantity that two components, or a component and the
registry, used to call differently, and checks that the writer's name is the
reader's. The removed names must not come back into the registry.
"""
from pathlib import Path
import subprocess

import pytest

import climt
from climt._core.initialization import default_values

# Split so grep for the removed name over climt/tests/docs stays empty.
_REMOVED_TURBULENT_DERIVATIVE = "surface_upward_turbulent" + "_heat_flux_derivative"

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
    _REMOVED_TURBULENT_DERIVATIVE,            # -> sensible + latent derivatives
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


def test_turbulent_derivative_split():
    sensible = "surface_upward_sensible_heat_flux_derivative"
    latent = "surface_upward_latent_heat_flux_derivative"
    old = _REMOVED_TURBULENT_DERIVATIVE
    for name in (sensible, latent):
        assert name in default_values, name
        entry = default_values[name]
        assert entry["units"] == "W m^-2 K^-1"
        assert entry["value"] == 0.0
        assert entry["domain"] == "surface"
    assert old not in default_values
    for cls in (climt.LandIce, climt.SeaIce):
        inputs = cls(implicit_surface_flux=True).input_properties
        assert sensible in inputs, cls.__name__
        assert latent in inputs, cls.__name__
        assert old not in inputs, cls.__name__
    repo_root = Path(__file__).resolve().parent.parent
    result = subprocess.run(
        ["grep", "-rn", "--exclude-dir=__pycache__", old, "climt", "tests", "docs"],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    assert result.stdout == "", f"Found removed name {old!r}:\n{result.stdout}"
    assert result.returncode == 1, f"grep exited {result.returncode}: {result.stderr}"


def test_surface_evaporation_efficiency_registered():
    name = "surface_evaporation_efficiency"
    assert name in default_values
    entry = default_values[name]
    assert entry["units"] == "dimensionless"
    assert entry["value"] == 1.0
    assert entry["domain"] == "surface"
    for comp in (climt.BucketHydrology(), climt.BucketHydrology(num_layers=2), climt.SecondBEST()):
        assert name in comp.diagnostic_properties, type(comp).__name__
        assert comp.diagnostic_properties[name]["units"] == "dimensionless"
