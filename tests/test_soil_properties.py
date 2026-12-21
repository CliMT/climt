from datetime import datetime

import numpy as np
import pytest
from sympl import DataArray

import climt
from climt._core.initialization import default_values


EXPECTED_CLAY = {
    "soil_porosity": (0.6, "dimensionless"),
    "albedo_of_wet_soil": (0.12, "dimensionless"),
    "soil_water_retention_exponent": (10.0, "dimensionless"),
    "soil_hydraulic_conductivity_at_saturation": (1.0e-6, "m s^-1"),
    "soil_suction_at_saturation": (1961.33, "Pa"),
    "thermal_conductivity_of_soil": (2.0, "W m^-1 K^-1"),
    "density_of_soil": (1000.0, "kg m^-3"),
    "surface_roughness_length": (0.01, "m"),
}

EXPECTED_SAND = {
    "soil_porosity": (0.33, "dimensionless"),
    "albedo_of_wet_soil": (0.20, "dimensionless"),
    "soil_water_retention_exponent": (4.0, "dimensionless"),
    "soil_hydraulic_conductivity_at_saturation": (1.0e-4, "m s^-1"),
    "soil_suction_at_saturation": (1961.33, "Pa"),
    "thermal_conductivity_of_soil": (2.0, "W m^-1 K^-1"),
    "density_of_soil": (1000.0, "kg m^-3"),
    "surface_roughness_length": (0.01, "m"),
}


def test_clay_and_sand():
    comp = climt.SoilProperties()
    assert set(comp.diagnostic_properties.keys()) == set(EXPECTED_CLAY.keys())

    state = climt.get_default_state(
        [comp], grid_state=climt.get_grid(nx=2, ny=1)
    )
    state["soil_type"] = DataArray(
        np.array([[b"clay", b"sand"]], dtype="S100"),
        dims=["lat", "lon"],
        attrs={"units": "dimensionless"},
    )

    out = comp(state)
    assert set(out.keys()) == set(EXPECTED_CLAY.keys())
    for name, (clay_val, units) in EXPECTED_CLAY.items():
        sand_val, _ = EXPECTED_SAND[name]
        converted = out[name].to_units(units)
        assert converted.dims == ("lat", "lon")
        np.testing.assert_allclose(converted.values, [[clay_val, sand_val]], rtol=0.0, atol=0.0)


@pytest.mark.parametrize(
    "soil_values,dims",
    [
        (np.array(["clay", "sand"]), ["col"]),
        (np.array([["clay", "sand"], ["sand", "clay"]]), ["lat", "lon"]),
        (np.array(b"sand", dtype="S100"), []),
    ],
)
def test_soil_properties_shapes_and_string_dtypes(soil_values, dims):
    comp = climt.SoilProperties()
    state = {
        "time": datetime(2000, 1, 1),
        "soil_type": DataArray(
            soil_values, dims=dims, attrs={"units": "dimensionless"}
        ),
    }
    out = comp(state)
    str_vals = soil_values.astype(str)
    for name, (clay_val, units) in EXPECTED_CLAY.items():
        sand_val, _ = EXPECTED_SAND[name]
        expected = np.where(str_vals == "clay", clay_val, sand_val)
        converted = out[name].to_units(units)
        assert converted.shape == soil_values.shape
        np.testing.assert_allclose(converted.values, expected, rtol=0.0, atol=0.0)


def test_unknown_soil_type_raises():
    comp = climt.SoilProperties()
    state = {
        "time": datetime(2000, 1, 1),
        "soil_type": DataArray(
            np.array([b"clay", b"loam"], dtype="S100"),
            dims=["col"],
            attrs={"units": "dimensionless"},
        ),
    }
    with pytest.raises(ValueError) as excinfo:
        comp(state)
    msg = str(excinfo.value)
    assert "loam" in msg
    assert "clay" in msg
    assert "sand" in msg


def test_registry_defaults():
    assert default_values["surface_roughness_length"]["value"] == pytest.approx(3.21e-5)
    assert default_values["surface_roughness_length"]["units"] == "m"
    assert default_values["surface_drag_coefficient_for_heat_in_air"]["value"] == pytest.approx(0.0011)
    assert default_values["surface_drag_coefficient_for_momentum_in_air"]["value"] == pytest.approx(0.0011)
    for derived in (
        "soil_porosity",
        "albedo_of_wet_soil",
        "soil_water_retention_exponent",
        "soil_hydraulic_conductivity_at_saturation",
        "soil_suction_at_saturation",
        "thermal_conductivity_of_soil",
        "density_of_soil",
    ):
        assert derived not in default_values
