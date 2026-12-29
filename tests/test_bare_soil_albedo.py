from datetime import datetime

import numpy as np
from sympl import DataArray

import climt
from climt import BareSoilAlbedo


def test_bare_soil_albedo_values():
    comp = BareSoilAlbedo()
    # Clay: albedo_of_wet_soil = 0.12, soil_porosity = 0.6.
    # Two columns: W = 0 (dry) and W = 1 (saturated).
    # Deeper soil nodes should be ignored; only the top node (index -1) is used.
    soil_liquid = np.array(
        [
            [0.3, 0.1],
            [0.4, 0.2],
            [0.0, 0.6],
        ],
        dtype=np.float64,
    )
    state = {
        "time": datetime(2000, 1, 1),
        "albedo_of_wet_soil": DataArray(
            np.array([0.12, 0.12]),
            dims=["col"],
            attrs={"units": "dimensionless"},
        ),
        "soil_porosity": DataArray(
            np.array([0.6, 0.6]),
            dims=["col"],
            attrs={"units": "dimensionless"},
        ),
        "soil_liquid_water_content": DataArray(
            soil_liquid,
            dims=["soil_interface_levels", "col"],
            attrs={"units": "m^3/m^3"},
        ),
    }

    out = comp(state)
    expected_vis = np.array([0.18, 0.12])
    expected_nir = np.array([0.36, 0.24])

    for name in (
        "surface_albedo_for_direct_shortwave",
        "surface_albedo_for_diffuse_shortwave",
    ):
        got = out[name].to_units("dimensionless")
        assert got.dims == ("col",)
        np.testing.assert_allclose(got.values, expected_vis, rtol=1e-14, atol=0.0)

    for name in (
        "surface_albedo_for_direct_near_infrared",
        "surface_albedo_for_diffuse_near_infrared",
    ):
        got = out[name].to_units("dimensionless")
        assert got.dims == ("col",)
        np.testing.assert_allclose(got.values, expected_nir, rtol=1e-14, atol=0.0)


def test_bare_soil_albedo_nan_cells():
    comp = BareSoilAlbedo()
    # 4 cells:
    # 0: valid clay at W = 0.5 -> vis = 0.12 + 0.06 * 0.5 = 0.15, nir = 0.30
    # 1: NaN albedo_of_wet_soil
    # 2: NaN soil_porosity
    # 3: NaN top soil_liquid_water_content
    state = {
        "albedo_of_wet_soil": np.array([0.12, np.nan, 0.20, 0.12]),
        "soil_porosity": np.array([0.6, 0.6, np.nan, 0.6]),
        "soil_liquid_water_content": np.array(
            [
                [0.1, 0.1, 0.1, 0.1],
                [0.3, 0.3, 0.2, np.nan],
            ]
        ),
    }

    out = comp.array_call(state)
    for name in (
        "surface_albedo_for_direct_shortwave",
        "surface_albedo_for_diffuse_shortwave",
    ):
        vals = out[name]
        assert np.isclose(vals[0], 0.15, rtol=1e-14, atol=0.0)
        assert np.all(np.isnan(vals[1:]))

    for name in (
        "surface_albedo_for_direct_near_infrared",
        "surface_albedo_for_diffuse_near_infrared",
    ):
        vals = out[name]
        assert np.isclose(vals[0], 0.30, rtol=1e-14, atol=0.0)
        assert np.all(np.isnan(vals[1:]))


def test_bare_soil_albedo_exported():
    assert climt.BareSoilAlbedo is BareSoilAlbedo
