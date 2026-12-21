from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

import climt
from climt import (
    MonthlyAlbedo,
    MonthlyClimatology,
    SecondBEST,
    SoilProperties,
    SurfaceLayerDrag,
    get_default_state,
    get_grid,
)


ALBEDO_VARIABLES = {
    "surface_albedo_for_direct_shortwave": "albedo_vis_black",
    "surface_albedo_for_diffuse_shortwave": "albedo_vis_white",
    "surface_albedo_for_direct_near_infrared": "albedo_nir_black",
    "surface_albedo_for_diffuse_near_infrared": "albedo_nir_white",
}


def _write_albedo_dataset(path, grid, seed=11):
    lat = np.asarray(grid["latitude"].values[:, 0], dtype=float)
    lon = np.asarray(grid["longitude"].values[0, :], dtype=float)
    rng = np.random.default_rng(seed)
    data_vars = {}
    for offset, var_name in enumerate(ALBEDO_VARIABLES.values()):
        base = 0.1 + 0.05 * offset
        values = base + 0.05 * rng.random((12, lat.size, lon.size))
        data_vars[var_name] = (
            ("month", "lat", "lon"),
            values,
            {"units": "dimensionless"},
        )
    ds = xr.Dataset(
        data_vars,
        coords={"month": np.arange(1, 13), "lat": lat, "lon": lon},
    )
    if path is not None:
        ds.to_netcdf(path)
    return ds


def test_monthly_albedo_mid_month(tmp_path):
    grid = get_grid(nx=3, ny=2)
    nc_path = tmp_path / "albedo.nc"
    _write_albedo_dataset(nc_path, grid)

    comp = MonthlyAlbedo(nc_path, ALBEDO_VARIABLES)
    state = get_default_state([comp], grid_state=grid)
    state["time"] = datetime(2001, 1, 16, 12, 0)

    out = comp(state)
    for field_name, var_name in ALBEDO_VARIABLES.items():
        clim = MonthlyClimatology(nc_path, var_name, field_name, "dimensionless")
        expected = clim(state["time"])
        got = out[field_name].to_units("dimensionless")
        assert got.dims == ("lat", "lon")
        np.testing.assert_allclose(got.values, expected, rtol=1e-14, atol=1e-14)


def test_monthly_albedo_validates_variables_keys(tmp_path):
    grid = get_grid(nx=3, ny=2)
    ds = _write_albedo_dataset(None, grid)

    missing = dict(ALBEDO_VARIABLES)
    missing.pop("surface_albedo_for_diffuse_near_infrared")
    with pytest.raises(ValueError, match="variables"):
        MonthlyAlbedo(ds, missing)

    extra = dict(ALBEDO_VARIABLES)
    extra["unexpected_field"] = "albedo_vis_black"
    with pytest.raises(ValueError, match="variables"):
        MonthlyAlbedo(ds, extra)


def test_monthly_albedo_rejects_wrong_grid(tmp_path):
    small_grid = get_grid(nx=3, ny=2)
    nc_path = tmp_path / "albedo.nc"
    _write_albedo_dataset(nc_path, small_grid)

    comp = MonthlyAlbedo(nc_path, ALBEDO_VARIABLES)
    big_grid = get_grid(nx=4, ny=3)
    big_state = get_default_state([comp], grid_state=big_grid)
    with pytest.raises(ValueError, match="grid"):
        comp(big_state)

    # Same shape as file, shifted latitude values must also be rejected.
    shifted_grid = get_grid(nx=3, ny=2)
    shifted_grid["latitude"].values[...] += 1.0
    shifted_state = get_default_state([comp], grid_state=shifted_grid)
    with pytest.raises(ValueError, match="grid"):
        comp(shifted_state)


def test_monthly_albedo_accepts_open_dataset_and_2d_array_call():
    grid = get_grid(nx=3, ny=2)
    ds = _write_albedo_dataset(None, grid)
    comp = MonthlyAlbedo(ds, ALBEDO_VARIABLES)

    raw_state = {
        "time": datetime(2001, 7, 16, 12, 0),
        "latitude": np.asarray(grid["latitude"].values, dtype=float),
        "longitude": np.asarray(grid["longitude"].values, dtype=float) - 360.0,
    }
    out = comp.array_call(raw_state)
    for field_name, var_name in ALBEDO_VARIABLES.items():
        clim = MonthlyClimatology(ds, var_name, field_name, "dimensionless")
        expected = clim(raw_state["time"])
        assert out[field_name].shape == (2, 3)
        np.testing.assert_allclose(out[field_name], expected, rtol=1e-14, atol=1e-14)


def test_monthly_albedo_exported():
    assert climt.MonthlyAlbedo is MonthlyAlbedo
    assert MonthlyAlbedo in climt.__all__
    assert MonthlyAlbedo in climt._components.__all__


@pytest.mark.xfail(strict=True, reason="SecondBEST gains diagnostics= in Task 5")
def test_monthly_albedo_swaps_into_second_best(tmp_path):
    grid = get_grid(nx=3, ny=2, nz=10, n_soil_interface_levels=4)
    nc_path = tmp_path / "albedo.nc"
    _write_albedo_dataset(nc_path, grid)

    comp = SecondBEST(
        diagnostics=[
            SoilProperties(),
            SurfaceLayerDrag(),
            MonthlyAlbedo(nc_path, ALBEDO_VARIABLES),
        ]
    )
    state = get_default_state([comp], grid_state=grid)
    state["time"] = datetime(2001, 1, 16, 12, 0)
    state["area_type"].values[0, :] = "land"
    state["area_type"].values[1, :] = "sea"

    diag, _ = comp(state, timedelta(seconds=600))
    for field_name, var_name in ALBEDO_VARIABLES.items():
        clim = MonthlyClimatology(nc_path, var_name, field_name, "dimensionless")
        expected = clim(state["time"])
        got = diag[field_name].to_units("dimensionless").values
        np.testing.assert_allclose(got[0, :], expected[0, :], rtol=1e-14, atol=1e-14)
