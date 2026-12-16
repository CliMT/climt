"""The Earth driver's surface coupling (examples/simcloud_test/amip_runs.py), without its dycore."""
import importlib.util
import os
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import DataArray

from .test_coupled_surface import write_climatology
from .test_surfaces import ALBEDOS, add_land_ice, advance, earth_state, sst_dataset, values

pytest.importorskip("gfs_dynamical_core")


@pytest.fixture(scope="module")
def driver():
    path = os.path.join(os.path.dirname(__file__), "..", "examples", "simcloud_test", "amip_runs.py")
    spec = importlib.util.spec_from_file_location("amip_runs", path)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)        # the driver sets the thread-count variables
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


@pytest.mark.parametrize("radiation", ["rrtmg", "grey"])
@pytest.mark.parametrize("ocean", ["data", "slab", "slab-fixed", "codron"])
def test_surface_steps_for_every_ocean(driver, ocean, radiation, tmp_path):
    state, sea, land, ice = earth_state()
    if radiation == "rrtmg":        # its default state has the albedos
        add_land_ice(state)
    heat_convergence = None
    if ocean == "slab-fixed":
        heat_convergence = write_climatology(
            tmp_path / "q.nc", state, np.zeros((12,) + sea.shape), name="ocean_mixed_layer_heat_convergence")
    surface = driver.build_surface(driver.build_ocean(ocean, sst_dataset(), heat_convergence), radiation)
    assert [s.name for s in surface.surfaces] == ["sea", "land", "land_ice"]
    assert surface.surfaces[0].interval == (None if ocean == "data" else timedelta(hours=1))
    state.update(surface.prime(state, recompute=True))     # fills the land-ice fields
    for step in range(1, 7):
        before = values(state["surface_temperature"]).copy()
        advance(state, surface)
        assert surface.state_on_boundary() == (ocean == "data" or step == 6)
    for cells in (land, ice):
        assert np.any(values(state["surface_temperature"])[cells] != before[cells])
    checks = driver.surface_budget_checks(surface)
    assert set(checks) == {"interface residual"} | (set() if ocean == "data" else {"sea closure"})
    assert checks["interface residual"] < 1e-12
    assert all((name in state) == (radiation == "rrtmg") for name in ALBEDOS)


def test_start_file_from_the_old_coupling(driver):
    """Its land_ice_thickness is LandMask's (lat, lon) map; LandIceSurface needs its columns'."""
    state, _, _, ice = earth_state()
    surface = driver.build_surface(driver.build_ocean("data", sst_dataset()))
    land_ice = surface.surfaces[2].model
    state.update(land_ice.initial_fields(state))
    assert driver.fields_from_old_coupling(state, surface) == []
    state["land_ice_thickness"] = DataArray(np.where(ice, 3000.0, 0.0), dims=("lat", "lon"),
                                            attrs={"units": "m"})
    assert driver.fields_from_old_coupling(state, surface) == ["land_ice_thickness"]
    del state["land_ice_thickness"]
    assert driver.fields_from_old_coupling(state, surface) == ["land_ice_thickness"]
    state.update(surface.prime(state, recompute=True))
    assert driver.fields_from_old_coupling(state, surface) == []
    np.testing.assert_array_equal(values(state["land_ice_thickness"]), np.full(ice.sum(), 100.0))
