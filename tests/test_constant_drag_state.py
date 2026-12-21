"""Constant-drag surfaces read surface_drag_coefficient_for_heat_in_air from the state.

Each consumer's turbulent flux is proportional to the drag coefficient, so doubling the
state's value doubles the flux; the old ``bulk_coefficient`` keywords are gone.
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

from climt import BucketHydrology, DataOcean, LandIceSurface
from climt._components.sea_ice_itd.component import ThicknessDistributionSeaIce, flux_derivative
from climt._components.sea_ice_itd.params import SeaIceParameters
from climt._core.surface_fluxes import bulk_fluxes

from .test_bucket_fluxes import _flux_state, _scalar
from .test_surfaces import (CoupledSurface, Surface, SH, advance, earth_state, slab, sst_dataset,
                            values)

DRAG = "surface_drag_coefficient_for_heat_in_air"


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def test_bucket_sensible_flux_follows_the_state_drag():
    flux = {}
    for drag in (0.001, 0.002):
        comp, state = _flux_state()
        state[DRAG].values[:] = drag
        diagnostics, _ = comp(state, timedelta(seconds=1))
        flux[drag] = _scalar(diagnostics["surface_upward_sensible_heat_flux"])
    assert flux[0.002] == pytest.approx(2.0 * flux[0.001], rel=1e-12)


def test_coupled_surface_bulk_flux_follows_the_state_drag():
    sensible = {}
    for drag in (0.001, 0.002):
        state, sea, _, _ = earth_state(land=False, land_ice=False)
        state[DRAG].values[:] = drag
        surface = CoupledSurface([Surface(slab(), "sea")])
        state.update(surface.prime(state, recompute=True))
        sensible[drag] = values(advance(state, surface)[SH])
    np.testing.assert_allclose(sensible[0.002], 2.0 * sensible[0.001], rtol=1e-12)


def test_data_ocean_flux_follows_the_state_drag():
    n = 3
    sensible = {}
    for drag in (0.001, 0.002):
        state = {
            "time": datetime(2000, 1, 15),
            "latitude": np.array([-30.0, 0.0, 30.0]), "longitude": np.array([10.0, 20.0, 30.0]),
            "area_type": np.array(["sea"] * n), "surface_temperature": np.full(n, 290.0),
            "eastward_wind": np.full(n, 4.0), "northward_wind": np.full(n, 3.0),
            "air_temperature": np.full(n, 285.0), "specific_humidity": np.full(n, 0.004),
            "surface_specific_humidity": np.full(n, 0.01), "air_density": np.full(n, 1.2),
            DRAG: np.full(n, drag)}
        sensible[drag] = DataOcean(sst_dataset(), compute_fluxes=True).array_call(state)[
            "surface_upward_sensible_heat_flux"]
    np.testing.assert_allclose(sensible[0.002], 2.0 * sensible[0.001], rtol=1e-12)


def test_land_ice_surface_flux_follows_the_state_drag():
    n = 2
    model = LandIceSurface(implicit_fluxes=True)
    mask = np.array([True, True])
    sensible = {}
    for drag in (0.001, 0.002):
        state = {"air_temperature": np.full((2, n), 260.0), "specific_humidity": np.full((2, n), 5e-4),
                 "northward_wind": np.full((2, n), 3.0), "eastward_wind": np.full((2, n), 4.0),
                 "air_pressure": np.full((2, n), 99000.0), "surface_air_pressure": np.full(n, 1e5),
                 DRAG: np.full(n, drag)}
        sensible[drag] = model._linearised_fluxes(state, mask, np.full(n, 250.0))["derivative_sensible"]
    np.testing.assert_allclose(sensible[0.002], 2.0 * sensible[0.001], rtol=1e-12)


def test_sea_ice_flux_derivative_follows_the_state_drag():
    t = np.array([250.0])
    sigma = sympl.get_constant("stefan_boltzmann_constant", "W m^-2 K^-4")
    turbulent = {drag: flux_derivative(t, 255.0, 99000.0, 101000.0, 8.0, np.array([drag]))
                 - 4.0 * sigma * t ** 3 for drag in (0.001, 0.002)}
    np.testing.assert_allclose(turbulent[0.002], 2.0 * turbulent[0.001], rtol=1e-12)
    assert not hasattr(SeaIceParameters(), "bulk_coefficient")


def test_no_bulk_coefficient_keyword_remains():
    with pytest.raises(TypeError):
        BucketHydrology(bulk_coefficient=0.0011)
    with pytest.raises(TypeError):
        ThicknessDistributionSeaIce(bulk_coefficient=0.0011)
