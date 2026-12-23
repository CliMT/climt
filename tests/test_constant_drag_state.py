"""Constant-drag surfaces read surface_drag_coefficient_for_heat_in_air from the state.

Each consumer's turbulent flux is proportional to the drag coefficient, so doubling the
state's value doubles the flux; the old ``bulk_coefficient`` keywords are gone.
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import BucketHydrology, ConstantDrag, DataOcean, LandIceSurface
from climt._core.initialization import default_values
from climt._components.sea_ice_itd.component import ThicknessDistributionSeaIce, flux_derivative
from climt._components.sea_ice_itd.params import SeaIceParameters
from climt._core.diagnostic_lists import run_diagnostics

from .test_bucket_fluxes import _flux_state, _scalar
from .test_sea_ice_itd_component import _state as ice_state
from .test_simple_boundary_layer import _column_state
from .test_surfaces import (CoupledSurface, Surface, SH, advance, earth_state, slab, sst_dataset,
                            values)

DRAG = "surface_drag_coefficient_for_heat_in_air"
DEFAULT = default_values[DRAG]["value"]


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _drag_field(like, value):
    """The drag coefficient on the cells of ``like``, as a dimensionless quantity."""
    return sympl.DataArray(np.full(like.shape, value), dims=like.dims,
                           attrs={"units": "dimensionless"})


def _both_ways(run):
    """``run(diagnostics, state_drag)`` for ConstantDrag(d) and for ``diagnostics=[]`` + state."""
    out = {}
    for drag in (0.001, 0.002):
        out[drag] = (run([ConstantDrag(drag)], None), run([], drag))
    return out


def test_constant_drag_defaults_to_the_registry_value():
    assert ConstantDrag()._drag_coefficient == DEFAULT == 0.0011


def test_bucket_sensible_flux_follows_the_drag():
    def run(diagnostics, state_drag):
        comp, state = _flux_state(diagnostics=diagnostics)
        if state_drag is not None:
            state[DRAG].values[:] = state_drag
        out, _ = comp(state, timedelta(seconds=1))
        return _scalar(out["surface_upward_sensible_heat_flux"])
    flux = _both_ways(run)
    for drag in (0.001, 0.002):
        assert flux[drag][0] == pytest.approx(flux[drag][1], rel=1e-12)
    assert flux[0.002][0] == pytest.approx(2.0 * flux[0.001][0], rel=1e-12)


def test_coupled_surface_bulk_flux_follows_the_drag():
    def run(diagnostics, state_drag):
        state, sea, _, _ = earth_state(land=False, land_ice=False)
        if state_drag is not None:
            state[DRAG] = _drag_field(state["surface_temperature"], state_drag)
        surface = CoupledSurface([Surface(slab(), "sea")], diagnostics=diagnostics)
        state.update(surface.prime(state, recompute=True))
        out = advance(state, surface)
        assert DRAG not in out          # a wrapper returns no field the state may carry
        return values(out[SH])
    sensible = _both_ways(run)
    for drag in (0.001, 0.002):
        np.testing.assert_allclose(sensible[drag][0], sensible[drag][1], rtol=1e-12)
    np.testing.assert_allclose(sensible[0.002][0], 2.0 * sensible[0.001][0], rtol=1e-12)


def test_data_ocean_flux_follows_the_drag():
    n = 3

    def run(diagnostics, state_drag):
        state = {
            "time": datetime(2000, 1, 15),
            "latitude": np.array([-30.0, 0.0, 30.0]), "longitude": np.array([10.0, 20.0, 30.0]),
            "area_type": np.array(["sea"] * n), "surface_temperature": np.full(n, 290.0),
            "eastward_wind": np.full(n, 4.0), "northward_wind": np.full(n, 3.0),
            "air_temperature": np.full(n, 285.0), "specific_humidity": np.full(n, 0.004),
            "surface_specific_humidity": np.full(n, 0.01), "air_density": np.full(n, 1.2)}
        if state_drag is not None:
            state[DRAG] = np.full(n, state_drag)
        ocean = DataOcean(sst_dataset(), compute_fluxes=True, diagnostics=diagnostics)
        return ocean.array_call(state)["surface_upward_sensible_heat_flux"]
    sensible = _both_ways(run)
    for drag in (0.001, 0.002):
        np.testing.assert_allclose(sensible[drag][0], sensible[drag][1], rtol=1e-12)
    np.testing.assert_allclose(sensible[0.002][0], 2.0 * sensible[0.001][0], rtol=1e-12)


def test_land_ice_surface_flux_follows_the_drag():
    n = 2
    mask = np.array([True, True])

    def run(diagnostics, state_drag):
        model = LandIceSurface(implicit_fluxes=True, diagnostics=diagnostics)
        state = {"air_temperature": np.full((2, n), 260.0), "specific_humidity": np.full((2, n), 5e-4),
                 "northward_wind": np.full((2, n), 3.0), "eastward_wind": np.full((2, n), 4.0),
                 "air_pressure": np.full((2, n), 99000.0), "surface_air_pressure": np.full(n, 1e5),
                 "area_type": np.array(["land_ice"] * n)}
        if state_drag is not None:
            state[DRAG] = np.full(n, state_drag)
        list_out = run_diagnostics(model._diagnostics, state)
        return model._linearised_fluxes(state, mask, np.full(n, 250.0), list_out)["derivative_sensible"]
    sensible = _both_ways(run)
    for drag in (0.001, 0.002):
        np.testing.assert_allclose(sensible[drag][0], sensible[drag][1], rtol=1e-12)
    np.testing.assert_allclose(sensible[0.002][0], 2.0 * sensible[0.001][0], rtol=1e-12)


def test_sea_ice_flux_derivative_follows_the_drag():
    t = np.array([250.0])
    sigma = sympl.get_constant("stefan_boltzmann_constant", "W m^-2 K^-4")
    turbulent = {drag: flux_derivative(t, 255.0, 99000.0, 101000.0, 8.0, np.array([drag]))
                 - 4.0 * sigma * t ** 3 for drag in (0.001, 0.002)}
    np.testing.assert_allclose(turbulent[0.002], 2.0 * turbulent[0.001], rtol=1e-12)
    assert not hasattr(SeaIceParameters(), "bulk_coefficient")


def test_sea_ice_component_uses_the_drag():
    """The non-implicit step: the drag enters D, so the step moves with it; ``diagnostics=[]``
    and the state's value give the same step as ``ConstantDrag``, and the default is 0.0011."""
    dt = timedelta(hours=1)

    def run(diagnostics, state_drag):
        state = ice_state()
        if state_drag is not None:
            state[DRAG] = _drag_field(state["surface_temperature"], state_drag)
        ice = ThicknessDistributionSeaIce(diagnostics=diagnostics)
        out, new = ice(state, dt)
        return np.asarray(new["surface_temperature"]), out
    cold = _both_ways(run)
    for drag in (0.001, 0.002):
        np.testing.assert_allclose(cold[drag][0][0], cold[drag][1][0], rtol=1e-12)
    assert not np.allclose(cold[0.001][0][0], cold[0.002][0][0], rtol=0, atol=1e-9)
    default, out = run(None, None)
    np.testing.assert_allclose(default, run([ConstantDrag(DEFAULT)], None)[0], rtol=1e-14)
    assert DRAG not in out


def test_boundary_layer_drag_does_not_enter_bucket_unless_asked():
    """SimpleBoundaryLayer reports its own, stability-dependent drag. BucketHydrology after it
    uses 0.0011 by default (as before) and the boundary layer's with ``diagnostics=[]``; the
    state keeps the boundary layer's drag, as the bucket does not report it."""
    layer = climt.SimpleBoundaryLayer(surface_fluxes="external")
    layer_state = _column_state(layer)
    layer_diagnostics, _ = layer(layer_state, timestep=timedelta(seconds=600))
    boundary_layer_drag = _scalar(layer_diagnostics[DRAG])
    assert boundary_layer_drag != pytest.approx(DEFAULT, rel=1e-3)

    def sensible(diagnostics):
        comp, state = _flux_state(diagnostics=diagnostics)
        state[DRAG] = _drag_field(state["surface_temperature"], boundary_layer_drag)
        out, _ = comp(state, timedelta(seconds=1))
        return _scalar(out["surface_upward_sensible_heat_flux"]), out

    by_default, out = sensible(None)
    reference, _ = sensible([ConstantDrag(DEFAULT)])
    assert by_default == pytest.approx(reference, rel=1e-14)
    assert DRAG not in out          # not reported: the state keeps the boundary layer's drag
    asked, out = sensible([])
    assert asked == pytest.approx(by_default * boundary_layer_drag / DEFAULT, rel=1e-12)
    assert DRAG not in out


def test_a_second_drag_writer_in_the_list_is_refused():
    with pytest.raises(ValueError, match="Duplicate diagnostic"):
        BucketHydrology(diagnostics=[ConstantDrag(), ConstantDrag(0.002)])


def test_no_bulk_coefficient_keyword_remains():
    with pytest.raises(TypeError):
        BucketHydrology(bulk_coefficient=0.0011)
    with pytest.raises(TypeError):
        ThicknessDistributionSeaIce(bulk_coefficient=0.0011)


def test_no_consumer_reports_the_drag():
    """The boundary layer stays the only writer of the drag in the state."""
    for component in (BucketHydrology(), BucketHydrology(num_layers=2),
                      DataOcean(sst_dataset(), compute_fluxes=True),
                      LandIceSurface(implicit_fluxes=True), ThicknessDistributionSeaIce()):
        assert DRAG not in component.diagnostic_properties, type(component).__name__
