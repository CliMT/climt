from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl._core.backend import DataArrayBackend

from climt import SimpleBoundaryLayer, SlabSurface, get_default_state, get_grid
from climt._components.codron_ocean.coupling import SurfaceForcingAccumulator
from climt._core.unyt_backend import UnytBackend, UnytStateContainer


@pytest.fixture(autouse=True, params=["dataarray", "unyt"])
def backend(request):
    saved = sympl.get_backend()
    sympl.set_backend(DataArrayBackend() if request.param == "dataarray" else UnytBackend())
    yield request.param
    sympl.set_backend(saved)

RAD = (
    "downwelling_shortwave_flux_in_air",
    "upwelling_shortwave_flux_in_air",
    "downwelling_longwave_flux_in_air",
    "upwelling_longwave_flux_in_air",
)


def _container(values, dims, units):
    if isinstance(sympl.get_backend(), UnytBackend):
        return UnytStateContainer(np.array(values, dtype=float), dims=dims, attrs={"units": units})
    return sympl.DataArray(np.array(values, dtype=float), dims=dims, attrs={"units": units})


def _slab_state(nx=4, ny=3):
    slab = SlabSurface()
    state = get_default_state([slab], grid_state=get_grid(nx=nx, ny=ny, nz=10))
    rng = np.random.default_rng(1)
    for i, name in enumerate(RAD):
        arr = state[name]
        arr.values[...] = 100.0 + 50.0 * i + 20.0 * rng.random(arr.shape)
    for name in ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux"):
        arr = state[name]
        arr.values[...] = 10.0 + 30.0 * rng.random(arr.shape)
    ref = state["surface_upward_latent_heat_flux"]
    shape, dims = ref.shape, list(ref.dims)
    state["surface_downward_eastward_stress"] = _container(rng.standard_normal(shape) * 0.1, dims, "N m^-2")
    state["surface_downward_northward_stress"] = _container(np.full(shape, 0.05), dims, "N m^-2")
    return slab, state


def _expected_F(state):
    def sfc(name):
        arr = state[name]
        return np.take(np.asarray(arr.values), 0, axis=list(arr.dims).index("interface_levels"))
    return (
        sfc("downwelling_shortwave_flux_in_air") - sfc("upwelling_shortwave_flux_in_air")
        + sfc("downwelling_longwave_flux_in_air") - sfc("upwelling_longwave_flux_in_air")
        - state["surface_upward_sensible_heat_flux"].values
        - state["surface_upward_latent_heat_flux"].values
    )


def test_mean_of_constant_inputs():
    _, state = _slab_state()
    acc = SurfaceForcingAccumulator()
    with pytest.raises(ValueError):
        acc.mean()
    for _ in range(6):
        acc.add(state)
    assert acc.count == 6
    out = acc.mean()
    np.testing.assert_allclose(out["surface_net_downward_heat_flux"], _expected_F(state), rtol=1e-12)
    np.testing.assert_allclose(out["surface_downward_eastward_stress"], state["surface_downward_eastward_stress"].values, rtol=1e-12)
    np.testing.assert_allclose(out["surface_downward_northward_stress"], state["surface_downward_northward_stress"].values, rtol=1e-12)
    assert out["surface_net_downward_heat_flux"].shape == state["surface_temperature"].shape
    # later in-place changes must not alias the accumulated values
    state["surface_downward_eastward_stress"].values[...] = 99.0
    np.testing.assert_allclose(acc.mean()["surface_downward_eastward_stress"], out["surface_downward_eastward_stress"])
    acc.reset()
    assert acc.count == 0
    with pytest.raises(ValueError):
        acc.mean()


def test_net_flux_matches_slab_surface():
    slab, state = _slab_state()
    assert (state["area_type"].values.astype(str) == "sea").all()
    state["ocean_heat_transport_convergence"].values[...] = 0.0
    tend, _ = slab(state)
    acc = SurfaceForcingAccumulator()
    acc.add(state)
    F = acc.mean()["surface_net_downward_heat_flux"]
    slab_F = (
        tend["surface_temperature"].values
        * state["surface_material_density"].values
        * state["ocean_mixed_layer_thickness"].values
        * state["surface_thermal_capacity"].values
    )
    assert np.ptp(F) > 1.0
    np.testing.assert_allclose(F, slab_F, rtol=1e-12)


def test_stress_sign():
    pbl = SimpleBoundaryLayer(surface_fluxes="bulk")
    state = get_default_state([pbl, SlabSurface()], grid_state=get_grid(nx=1, ny=1, nz=10))
    state["eastward_wind"].values[...] = 5.0
    diags, _ = pbl(state, timedelta(minutes=10))
    assert (diags["surface_downward_eastward_stress"].values > 0).all()
    state.update(diags)
    acc = SurfaceForcingAccumulator()
    acc.add(state)
    assert (acc.mean()["surface_downward_eastward_stress"] > 0).all()


def test_mean_of_two_different_states():
    _, a = _slab_state()
    _, b = _slab_state()
    for name in RAD + ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux"):
        b[name].values[...] = 2.0 * a[name].values + 7.0
    b["surface_downward_eastward_stress"].values[...] = -3.0 * a["surface_downward_eastward_stress"].values
    b["surface_downward_northward_stress"].values[...] = 0.2
    acc = SurfaceForcingAccumulator()
    acc.add(a)
    acc.add(b)
    assert acc.count == 2
    out = acc.mean()
    np.testing.assert_allclose(
        out["surface_net_downward_heat_flux"], 0.5 * (_expected_F(a) + _expected_F(b)), rtol=1e-12)
    for key, name in (("surface_downward_eastward_stress", "surface_downward_eastward_stress"),
                      ("surface_downward_northward_stress", "surface_downward_northward_stress")):
        np.testing.assert_allclose(
            out[key], 0.5 * (np.asarray(a[name].values) + np.asarray(b[name].values)), rtol=1e-12)
