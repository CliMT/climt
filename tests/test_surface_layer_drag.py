import numpy as np
import pytest
from sympl import get_constant

import climt
from climt import SurfaceLayerDrag
from climt._components.surface_layer_diagnostics.kernels import (
    best_drag,
    lowest_level_height,
)


def _constants():
    return (
        get_constant("von_karman_constant", "dimensionless"),
        get_constant("gravitational_acceleration", "m/s^2"),
        get_constant("gas_constant_of_dry_air", "J/kg/degK"),
    )


def _drag_state(u1, v1, t1, ts, p1, ps, z0, area, nlev=3):
    def lev(x):
        return np.tile(np.asarray(x, dtype=np.float64), (nlev, 1))

    return {
        "air_temperature": lev(t1),
        "eastward_wind": lev(u1),
        "northward_wind": lev(v1),
        "air_pressure": lev(p1),
        "surface_air_pressure": np.asarray(ps, dtype=np.float64),
        "surface_temperature": np.asarray(ts, dtype=np.float64),
        "surface_roughness_length": np.asarray(z0, dtype=np.float64),
        "area_type": np.asarray(area),
    }


def test_drag_matches_kernel():
    kappa, g, rd = _constants()
    # Three cells: land (unstable), sea (stable), land (stable) with distinct z0
    t1 = np.array([285.0, 290.0, 275.0])
    ts = np.array([292.0, 286.0, 270.0])  # unstable, stable, stable
    u1 = np.array([4.0, -3.0, 6.0])
    v1 = np.array([3.0, 4.0, -8.0])
    p1 = np.array([99500.0, 100200.0, 98500.0])
    ps = np.array([100000.0, 101000.0, 99000.0])
    z0 = np.array([0.01, 3.21e-5, 0.05])
    area = np.array(["land", "sea", "land"])

    state = _drag_state(u1, v1, t1, ts, p1, ps, z0, area)
    out = SurfaceLayerDrag().array_call(state)

    z1 = lowest_level_height(np, t1, p1, ps, rd, g)
    wind = np.maximum(np.hypot(u1, v1), 1.0)
    over_sea = np.array([False, True, False])
    ref_cdm, ref_cdh, _ = best_drag(z1, z0, wind, ts, t1, over_sea, kappa, g)

    np.testing.assert_allclose(
        out["surface_drag_coefficient_for_momentum_in_air"],
        ref_cdm,
        rtol=1e-14,
        atol=0.0,
    )
    np.testing.assert_allclose(
        out["surface_drag_coefficient_for_heat_in_air"],
        ref_cdh,
        rtol=1e-14,
        atol=0.0,
    )


def test_drag_calm_air_uses_floor():
    kappa, g, rd = _constants()
    t1 = np.array([288.0, 288.0, 288.0])
    ts = np.array([293.0, 283.0, 288.0])
    u1 = np.array([0.0, 0.2, 0.0])
    v1 = np.array([0.0, -0.3, 0.0])
    p1 = np.array([100000.0, 100000.0, 100500.0])  # last clamps z1 to 2.0
    ps = np.array([100500.0, 100500.0, 100000.0])
    z0 = np.array([0.01, 3.21e-5, 0.001])
    area = np.array(["land", "sea", "sea_ice"])

    state = _drag_state(u1, v1, t1, ts, p1, ps, z0, area)
    for min_wind in (1.0, 2.5):
        comp = SurfaceLayerDrag(minimum_wind_speed=min_wind)
        out = comp.array_call(state)
        z1 = lowest_level_height(np, t1, p1, ps, rd, g)
        wind = np.full_like(u1, min_wind)
        over_sea = np.array([False, True, True])
        ref_cdm, ref_cdh, _ = best_drag(z1, z0, wind, ts, t1, over_sea, kappa, g)
        assert np.all(np.isfinite(out["surface_drag_coefficient_for_momentum_in_air"]))
        assert np.all(np.isfinite(out["surface_drag_coefficient_for_heat_in_air"]))
        np.testing.assert_allclose(
            out["surface_drag_coefficient_for_momentum_in_air"],
            ref_cdm,
            rtol=1e-14,
            atol=0.0,
        )
        np.testing.assert_allclose(
            out["surface_drag_coefficient_for_heat_in_air"],
            ref_cdh,
            rtol=1e-14,
            atol=0.0,
        )


def test_lowest_level_height_floor():
    kappa, g, rd = _constants()
    t1 = np.array([280.0, 280.0])
    p1 = np.array([100000.0, 101000.0])
    ps = np.array([100000.0, 100000.0])
    z1 = lowest_level_height(np, t1, p1, ps, rd, g)
    np.testing.assert_allclose(z1, [2.0, 2.0], rtol=0.0, atol=0.0)


def test_call_with_default_state():
    comp = SurfaceLayerDrag()
    state = climt.get_default_state([comp], grid_state=climt.get_grid(nx=4))
    state["surface_temperature"].values[...] = state["air_temperature"].values[0] + 3.0
    state["eastward_wind"].values[...] = 5.0
    state["surface_roughness_length"].values[...] = 0.01
    area = state["area_type"].values
    area[...] = "sea"
    area.reshape(-1)[::2] = "land"

    out = comp(state)
    for name in comp.diagnostic_properties:
        assert np.all(np.isfinite(out[name].values)), name


@pytest.mark.jax
def test_jax_parity_and_calm_grad():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    t1 = np.array([285.0, 290.0, 275.0, 288.0])
    ts = np.array([292.0, 286.0, 270.0, 293.0])
    u1 = np.array([4.0, -3.0, 0.2, 0.0])
    v1 = np.array([3.0, 4.0, -0.1, 0.0])
    p1 = np.array([99500.0, 100200.0, 98500.0, 100500.0])
    ps = np.array([100000.0, 101000.0, 99000.0, 100000.0])
    z0 = np.array([0.01, 3.21e-5, 0.05, 0.001])
    area = np.array(["land", "sea", "land", "sea_ice"])

    s = _drag_state(u1, v1, t1, ts, p1, ps, z0, area)
    comp = SurfaceLayerDrag()
    ref = comp.array_call(s)
    sj = {k: (v if k == "area_type" else jnp.asarray(v)) for k, v in s.items()}
    out = comp.array_call(sj)
    for k in ref:
        assert isinstance(out[k], jax.Array)
        np.testing.assert_allclose(np.asarray(out[k]), ref[k], rtol=1e-12, err_msg=k)

    # Calm-air wind gradients must stay finite under JAX autodiff
    s_calm = _drag_state(
        np.zeros(4), np.zeros(4), t1, ts, p1, ps, z0, area
    )
    sj_calm = {
        k: (v if k == "area_type" else jnp.asarray(v)) for k, v in s_calm.items()
    }

    def total_drag(u):
        res = comp.array_call(dict(sj_calm, eastward_wind=u))
        return (
            jnp.sum(res["surface_drag_coefficient_for_momentum_in_air"])
            + jnp.sum(res["surface_drag_coefficient_for_heat_in_air"])
        )

    grad_u = jax.grad(total_drag)(sj_calm["eastward_wind"])
    assert np.all(np.isfinite(np.asarray(grad_u)))
