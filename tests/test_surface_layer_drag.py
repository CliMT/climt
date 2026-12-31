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


# --- BEST's limit on the Richardson number, Ri <= 0.25 / (1.0004 eps) (Eq. 6.6) --------

EPS = {"sea": 1.0, "land": 0.01}
DRAG_NAMES = ("surface_drag_coefficient_for_momentum_in_air",
              "surface_drag_coefficient_for_heat_in_air")


def _drag_at(ri, surface, xp=np):
    """(C_Dm, C_Dh, C_DN) in a wind of 5 m/s, 60 m above z0 = 1 mm, at the given Ri."""
    from climt._components.surface_layer_diagnostics.kernels import _best_drag

    kappa, g, _ = _constants()
    z1, wind, ts = 60.0, 5.0, 280.0
    t1 = ts + ri * ts * wind * wind / (g * z1)
    return _best_drag(xp, z1, 1e-3, wind, ts, t1, surface == "sea", kappa, g)


@pytest.mark.parametrize("surface", ["sea", "land"])
def test_drag_never_rises_with_stability(surface):
    limit = 0.25 / (1.0004 * EPS[surface])
    ri = limit * np.concatenate([np.linspace(0.0, 1.2, 241), np.geomspace(1.3, 1e4, 50)])
    c_dm, c_dh, c_dn = _drag_at(ri, surface)
    for drag in (c_dm, c_dh):
        assert drag[0] == c_dn
        assert np.all(np.diff(drag) <= 0.0)
        assert np.all(np.diff(drag[ri < 0.99 * limit]) < 0.0)
        assert np.all(drag > 0.0)       # BEST keeps a weak exchange


@pytest.mark.parametrize("surface", ["sea", "land"])
def test_drag_at_and_beyond_the_limit(surface):
    eps = EPS[surface]
    limit = 0.25 / (1.0004 * eps)
    left = 1 - 1 / 1.0004               # of 1 - 4 eps Ri
    c_dm, c_dh, c_dn = _drag_at(limit * np.array([1.0 + 1e-9, 2.0, 8.0, 1e4]), surface)
    np.testing.assert_allclose(
        c_dm / c_dn, left ** 2 / (1 + 8 * (1 - eps) * limit), rtol=1e-11)
    np.testing.assert_allclose(
        c_dh / c_dn, (left / (1 + (6 - 4 * eps) * limit)) ** 2, rtol=1e-11)


def test_drag_below_the_limit_is_unchanged():
    """Values of the code before the limit came in, at 0 to 0.96 of it.

    They were equal bit for bit when frozen; the tolerance leaves room for another
    platform's logarithm.
    """
    ri = np.array([0.0, 0.01, 0.1, 0.2, 0.24])
    expected = {
        "sea": ([0.0013218093487400034, 0.0012181794957987753, 0.00047585136554638766,
                 5.287237394960111e-05, 2.114894957984244e-06],
                [0.0013218093487400034, 0.0011708761013060072, 0.000330452337184989,
                 2.6975700994694476e-05, 9.655291079183014e-07]),
        "land": ([0.0013218093487400034, 0.00013656720804919106, 5.933308797336674e-06,
                  3.316961979272278e-07, 1.1068112612434508e-08],
                 [0.0013218093487400034, 2.514738356699163e-05, 1.2957644826389603e-07,
                  3.6594841895232922e-09, 1.019348237711431e-10]),
    }
    for surface, values in expected.items():
        for drag, value in zip(_drag_at(ri / EPS[surface], surface), values):
            np.testing.assert_allclose(drag, value, rtol=1e-13)


@pytest.mark.jax
@pytest.mark.parametrize("surface", ["sea", "land"])
def test_jax_parity_and_gradient_across_the_limit(surface):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    jnp = jax.numpy

    limit = 0.25 / (1.0004 * EPS[surface])
    ri = limit * np.array([0.0, 0.5, 0.99, 1.0, 1.01, 2.0, 100.0])
    for ours, reference in zip(_drag_at(jnp.asarray(ri), surface, jnp), _drag_at(ri, surface)):
        np.testing.assert_allclose(np.asarray(ours), reference, rtol=1e-12)
    for i in (0, 1):
        slope = np.asarray(jax.vmap(jax.grad(
            lambda r: _drag_at(r, surface, jnp)[i]))(jnp.asarray(ri)))
        assert np.all(np.isfinite(slope))
        assert np.all(slope[[1, 2]] < 0.0)
        np.testing.assert_array_equal(slope[4:], 0.0)


def test_component_limits_the_drag_in_calm_stable_air():
    """Air 1, 2 and 4 K warmer than the sea at 1 m/s has nearly no drag."""
    n = 3
    ts = np.full(n, 288.0)
    s = _drag_state(np.full(n, 1.0), np.zeros(n), ts + [1.0, 2.0, 4.0], ts,
                    np.full(n, 99300.0), np.full(n, 1e5), np.full(n, 3.21e-5),
                    np.full(n, "sea"))
    out = SurfaceLayerDrag().array_call(s)
    for name in DRAG_NAMES:
        assert np.all((out[name] > 0.0) & (out[name] < 1e-8)), name
