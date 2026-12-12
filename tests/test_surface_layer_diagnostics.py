import numpy as np
import pytest
from sympl import get_constant

from climt._components.second_best.processes.surface_layer import BestSurfaceLayer
from climt._components.surface_layer_diagnostics import SurfaceLayerDiagnostics
from climt._components.surface_layer_diagnostics.kernels import (
    best_drag, interpolate_scalar, interpolate_wind,
)

Z0 = 3.21e-5


def _constants():
    return (get_constant("von_karman_constant", "dimensionless"),
            get_constant("gravitational_acceleration", "m/s^2"),
            get_constant("gas_constant_of_dry_air", "J/kg/degK"))


def _random_state(n=200, seed=0, nlev=3):
    rng = np.random.RandomState(seed)
    ps = rng.uniform(98000.0, 103000.0, n)
    p1 = ps - rng.uniform(-50.0, 1500.0, n)  # includes p1 >= ps (z1 floor)
    t1 = rng.uniform(250.0, 305.0, n)
    ts = t1 + rng.uniform(-8.0, 8.0, n)
    u1 = rng.uniform(-12.0, 12.0, n)
    v1 = rng.uniform(-12.0, 12.0, n)
    u1[:5] *= 0.01  # some below the wind floor
    v1[:5] *= 0.01
    q1 = rng.uniform(0.0, 0.02, n)
    qs = rng.uniform(0.0, 0.025, n)
    area = np.array(["sea", "land", "sea_ice", "land_ice"])[rng.randint(0, 4, n)]

    def lev(x):
        return np.tile(x, (nlev, 1))

    return {
        "air_temperature": lev(t1), "specific_humidity": lev(q1),
        "eastward_wind": lev(u1), "northward_wind": lev(v1),
        "air_pressure": lev(p1), "surface_air_pressure": ps,
        "surface_temperature": ts, "surface_specific_humidity": qs,
        "area_type": area,
    }


def test_matches_secondbest_scalar_code():
    kappa, g, rd = _constants()
    s = _random_state()
    t1, q1 = s["air_temperature"][0], s["specific_humidity"][0]
    u1, v1, p1 = s["eastward_wind"][0], s["northward_wind"][0], s["air_pressure"][0]
    ps, ts, qs = s["surface_air_pressure"], s["surface_temperature"], s["surface_specific_humidity"]
    area = s["area_type"]
    n = len(area)

    z1 = np.maximum((rd * t1 / g) * np.log(ps / p1), 2.0)
    speed = np.sqrt(u1 ** 2 + v1 ** 2)
    wind = np.maximum(speed, 1.0)
    over_sea = np.isin(area, ("sea", "sea_ice"))
    c_dm, c_dh, c_dn = best_drag(z1, Z0, wind, ts, t1, over_sea, kappa, g)
    t2m = interpolate_scalar(c_dm, c_dh, Z0, z1, 2.0, ts, t1, kappa)
    q2m = interpolate_scalar(c_dm, c_dh, Z0, z1, 2.0, qs, q1, kappa)
    spd10 = interpolate_wind(c_dm, Z0, z1, 10.0, wind, kappa)

    layer = BestSurfaceLayer()
    ref = {k: np.zeros(n) for k in ("c_dm", "c_dh", "c_dn", "t2m", "q2m", "spd10")}
    for i in range(n):
        zm = max(float((rd * t1[i] / g) * np.log(ps[i] / p1[i])), 2.0)
        w = max(np.sqrt(u1[i] ** 2 + v1[i] ** 2), 1.0)
        d = layer(zm, Z0, w, ts[i], t1[i], str(area[i]))
        ref["c_dm"][i], ref["c_dh"][i], ref["c_dn"][i] = d["C_Dm"], d["C_Dh"], d["C_DN"]
        ref["t2m"][i] = layer.interpolate_to_height(d, Z0, zm, 2.0, ts[i], t1[i], "scalar")
        ref["q2m"][i] = layer.interpolate_to_height(d, Z0, zm, 2.0, qs[i], q1[i], "scalar")
        ref["spd10"][i] = layer.interpolate_to_height(d, Z0, zm, 10.0, 0.0, w, "wind")

    for name, got in (("c_dm", c_dm), ("c_dh", c_dh), ("c_dn", c_dn), ("t2m", t2m),
                      ("q2m", q2m), ("spd10", spd10)):
        np.testing.assert_allclose(got, ref[name], rtol=1e-12, err_msg=name)

    # Component: identical T2m/q2m; 10 m wind equals SecondBEST where |U1| >= floor.
    out = SurfaceLayerDiagnostics().array_call(s)
    np.testing.assert_allclose(out["air_temperature_at_2m"], ref["t2m"], rtol=1e-12)
    np.testing.assert_allclose(out["specific_humidity_at_2m"], ref["q2m"], rtol=1e-12)
    fast = speed >= 1.0
    assert fast.sum() > 100 and (~fast).sum() > 0
    np.testing.assert_allclose(out["eastward_wind_at_10m"][fast],
                               (ref["spd10"] * u1 / speed)[fast], rtol=1e-12)
    np.testing.assert_allclose(out["northward_wind_at_10m"][fast],
                               (ref["spd10"] * v1 / speed)[fast], rtol=1e-12)


def test_neutral_profile_is_log_law():
    kappa, g, rd = _constants()
    s = _random_state(seed=1)
    s["surface_temperature"] = s["air_temperature"][0].copy()
    out = SurfaceLayerDiagnostics().array_call(s)
    t1, p1, ps = s["air_temperature"][0], s["air_pressure"][0], s["surface_air_pressure"]
    z1 = np.maximum((rd * t1 / g) * np.log(ps / p1), 2.0)
    weight = np.clip(np.log(10.0 / Z0) / np.log(z1 / Z0), 0.0, 1.0)
    np.testing.assert_allclose(out["eastward_wind_at_10m"],
                               s["eastward_wind"][0] * weight, rtol=1e-10)
    np.testing.assert_allclose(out["northward_wind_at_10m"],
                               s["northward_wind"][0] * weight, rtol=1e-10)


def test_bounds():
    s = _random_state(seed=2)
    out = SurfaceLayerDiagnostics().array_call(s)
    t1, ts = s["air_temperature"][0], s["surface_temperature"]
    t2m = out["air_temperature_at_2m"]
    tol = 1e-9
    assert np.all(t2m >= np.minimum(ts, t1) - tol)
    assert np.all(t2m <= np.maximum(ts, t1) + tol)
    u10 = np.hypot(out["eastward_wind_at_10m"], out["northward_wind_at_10m"])
    u1 = np.hypot(s["eastward_wind"][0], s["northward_wind"][0])
    assert np.all(u10 <= u1 * (1 + 1e-12))
    # calm column gives zero 10 m wind
    s["eastward_wind"][:, 0] = 0.0
    s["northward_wind"][:, 0] = 0.0
    out = SurfaceLayerDiagnostics().array_call(s)
    assert out["eastward_wind_at_10m"][0] == 0.0
    assert out["northward_wind_at_10m"][0] == 0.0


@pytest.mark.jax
def test_jax_parity():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    s = _random_state(seed=3)
    comp = SurfaceLayerDiagnostics()
    ref = comp.array_call(s)
    sj = {k: (v if k == "area_type" else jnp.asarray(v)) for k, v in s.items()}
    out = comp.array_call(sj)
    for k in ref:
        assert isinstance(out[k], jax.Array)
        np.testing.assert_allclose(np.asarray(out[k]), ref[k], rtol=1e-12, err_msg=k)


def test_call_with_default_state():
    import climt
    from climt._components.surface_layer_diagnostics.kernels import surface_layer_fields

    comp = SurfaceLayerDiagnostics()
    state = climt.get_default_state([comp], grid_state=climt.get_grid(nx=4))
    state["surface_temperature"].values[...] = state["air_temperature"].values[0] + 3.0
    state["eastward_wind"].values[...] = 5.0
    area = state["area_type"].values
    area[...] = "sea"
    area.reshape(-1)[::2] = "land"
    out = comp(state)
    for name in comp.diagnostic_properties:
        assert np.all(np.isfinite(out[name].values)), name

    kappa, g, rd = _constants()
    over_sea = np.isin(area.astype(str), ("sea", "sea_ice"))
    assert over_sea.any() and (~over_sea).any()
    v = {k: state[k].values for k in comp.input_properties}
    t2m, _, _, _ = surface_layer_fields(
        v["air_temperature"][0], v["specific_humidity"][0], v["eastward_wind"][0],
        v["northward_wind"][0], v["air_pressure"][0], v["surface_air_pressure"],
        v["surface_temperature"], v["surface_specific_humidity"], over_sea,
        Z0, 1.0, kappa, g, rd)
    np.testing.assert_allclose(out["air_temperature_at_2m"].values, t2m, rtol=1e-12)


@pytest.mark.jax
def test_jax_grad_finite_on_calm_columns():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    s = _random_state(n=20, seed=5)
    s["eastward_wind"][...] = 0.0
    s["northward_wind"][...] = 0.0
    comp = SurfaceLayerDiagnostics()
    sj = {k: (v if k == "area_type" else jnp.asarray(v)) for k, v in s.items()}

    def total_t2m(ts):
        return jnp.sum(comp.array_call(dict(sj, surface_temperature=ts))["air_temperature_at_2m"])

    grad = jax.grad(total_t2m)(sj["surface_temperature"])
    assert np.all(np.isfinite(np.asarray(grad)))

    # The calm-wind singularity of sqrt(u^2 + v^2) shows up in wind gradients.
    def total_t2m_u10(u):
        out = comp.array_call(dict(sj, eastward_wind=u))
        return jnp.sum(out["air_temperature_at_2m"]) + jnp.sum(out["eastward_wind_at_10m"])

    grad_u = jax.grad(total_t2m_u10)(sj["eastward_wind"])
    assert np.all(np.isfinite(np.asarray(grad_u)))
