import numpy as np
import pytest
from sympl import DiagnosticComponent, get_constant

from climt._components.surface_layer_diagnostics import (
    SurfaceLayerDiagnostics,
    SurfaceLayerDrag,
)

Z0 = 3.21e-5
_CM_NAME = "surface_drag_coefficient_for_momentum_in_air"
_CH_NAME = "surface_drag_coefficient_for_heat_in_air"


def _constants():
    return (get_constant("von_karman_constant", "dimensionless"),
            get_constant("gravitational_acceleration", "m/s^2"),
            get_constant("gas_constant_of_dry_air", "J/kg/degK"))


def _dry_lapse_rate():
    """g/c_p, K/m."""
    return (get_constant("gravitational_acceleration", "m/s^2")
            / get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK"))


def _lowest_level_height(s):
    _, g, rd = _constants()
    return np.maximum((rd * s["air_temperature"][0] / g)
                      * np.log(s["surface_air_pressure"] / s["air_pressure"][0]), 2.0)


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
        "surface_roughness_length": np.full(n, Z0),
        "area_type": area,
    }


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
    # dry static energy over c_p lies between its values at the surface and the level
    lapse = _dry_lapse_rate()
    ts = s["surface_temperature"]
    s1 = s["air_temperature"][0] + lapse * _lowest_level_height(s)
    s2m = out["air_temperature_at_2m"] + lapse * 2.0
    tol = 1e-9
    assert np.all(s2m >= np.minimum(ts, s1) - tol)
    assert np.all(s2m <= np.maximum(ts, s1) + tol)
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
    from climt._components.surface_layer_diagnostics.kernels import (
        surface_layer_drag,
        surface_layer_fields,
    )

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
    c_dm, c_dh = surface_layer_drag(
        v["air_temperature"][0], v["eastward_wind"][0], v["northward_wind"][0],
        v["air_pressure"][0], v["surface_air_pressure"], v["surface_temperature"],
        v["surface_roughness_length"], over_sea, 1.0, kappa, g, rd)
    np.testing.assert_allclose(out[_CM_NAME].values, c_dm, rtol=1e-12)
    np.testing.assert_allclose(out[_CH_NAME].values, c_dh, rtol=1e-12)
    t2m, _, _, _ = surface_layer_fields(
        v["air_temperature"][0], v["specific_humidity"][0], v["eastward_wind"][0],
        v["northward_wind"][0], v["air_pressure"][0], v["surface_air_pressure"],
        v["surface_temperature"], v["surface_specific_humidity"],
        v["surface_roughness_length"], c_dm, c_dh, kappa, g, rd,
        get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK"))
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


def test_surface_layer_diagnostics_properties_and_removed_roughness_kwarg():
    with pytest.raises(TypeError):
        SurfaceLayerDiagnostics(roughness_length=1e-4)

    default_comp = SurfaceLayerDiagnostics()
    assert isinstance(default_comp._diagnostics[0], SurfaceLayerDrag)
    assert "surface_roughness_length" in default_comp.input_properties
    assert "area_type" in default_comp.input_properties
    assert _CM_NAME not in default_comp.input_properties
    assert _CH_NAME not in default_comp.input_properties
    assert _CM_NAME in default_comp.diagnostic_properties
    assert _CH_NAME in default_comp.diagnostic_properties

    empty_comp = SurfaceLayerDiagnostics(diagnostics=[])
    assert "area_type" not in empty_comp.input_properties
    assert "surface_roughness_length" in empty_comp.input_properties
    assert _CM_NAME in empty_comp.input_properties
    assert _CH_NAME in empty_comp.input_properties
    assert _CM_NAME not in empty_comp.diagnostic_properties
    assert _CH_NAME not in empty_comp.diagnostic_properties


def _assert_baseline_parity(out):
    expected_first5 = {
        "air_temperature_at_2m": [
            267.1678940269753, 298.42062749211067, 255.90690298938352,
            295.7312151361002, 297.82186918006477,
        ],
        "specific_humidity_at_2m": [
            0.007742269474873164, 0.009355978634206612, 0.017461144551910307,
            0.01270201358687748, 0.01305999521890486,
        ],
        "eastward_wind_at_10m": [
            -0.03219704170591863, 0.0037455364309367002, -0.021302382704050223,
            -0.01641241156632347, 0.07424759315740762,
        ],
        "northward_wind_at_10m": [
            0.006500919908110904, -0.01313534149404514, -0.0056158774279358925,
            0.027949504727495248, -0.10944589631421826,
        ],
    }
    expected_sums = {
        "air_temperature_at_2m": 55402.23945193382,
        "specific_humidity_at_2m": 2.2652270036744926,
        "eastward_wind_at_10m": 15.115618085692553,
        "northward_wind_at_10m": 8.64465240813303,
    }
    for name, ref5 in expected_first5.items():
        val = np.asarray(out[name])
        np.testing.assert_allclose(val[:5], ref5, rtol=1e-12, err_msg=name)
        np.testing.assert_allclose(
            float(val.sum()), expected_sums[name], rtol=1e-12, err_msg=f"{name}.sum"
        )


def test_surface_layer_diagnostics_baseline_parity_numpy():
    s = _random_state(n=200, seed=0, nlev=3)
    out = SurfaceLayerDiagnostics().array_call(s)
    _assert_baseline_parity(out)
    assert _CM_NAME in out and _CH_NAME in out


@pytest.mark.jax
def test_surface_layer_diagnostics_baseline_parity_jax():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    s = _random_state(n=200, seed=0, nlev=3)
    sj = {k: (v if k == "area_type" else jnp.asarray(v)) for k, v in s.items()}
    out = SurfaceLayerDiagnostics().array_call(sj)
    for name in ("air_temperature_at_2m", "specific_humidity_at_2m",
                 "eastward_wind_at_10m", "northward_wind_at_10m",
                 _CM_NAME, _CH_NAME):
        assert isinstance(out[name], jax.Array), name
    _assert_baseline_parity(out)


def test_surface_layer_diagnostics_empty_list_uses_state_drag():
    import climt
    from climt._components.surface_layer_diagnostics.kernels import surface_layer_fields

    comp = SurfaceLayerDiagnostics(diagnostics=[])
    assert "area_type" not in comp.input_properties

    s = _random_state(n=12, seed=7, nlev=3)
    del s["area_type"]
    s["surface_roughness_length"] = np.linspace(1e-5, 0.05, 12)
    s[_CM_NAME] = np.full(12, 2.5e-3)
    s[_CH_NAME] = np.full(12, 1.8e-3)

    out = comp.array_call(s)
    assert set(out) == {
        "air_temperature_at_2m",
        "specific_humidity_at_2m",
        "eastward_wind_at_10m",
        "northward_wind_at_10m",
    }

    kappa, g, rd = _constants()
    ref_t2m, ref_q2m, ref_u10, ref_v10 = surface_layer_fields(
        s["air_temperature"][0], s["specific_humidity"][0],
        s["eastward_wind"][0], s["northward_wind"][0],
        s["air_pressure"][0], s["surface_air_pressure"],
        s["surface_temperature"], s["surface_specific_humidity"],
        s["surface_roughness_length"], s[_CM_NAME], s[_CH_NAME],
        kappa, g, rd,
        get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK"),
    )
    np.testing.assert_allclose(out["air_temperature_at_2m"], ref_t2m, rtol=1e-14)
    np.testing.assert_allclose(out["specific_humidity_at_2m"], ref_q2m, rtol=1e-14)
    np.testing.assert_allclose(out["eastward_wind_at_10m"], ref_u10, rtol=1e-14)
    np.testing.assert_allclose(out["northward_wind_at_10m"], ref_v10, rtol=1e-14)

    # Changing drag in state changes the diagnosed 2 m / 10 m profiles.
    s_high = dict(s)
    s_high[_CM_NAME] = np.full(12, 8.0e-3)
    s_high[_CH_NAME] = np.full(12, 8.0e-3)
    out_high = comp.array_call(s_high)
    assert not np.allclose(out_high["air_temperature_at_2m"], out["air_temperature_at_2m"])
    assert not np.allclose(out_high["eastward_wind_at_10m"], out["eastward_wind_at_10m"])

    # Full DataArray __call__ path without area_type in state.
    state = climt.get_default_state([comp], grid_state=climt.get_grid(nx=4))
    assert "area_type" not in state
    state["surface_temperature"].values[...] = state["air_temperature"].values[0] + 4.0
    state["eastward_wind"].values[...] = 6.0
    state[_CM_NAME].values[...] = 3.0e-3
    state[_CH_NAME].values[...] = 2.0e-3
    diag = comp(state)
    assert set(diag) == set(comp.diagnostic_properties)
    assert np.all(np.isfinite(diag["air_temperature_at_2m"].values))


def test_surface_layer_diagnostics_stale_state_drag_is_overridden():
    comp = SurfaceLayerDiagnostics()
    clean = _random_state(n=20, seed=11, nlev=3)
    stale = dict(clean)
    stale[_CM_NAME] = np.full(20, 0.99)
    stale[_CH_NAME] = np.full(20, 0.99)

    out_clean = comp.array_call(clean)
    out_stale = comp.array_call(stale)
    for k in out_clean:
        np.testing.assert_allclose(out_stale[k], out_clean[k], rtol=1e-14, err_msg=k)
    assert not np.allclose(out_stale[_CM_NAME], 0.99)
    assert not np.allclose(out_stale[_CH_NAME], 0.99)


def test_surface_layer_diagnostics_custom_diagnostic_and_per_cell_z0():
    class _FixedDragAndZ0(DiagnosticComponent):
        input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
        diagnostic_properties = {
            _CM_NAME: {"dims": ["*"], "units": "dimensionless"},
            _CH_NAME: {"dims": ["*"], "units": "dimensionless"},
            "surface_roughness_length": {"dims": ["*"], "units": "m"},
            "extra_diag": {"dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = state["surface_temperature"].shape
            return {
                _CM_NAME: np.full(shape, 2.0e-3),
                _CH_NAME: np.full(shape, 1.5e-3),
                "surface_roughness_length": np.full(shape, 0.02),
                "extra_diag": np.full(shape, 42.0),
            }

    comp = SurfaceLayerDiagnostics(diagnostics=[_FixedDragAndZ0()])
    assert "surface_roughness_length" not in comp.input_properties
    assert "area_type" not in comp.input_properties
    assert "extra_diag" in comp.diagnostic_properties

    s = _random_state(n=6, seed=13, nlev=3)
    del s["surface_roughness_length"]
    del s["area_type"]
    # Reshape to 2D horizontal grid (2, 3) to check shape preservation.
    s_2d = {
        k: (v.reshape(3, 2, 3) if v.ndim == 2 else v.reshape(2, 3))
        for k, v in s.items()
    }
    out = comp.array_call(s_2d)
    assert out["air_temperature_at_2m"].shape == (2, 3)
    assert out["extra_diag"].shape == (2, 3)
    assert np.all(out["extra_diag"] == 42.0)
    assert np.all(out[_CM_NAME] == 2.0e-3)


@pytest.mark.jax
def test_surface_layer_diagnostics_jax_empty_list_and_list_out_dispatch():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp

    # 1. Empty diagnostics list with JAX state arrays
    comp_empty = SurfaceLayerDiagnostics(diagnostics=[])
    s = _random_state(n=10, seed=17, nlev=3)
    del s["area_type"]
    s["surface_roughness_length"] = np.linspace(1e-5, 0.02, 10)
    s[_CM_NAME] = np.full(10, 2.2e-3)
    s[_CH_NAME] = np.full(10, 1.7e-3)

    ref = comp_empty.array_call(s)
    sj = {k: jnp.asarray(v) for k, v in s.items()}
    out_jax = comp_empty.array_call(sj)
    for k in ref:
        assert isinstance(out_jax[k], jax.Array), k
        np.testing.assert_allclose(np.asarray(out_jax[k]), ref[k], rtol=1e-12, err_msg=k)

    # 2. NumPy state + JAX output from diagnostics list triggers JAX dispatch
    class _JaxDrag(DiagnosticComponent):
        input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
        diagnostic_properties = {
            _CM_NAME: {"dims": ["*"], "units": "dimensionless"},
            _CH_NAME: {"dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = state["surface_temperature"].shape
            return {
                _CM_NAME: jnp.full(shape, 2.2e-3, dtype=jnp.float64),
                _CH_NAME: jnp.full(shape, 1.7e-3, dtype=jnp.float64),
            }

    comp_jax_diag = SurfaceLayerDiagnostics(diagnostics=[_JaxDrag()])
    s_np = dict(s)
    del s_np[_CM_NAME]
    del s_np[_CH_NAME]
    out_from_list = comp_jax_diag.array_call(s_np)
    for k in ref:
        assert isinstance(out_from_list[k], jax.Array), k
        np.testing.assert_allclose(
            np.asarray(out_from_list[k]), ref[k], rtol=1e-12, err_msg=k
        )


# --- the profile in unstable air, at neutral and without any exchange -----------------
# Computed with 50 digits from the BEST drag and Geleyn's profile, apart from climt.
T2M_HOT_LAND = [301.18291985896653418, 302.60201695135470719]
Q2M_HOT_LAND = [0.010417014661660785179, 0.011402637421525978569]
U10_HOT_LAND = [2.8921548779282868177, 2.7958769050584899897]


def _drag_for(kappa, b_wind, b_heat):
    """(C_Dm, C_Dh) for which kappa/sqrt(C_Dm) and kappa sqrt(C_Dm)/C_Dh are as given."""
    c_dm = (kappa / b_wind) ** 2
    return c_dm, kappa * np.sqrt(c_dm) / b_heat


def _weights(b, z0, z1, z):
    """The two kernels' weights of the lowest level, both for the profile drop ``b``."""
    from climt._components.surface_layer_diagnostics.kernels import (
        interpolate_scalar,
        interpolate_wind,
    )

    kappa, _, _ = _constants()
    c_dm, c_dh = _drag_for(kappa, b, b)
    return (interpolate_wind(c_dm, z0, z1, z, 1.0, kappa),
            interpolate_scalar(c_dm, c_dh, z0, z1, z, 0.0, 1.0, kappa))


def _hot_land(z0=(0.01, 0.1)):
    """Ground 15 K warmer than air at 300 K, wind 3 m/s, lowest level at 61.7 m."""
    n = len(z0)
    lev = np.ones((1, n))
    return {
        "air_temperature": 300.0 * lev, "specific_humidity": 0.010 * lev,
        "eastward_wind": 3.0 * lev, "northward_wind": 0.0 * lev,
        "air_pressure": 99300.0 * lev, "surface_air_pressure": np.full(n, 1e5),
        "surface_temperature": np.full(n, 315.0),
        "surface_specific_humidity": np.full(n, 0.020),
        "surface_roughness_length": np.array(z0),
        "area_type": np.full(n, "land"),
    }


@pytest.mark.parametrize("z0", [3.21e-5, 0.01, 0.1, 1.0])
@pytest.mark.parametrize("ratio", [0.02, 0.3, 0.7, 0.99])
def test_unstable_weight_grows_from_zero_to_one(z0, ratio):
    """From 0 at the roughness height to 1 at the lowest level, and never clipped between."""
    z1 = 60.0
    z = np.geomspace(z0, z1, 60)
    with np.errstate(all="raise", under="ignore"):
        for weight in _weights(ratio * np.log(z1 / z0), z0, z1, z):
            np.testing.assert_allclose(weight[[0, -1]], [0.0, 1.0], atol=1e-12)
            inside = weight[1:-1]
            assert np.all((inside > 0.0) & (inside < 1.0))
            assert np.all(np.diff(weight) > 0.0)
        # above the lowest level and below the roughness height
        for weight in _weights(ratio * np.log(z1 / z0), z0, z1,
                               np.array([0.5 * z0, 2 * z1])):
            np.testing.assert_allclose(weight, [0.0, 1.0], atol=1e-14)


def test_unstable_weight_for_a_tiny_roughness_length():
    """Nothing overflows, and the weight, now close to 1 in most of the layer, is in order."""
    z0, z1 = 1e-300, 60.0
    z = np.geomspace(z0, z1, 60)
    with np.errstate(all="raise", under="ignore"):
        for ratio in (0.02, 0.3, 0.99):
            for weight in _weights(ratio * np.log(z1 / z0), z0, z1, z):
                np.testing.assert_allclose(weight[[0, -1]], [0.0, 1.0], atol=1e-14)
                assert np.all((weight >= 0.0) & (weight <= 1.0))
                assert np.all(np.diff(weight) > -1e-14)


def test_unstable_weight_is_geleyns():
    """Geleyn's (1988) unstable profile, with heights counted from the roughness height."""
    z0, z1, z = 0.02, 60.0, np.array([0.5, 2.0, 10.0, 40.0])
    b_n = np.log(z1 / z0)
    b = 0.6 * b_n
    r = (z - z0) / (z1 - z0)
    expected = (np.log(1 + r * np.expm1(b_n)) - np.log(1 + r * np.expm1(b_n - b))) / b
    for weight in _weights(b, z0, z1, z):
        np.testing.assert_allclose(weight, expected, rtol=1e-12)


def test_two_metre_values_over_hot_rough_land():
    s = _hot_land()
    out = SurfaceLayerDiagnostics().array_call(s)
    t2m, q2m = out["air_temperature_at_2m"], out["specific_humidity_at_2m"]
    assert np.all((t2m > 300.0) & (t2m < 315.0 - 2.0 * _dry_lapse_rate()))
    assert np.all((q2m > 0.010) & (q2m < 0.020))
    np.testing.assert_allclose(t2m, T2M_HOT_LAND, rtol=1e-12)
    np.testing.assert_allclose(q2m, Q2M_HOT_LAND, rtol=1e-12)


def _drags():
    """Drag of very different kinds: BEST's, constant ones, and none for heat."""
    class _Drag(DiagnosticComponent):
        input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
        diagnostic_properties = {
            _CM_NAME: {"dims": ["*"], "units": "dimensionless"},
            _CH_NAME: {"dims": ["*"], "units": "dimensionless"},
        }

        def __init__(self, c_dm, c_dh):
            self._values = {_CM_NAME: c_dm, _CH_NAME: c_dh}
            super().__init__()

        def array_call(self, state):
            shape = state["surface_temperature"].shape
            return {k: np.full(shape, v) for k, v in self._values.items()}

    return [SurfaceLayerDrag(), _Drag(1e-3, 1e-3), _Drag(0.02, 0.03), _Drag(1e-3, 0.0)]


@pytest.mark.parametrize("planet", [None, "mars", "titan"])
def test_two_metre_temperature_of_a_well_mixed_layer(planet):
    """On the dry adiabat from the surface to the lowest level, whatever the drag."""
    import climt

    if planet is not None:
        climt.load_atmospheric_properties(planet)
    lapse = _dry_lapse_rate()
    s = _random_state(n=50, seed=21)
    s["surface_temperature"] = s["air_temperature"][0] + lapse * _lowest_level_height(s)
    for drag in _drags():
        out = SurfaceLayerDiagnostics(diagnostics=[drag]).array_call(s)
        np.testing.assert_allclose(out["air_temperature_at_2m"],
                                   s["surface_temperature"] - 2.0 * lapse, rtol=1e-13)


def test_lowest_level_at_two_metres_gives_its_temperature():
    s = _random_state(n=50, seed=22)
    s["air_pressure"][:] = s["surface_air_pressure"]        # z1 at its floor, 2 m
    np.testing.assert_array_equal(_lowest_level_height(s), 2.0)
    for drag in _drags():
        out = SurfaceLayerDiagnostics(diagnostics=[drag]).array_call(s)
        np.testing.assert_allclose(out["air_temperature_at_2m"],
                                   s["air_temperature"][0], rtol=1e-13)


def test_ten_metre_wind_is_below_the_lowest_levels_in_unstable_air():
    out = SurfaceLayerDiagnostics().array_call(_hot_land())
    u10 = out["eastward_wind_at_10m"]
    assert np.all((u10 > 0.0) & (u10 < 3.0))
    np.testing.assert_allclose(u10, U10_HOT_LAND, rtol=1e-12)
    np.testing.assert_array_equal(out["northward_wind_at_10m"], 0.0)


def test_stable_columns_keep_the_linear_profile():
    """Values of the code before the unstable profile came in, for columns with psi < 0.

    They were equal bit for bit when they were frozen; four units in the last place
    leave room for another platform's logarithm.
    """
    t1 = np.array([300.0, 285.0, 270.0, 290.0, 280.0, 295.0])
    s = {
        "air_temperature": t1[None], "specific_humidity": np.full((1, 6), 0.012),
        "eastward_wind": np.array([[5.0, -3.0, 2.0, 8.0, 12.0, 3.0]]),
        "northward_wind": np.array([[1.0, 2.0, -1.0, 0.0, -4.0, 3.0]]),
        "air_pressure": 1e5 - np.array([[700.0, 200.0, 700.0, 1500.0, 700.0, 20.0]]),
        "surface_air_pressure": np.full(6, 1e5),
        "surface_temperature": t1 - np.array([0.5, 2.0, 8.0, 1.0, 0.2, 0.05]),
        "surface_specific_humidity": np.full(6, 0.008),
        "surface_roughness_length": np.array([0.1, 0.01, 0.05, Z0, Z0, 1e-3]),
        "area_type": np.array(["land"] * 3 + ["sea"] * 3),
    }
    expected = {
        "scalar": [
            299.67953884336293, 283.8996431407872, 262.32927376649894,
            289.41646438652367, 279.9504080989256, 295.0],
        "specific_humidity_at_2m": [
            0.009436310746903305, 0.009799286281574435, 0.008164636883249478,
            0.00966585754609463, 0.011008161978511684, 0.012],
        "eastward_wind_at_10m": [
            3.232305709151677, -2.556736775308649, 0.5511913029633656,
            5.015807188381287, 10.456069375484223, 3.0],
        "northward_wind_at_10m": [
            0.6464611418303354, 1.7044911835390995, -0.2755956514816828,
            0.0, -3.4853564584947407, 3.0],
    }
    from climt._components.surface_layer_diagnostics.kernels import interpolate_scalar

    out = SurfaceLayerDiagnostics().array_call(s)
    # the profile of any scalar; the 2 m temperature adds the dry lapse rate to it
    out["scalar"] = interpolate_scalar(
        out[_CM_NAME], out[_CH_NAME], s["surface_roughness_length"],
        _lowest_level_height(s), 2.0, s["surface_temperature"], t1, _constants()[0])
    for name, values in expected.items():
        np.testing.assert_array_max_ulp(out[name], np.array(values), maxulp=4)


@pytest.mark.parametrize("z0", [3.21e-5, 0.01, 0.1, 0.5])
@pytest.mark.parametrize("z", [2.0, 10.0])
def test_weight_is_continuous_at_neutral(z0, z):
    """Both sides meet in the log law, also where z0/z is not small."""
    z1 = 60.0
    b_n = np.log(z1 / z0)
    log_law = np.log(z / z0) / b_n
    for step in (1e-6, 1e-9, 1e-12, 0.0):
        for sign in (-1.0, 1.0):
            for weight in _weights(b_n * (1 + sign * step), z0, z1, z):
                np.testing.assert_allclose(weight, log_law, atol=2 * step + 1e-14)


def _edge_drag_states():
    """Columns whose drag coefficients other schemes can give: none, or one of them zero."""
    n = 6
    s = {k: np.repeat(v[..., :1], n, axis=-1) for k, v in _hot_land().items()}
    del s["area_type"]
    s[_CM_NAME] = np.array([1e-3, 0.0, 0.0, 1e-3, 1e-30, 0.05])
    s[_CH_NAME] = np.array([0.0, 0.0, 1e-3, 1e-30, 1e-30, 0.05])
    return s


def test_no_exchange_of_heat_gives_the_very_stable_limit():
    """With C_Dh = 0 the weight is z/z1, the limit of the stable profile, not NaN."""
    s = _edge_drag_states()
    with np.errstate(all="raise", under="ignore"):
        out = SurfaceLayerDiagnostics(diagnostics=[]).array_call(s)
    for name, values in out.items():
        assert np.all(np.isfinite(values)), name
    z1 = _lowest_level_height(s)[0]
    # dry static energy is linear in height, and with it temperature
    t2m = out["air_temperature_at_2m"]
    np.testing.assert_allclose(t2m[[0, 1, 3]], 315.0 - 15.0 * 2.0 / z1, rtol=1e-12)
    u10 = out["eastward_wind_at_10m"]
    np.testing.assert_allclose(u10[[1, 2, 4]], 3.0 * 10.0 / z1, rtol=1e-12)


def test_nan_drag_stays_visible():
    s = _edge_drag_states()
    s[_CM_NAME][:] = np.nan
    s[_CH_NAME][:] = np.nan
    out = SurfaceLayerDiagnostics(diagnostics=[]).array_call(s)
    assert np.all(np.isnan(out["air_temperature_at_2m"]))
    assert np.all(np.isnan(out["eastward_wind_at_10m"]))


def _jax_x64():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    return jax


@pytest.mark.jax
def test_jax_parity_over_hot_land_and_with_edge_drag():
    jax = _jax_x64()
    neutral = _hot_land()
    neutral["surface_temperature"] = neutral["air_temperature"][0].copy()
    for comp, s in ((SurfaceLayerDiagnostics(), _hot_land()),
                    (SurfaceLayerDiagnostics(), _hot_land(z0=(1e-300, 5.0))),
                    (SurfaceLayerDiagnostics(), neutral),
                    (SurfaceLayerDiagnostics(diagnostics=[]), _edge_drag_states())):
        ref = comp.array_call(s)
        out = comp.array_call({k: v if k == "area_type" else jax.numpy.asarray(v)
                               for k, v in s.items()})
        for name in ref:
            np.testing.assert_allclose(np.asarray(out[name]), ref[name],
                                       rtol=1e-12, err_msg=name)


@pytest.mark.jax
@pytest.mark.parametrize("case", ["unstable", "neutral", "calm", "edge drag"])
def test_jax_gradient_is_finite(case):
    """With respect to every input; in unstable air it matches a difference quotient."""
    jax = _jax_x64()
    jnp = jax.numpy
    comp = SurfaceLayerDiagnostics(diagnostics=[] if case == "edge drag" else None)
    s = _edge_drag_states() if case == "edge drag" else _hot_land()
    if case == "neutral":
        s["surface_temperature"] = s["air_temperature"][0].copy()
    if case == "calm":
        s["eastward_wind"] = np.zeros_like(s["eastward_wind"])
    area = {"area_type": s.pop("area_type")} if "area_type" in s else {}
    sj = {k: jnp.asarray(v) for k, v in s.items()}

    def total(inputs):
        out = comp.array_call({**inputs, **area})
        return sum(jnp.sum(out[k]) for k in (
            "air_temperature_at_2m", "specific_humidity_at_2m",
            "eastward_wind_at_10m", "northward_wind_at_10m"))

    grad = jax.grad(total)(sj)
    for name, values in grad.items():
        assert np.all(np.isfinite(np.asarray(values))), name
    if case == "unstable":
        for name in ("surface_temperature", "surface_roughness_length"):
            step = 1e-6 * s[name][0]
            up, down = ({**sj, name: sj[name].at[0].add(d)} for d in (step, -step))
            np.testing.assert_allclose(np.asarray(grad[name])[0],
                                       (total(up) - total(down)) / (2 * step), rtol=1e-5)
