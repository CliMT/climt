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
        v["surface_roughness_length"], c_dm, c_dh, kappa, g, rd)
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
            267.65253127808245, 298.63047911105866, 255.47882116216994,
            295.7303533698909, 297.82186918006477,
        ],
        "specific_humidity_at_2m": [
            0.007586849626955157, 0.01009638711945141, 0.01776530081088087,
            0.01270201358687748, 0.01305999521890486,
        ],
        "eastward_wind_at_10m": [
            -0.11040172754382793, 0.03352922545803048, -0.021985656148066943,
            -0.01641241156632347, 0.06781641758655438,
        ],
        "northward_wind_at_10m": [
            0.022291264987477816, -0.1175847130425376, -0.0057960065695756196,
            0.027949504727495248, -0.09996591528353467,
        ],
    }
    expected_sums = {
        "air_temperature_at_2m": 55346.91329762354,
        "specific_humidity_at_2m": 2.258801497911352,
        "eastward_wind_at_10m": 9.803803517460185,
        "northward_wind_at_10m": 5.061835498794203,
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
