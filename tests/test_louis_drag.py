"""climt.LouisDrag: standalone Louis (1979) surface drag coefficients."""
import numpy as np
import pytest
from sympl import get_constant

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._components.stable_boundary_layer.component import StableBoundaryLayerParams


def _state(nx=None, ny=None, nz=30, air_T=250.0, q=0.0, u=10.0, v=0.0,
           Ts=320.0, qs=0.02, z0=None):
    comp = climt.LouisDrag()
    state = climt.get_default_state(
        [comp], grid_state=climt.get_grid(nx=nx, ny=ny, nz=nz))
    np.asarray(state["air_temperature"])[:] = air_T
    np.asarray(state["specific_humidity"])[:] = q
    np.asarray(state["eastward_wind"])[:] = u
    np.asarray(state["northward_wind"])[:] = v
    np.asarray(state["surface_temperature"])[:] = Ts
    np.asarray(state["surface_specific_humidity"])[:] = qs
    if z0 is not None:
        np.asarray(state["surface_roughness_length"])[:] = z0
    return state


# Extracted from StableBoundaryLayer's base-commit kernel (lines 62-110 of
# climt/_components/stable_boundary_layer/component.py) on the unstable and
# stable states of tests/test_stable_boundary_layer.py.
@pytest.mark.parametrize(
    "label, state_kw, stable_function, expected_cm, expected_ch",
    [
        (
            "unstable",
            dict(air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02),
            "long_tail",
            0.0010191430345894009,
            0.0014336823143703751,
        ),
        (
            "unstable",
            dict(air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02),
            "louis1979",
            0.0010191430345894009,
            0.0014336823143703751,
        ),
        (
            "stable",
            dict(air_T=260.0, q=0.0, u=5.0, v=0.0, Ts=240.0, qs=0.0),
            "long_tail",
            0.00016327210623461762,
            0.00022063798139813193,
        ),
        (
            "stable",
            dict(air_T=260.0, q=0.0, u=5.0, v=0.0, Ts=240.0, qs=0.0),
            "louis1979",
            6.0057024904752425e-05,
            8.1158141763178952e-05,
        ),
    ],
)
def test_louis_drag_matches_old_kernel(
    label, state_kw, stable_function, expected_cm, expected_ch
):
    comp = climt.LouisDrag(stable_function=stable_function)
    state = _state(**state_kw)
    out = comp(state)
    cm = float(np.asarray(out["surface_drag_coefficient_for_momentum_in_air"]).ravel()[0])
    ch = float(np.asarray(out["surface_drag_coefficient_for_heat_in_air"]).ravel()[0])
    assert cm == pytest.approx(expected_cm, rel=1e-12, abs=0.0), f"{label}/{stable_function}"
    assert ch == pytest.approx(expected_ch, rel=1e-12, abs=0.0), f"{label}/{stable_function}"


def test_louis_drag_defaults_match_sbl_params():
    import inspect

    sig = inspect.signature(climt.LouisDrag.__init__)
    defaults = StableBoundaryLayerParams._field_defaults
    assert sig.parameters["stability_constant"].default == defaults["b"]
    assert sig.parameters["louis_c_star_momentum"].default == defaults["c_star_m"]
    assert sig.parameters["louis_c_star_heat"].default == defaults["c_star_h"]
    assert sig.parameters["neutral_drag_ratio"].default == defaults["R"]
    assert sig.parameters["gustiness"].default == defaults["gust"]
    assert sig.parameters["stable_function"].default == "long_tail"


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(stable_function="short"),
        dict(gustiness=0.0),
        dict(gustiness=-1.0),
    ],
)
def test_louis_drag_invalid_options_raise(kwargs):
    with pytest.raises(ValueError):
        climt.LouisDrag(**kwargs)


def test_louis_drag_per_cell_roughness_length():
    comp = climt.LouisDrag()
    z0_vals = np.array([3.21e-5, 0.01, 0.1])
    grid = _state(nx=3, nz=20, u=6.0, air_T=280.0, Ts=285.0, qs=0.01, q=0.005)
    np.asarray(grid["surface_roughness_length"])[:] = z0_vals.reshape(
        np.asarray(grid["surface_roughness_length"]).shape
    )
    out_grid = comp(grid)
    cm_grid = np.asarray(out_grid["surface_drag_coefficient_for_momentum_in_air"]).ravel()
    ch_grid = np.asarray(out_grid["surface_drag_coefficient_for_heat_in_air"]).ravel()

    assert cm_grid[0] < cm_grid[1] < cm_grid[2]
    for i, z0_i in enumerate(z0_vals):
        single = _state(nz=20, u=6.0, air_T=280.0, Ts=285.0, qs=0.01, q=0.005, z0=z0_i)
        out_single = comp(single)
        assert cm_grid[i] == pytest.approx(
            float(np.asarray(out_single["surface_drag_coefficient_for_momentum_in_air"]).ravel()[0]),
            rel=1e-13,
            abs=0.0,
        )
        assert ch_grid[i] == pytest.approx(
            float(np.asarray(out_single["surface_drag_coefficient_for_heat_in_air"]).ravel()[0]),
            rel=1e-13,
            abs=0.0,
        )


@pytest.fixture
def titan():
    load_atmospheric_properties("titan")
    yield
    reset_atmospheric_properties()


def test_louis_drag_runs_under_titan(titan):
    comp = climt.LouisDrag()
    state = _state(nz=20, air_T=92.0, q=0.01, u=1.0, Ts=93.0, qs=0.02)
    np.asarray(state["surface_air_pressure"])[:] = 1.467e5
    out = comp(state)
    for name in comp.diagnostic_properties:
        val = np.asarray(out[name])
        assert np.all(np.isfinite(val)) and np.all(val > 0.0), name


@pytest.mark.jax
@pytest.mark.parametrize("stable_function", ["long_tail", "louis1979"])
def test_louis_drag_jax_parity_and_calm_grad(stable_function):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    nlev, ncol = 4, 4
    p = np.tile(np.array([[99500.0, 100200.0, 98500.0, 99800.0]]), (nlev, 1))
    ps = np.array([100000.0, 101000.0, 99000.0, 100500.0])
    T = np.tile(np.array([[285.0, 290.0, 260.0, 288.0]]), (nlev, 1))
    q = np.tile(np.array([[0.008, 0.002, 0.0, 0.005]]), (nlev, 1))
    u = np.tile(np.array([[4.0, -3.0, 0.2, 0.0]]), (nlev, 1))
    v = np.tile(np.array([[3.0, 4.0, -0.1, 0.0]]), (nlev, 1))
    Ts = np.array([292.0, 286.0, 240.0, 288.0])
    qs = np.array([0.014, 0.004, 0.0, 0.005])
    z0 = np.array([0.01, 3.21e-5, 0.05, 0.001])

    s_np = {
        "air_temperature": T,
        "specific_humidity": q,
        "eastward_wind": u,
        "northward_wind": v,
        "air_pressure": p,
        "surface_air_pressure": ps,
        "surface_temperature": Ts,
        "surface_specific_humidity": qs,
        "surface_roughness_length": z0,
    }
    comp = climt.LouisDrag(stable_function=stable_function)
    ref = comp.array_call(s_np)
    s_jx = {k: jnp.asarray(val) for k, val in s_np.items()}
    got = comp.array_call(s_jx)

    for key in ref:
        assert isinstance(got[key], jax.Array)
        np.testing.assert_allclose(np.asarray(got[key]), ref[key], rtol=1e-12, atol=0.0, err_msg=key)

    # Neutral calm column: gradients wrt wind, Ts and z0 must be finite.
    rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    T_neutral = 288.0 * np.power(p / ps[None, :], rd / cp)
    s_calm = {
        **s_jx,
        "air_temperature": jnp.asarray(T_neutral),
        "specific_humidity": jnp.zeros_like(s_jx["specific_humidity"]),
        "eastward_wind": jnp.zeros_like(s_jx["eastward_wind"]),
        "northward_wind": jnp.zeros_like(s_jx["northward_wind"]),
        "surface_temperature": jnp.full((ncol,), 288.0),
        "surface_specific_humidity": jnp.zeros((ncol,)),
    }

    def loss_for(key):
        def _loss(val):
            res = comp.array_call({**s_calm, key: val})
            return (
                jnp.sum(res["surface_drag_coefficient_for_momentum_in_air"])
                + jnp.sum(res["surface_drag_coefficient_for_heat_in_air"])
            )
        return _loss

    for key in ("eastward_wind", "northward_wind", "surface_temperature", "surface_roughness_length"):
        grad = np.asarray(jax.grad(loss_for(key))(s_calm[key]))
        assert np.all(np.isfinite(grad)), f"{stable_function}: non-finite grad wrt {key}"


@pytest.mark.jax
def test_louis_drag_x64_off_refused():
    pytest.importorskip("jax")
    from tests.test_jax_isolation import run

    code = (
        "import jax, jax.numpy as jnp, climt\n"
        "from climt._core.jax_support import JaxPrecisionError\n"
        "assert not jax.config.jax_enable_x64\n"
        "try:\n"
        "    climt.LouisDrag().array_call({'air_temperature': jnp.ones((4, 2))})\n"
        "except JaxPrecisionError as error:\n"
        "    assert 'jax.config.update(\"jax_enable_x64\", True)' in str(error)\n"
        "else:\n"
        "    raise SystemExit('no error')\n"
    )
    result = run(code)
    assert result.returncode == 0, result.stderr
