import numpy as np
import pytest
import sympl

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from climt import HuangCondensation, compile_component  # noqa: E402
from tests.jax_cases import planet_column  # noqa: E402


def _earth_huang_state(q_scale=3.0):
    col = planet_column("earth")
    nlev, ncol = col["air_temperature"].shape
    grid = climt.get_grid(nx=ncol, ny=1, nz=nlev)
    comp = HuangCondensation()
    state = climt.get_default_state([comp], grid_state=grid)
    state["air_temperature"].values[:] = col["air_temperature"].reshape(nlev, 1, ncol)
    state["specific_humidity"].values[:] = (col["specific_humidity"] * q_scale).reshape(nlev, 1, ncol)
    state["air_pressure"].values[:] = col["air_pressure"].reshape(nlev, 1, ncol)
    state["air_pressure_on_interface_levels"].values[:] = (
        col["air_pressure_on_interface_levels"].reshape(nlev + 1, 1, ncol)
    )
    return comp, state


def test_compiled_huang_condensation_runs_on_jax_arrays_under_jit():
    comp, state = _earth_huang_state()
    c = compile_component(comp, state)
    raw_numpy = c.extract(state)
    raw = {k: jnp.asarray(v) for k, v in raw_numpy.items()}

    out_np = c(raw_numpy, timestep=600.0)
    out = jax.jit(lambda r: c(r, timestep=600.0, xp=jnp))(raw)

    assert len(out) == 2
    for d_jx, d_np in zip(out, out_np):
        assert set(d_jx.keys()) == set(d_np.keys())
        for key in d_np:
            assert isinstance(d_jx[key], jax.Array), f"{key} is not a jax.Array"
            np.testing.assert_allclose(np.asarray(d_jx[key]), d_np[key], rtol=1e-12, atol=0)


def test_compiled_plans_handle_units_transpose_and_broadcast_under_jit():
    class AffineBroadcastComponent(sympl.TendencyComponent):
        input_properties = {
            "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
            "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
            "surface_temperature": {"dims": ["*"], "units": "degK"},
        }
        tendency_properties = {
            "air_temperature": {"units": "degK s^-1"},
        }
        diagnostic_properties = {
            "surface_excess": {"dims": ["mid_levels", "*"], "units": "degK"},
            "profile_level": {"dims": ["mid_levels"], "units": "Pa"},
        }

        def array_call(self, state):
            diff = state["air_temperature"] - state["surface_temperature"][None, :]
            return (
                {"air_temperature": 1e-5 * diff},
                {
                    "surface_excess": diff,
                    "profile_level": state["air_pressure"][:, 0],
                },
            )

    comp = AffineBroadcastComponent()
    grid = climt.get_grid(nx=3, ny=2, nz=5)
    state = climt.get_default_state([comp], grid_state=grid)
    state["air_temperature"] = state["air_temperature"].transpose("lon", "lat", "mid_levels")
    state["air_pressure"] = state["air_pressure"].to_units("hPa")
    state["surface_temperature"] = state["surface_temperature"].to_units("degC")
    # Remove lat dim from surface_temperature so _InputPlan broadcasts it to full wildcard shape
    state["surface_temperature"] = state["surface_temperature"].isel(lat=0, drop=True)
    # Put profile_level in state with extra dims and hPa units so _OutputPlan scales and broadcasts it
    state["profile_level"] = state["air_pressure"].copy()

    c = compile_component(comp, state)
    raw_numpy = c.extract(state)
    raw = {k: jnp.asarray(v) for k, v in raw_numpy.items()}

    out_np = c(raw_numpy)
    out_jx = jax.jit(lambda r: c(r, xp=jnp))(raw)

    for d_jx, d_np in zip(out_jx, out_np):
        assert set(d_jx.keys()) == set(d_np.keys())
        for key in d_np:
            assert isinstance(d_jx[key], jax.Array), f"{key} is not a jax.Array"
            np.testing.assert_allclose(np.asarray(d_jx[key]), d_np[key], rtol=1e-12, atol=0)


def test_numpy_call_unchanged():
    comp, state = _earth_huang_state()
    c = compile_component(comp, state)
    raw_numpy = c.extract(state)
    before = {k: v.copy() for k, v in raw_numpy.items()}

    out = c(raw_numpy, timestep=600.0)
    for d in out:
        for key, arr in d.items():
            assert isinstance(arr, np.ndarray), f"{key} is not np.ndarray"
            assert not isinstance(arr, jax.Array)
    for key in before:
        np.testing.assert_array_equal(raw_numpy[key], before[key])

    # InputPlan.apply(xp=np) still returns a copy so mutating it never modifies raw
    for plan in c._input_plans:
        arr = raw_numpy[plan.name]
        orig = arr.copy()
        applied = plan.apply(arr)
        assert isinstance(applied, np.ndarray)
        applied[...] = -999.0
        np.testing.assert_array_equal(arr, orig)


def test_input_plan_preserves_non_numeric_numpy_array_for_jax():
    from climt._core.compile import ArrayPlan, _InputPlan

    area = np.array([["sea", "land"]], dtype="<U4")
    input_plan = _InputPlan()
    input_plan.perm = (1, 0)
    input_plan.expand_shape = None
    input_plan.scale = None
    input_plan.offset = None
    input_plan.broadcast_shape = None
    input_plan.flat_shape = None
    out = input_plan.apply(area, xp=jnp)
    assert isinstance(out, np.ndarray)
    np.testing.assert_array_equal(out, area.T)

    array_plan = ArrayPlan(None, 0, (1, 0), None, None, None, None)
    out2 = array_plan.apply(area, xp=jnp)
    assert isinstance(out2, np.ndarray)
    np.testing.assert_array_equal(out2, area.T)
