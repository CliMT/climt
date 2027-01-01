"""``ensemble_run_function``: many members in one call, each as if it ran alone."""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl
from numpy.testing import assert_allclose, assert_array_equal

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
from jax.extend.core import jaxprs_in_params  # noqa: E402

import climt  # noqa: E402
from climt import SPPT  # noqa: E402
from climt.io import (  # noqa: E402
    BoxMean, Checkpoint, Every, GlobalMean, Mean, Monthly, Output, OutputPlan, Sample)
from tests.column_demo_cases import demo_components, demo_state  # noqa: E402
from tests.jax_cases import planet as planet_context  # noqa: E402

pytestmark = pytest.mark.jax

DT = timedelta(minutes=30)
#: Fluxes that are 0 but for round-off here, W m^-2. One ulp of the slab's temperature is
#: 3e-9 W m^-2 over its hour (see _ROUND_OFF_HEAT_FLUX_ATOL in test_column_model_jax.py).
#: The surface's carry holds its energy closure too, as ``closure``.
_RESIDUALS = ("['ocean_mixed_layer_heat_convergence']", "['surface_energy_closure_sea']",
              "['surface']['surfaces']['sea']['closure']")
START = datetime(2000, 1, 1)


@pytest.fixture(autouse=True)
def dataarray_backend():
    prev = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(prev)


def _gcm(stochastic=SPPT(), start=START, sun=False):
    """The Earth slab aquaplanet with hourly CORK, 31 x 16 and 10 levels; with
    ``sun``, under the sunlight of its longitude and time."""
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    from tests.test_build_gcm_jax import _gcm_state, _make_surface

    with planet_context("earth"):
        components = demo_components("earth", cork=True, wrap_steppers=True)
        if sun:
            components["diagnostic_components"] = [climt.KeplerInstellation()]
        state = _gcm_state("earth", components, nx=31, ny=16, nz=10, with_ocean=True,
                           start_time=start)
        return climt.build_gcm(state, timestep=DT, surface=_make_surface("earth"),
                               stochastic=stochastic, backend="jax", **components)


@pytest.fixture(scope="module")
def gcm():
    """One model for the tests that leave its state alone."""
    prev = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        return _gcm()
    finally:
        sympl.set_backend(prev)


def _plan(hours=3):
    return OutputPlan(None, [
        Output("box", ["air_temperature", "surface_temperature"],
               [BoxMean(lat=(30, 60), lon=(350, 40)), Mean(Every(hours=hours))]),
        Output("global", ["downwelling_shortwave_flux_in_air"],
               [GlobalMean(), Mean(Every(hours=hours))]),
    ])


def _stack(trees):
    return jax.tree_util.tree_map(lambda *leaves: jnp.stack(leaves), *trees)


def _stack_carries(carries):
    return {**_stack(carries), "step_index": carries[0]["step_index"]}


def _member(tree, i):
    return jax.tree_util.tree_map(lambda leaf: leaf[i], tree)


def _alone(model, plan, n_steps, state, carry):
    """The same steps through ``run_function``."""
    f = model.run_function(n_steps, plan)
    state, carry, emitted = f(state, model.params,
                              {"model": carry, "outputs": plan.device_init(jnp)})
    return state, carry["model"], emitted


def _assert_close(got, expected):
    """To 1e-9 of each array's largest value; the residuals to 1e-8 W m^-2."""
    got, treedef = jax.tree_util.tree_flatten_with_path(got)
    expected, other = jax.tree_util.tree_flatten_with_path(expected)
    assert treedef == other
    failures = {}
    for (path, a), (_, b) in zip(got, expected):
        a, b, name = np.asarray(a), np.asarray(b), jax.tree_util.keystr(path)
        assert a.dtype == b.dtype, name
        atol = 1e-9 * np.max(np.abs(b), initial=0.0)
        if any(residual in name for residual in _RESIDUALS):
            atol = 1e-8
        if not np.allclose(a, b, rtol=1e-9, atol=atol):
            failures[name] = (np.max(np.abs(a - b)), np.max(np.abs(b)))
    assert not failures, "largest difference and value: {}".format(failures)


def test_members_match_single_runs(gcm):
    states, carries = [], []
    for i in range(3):
        state = dict(gcm.state)
        rng = np.random.default_rng(i)
        for name in ("eastward_wind", "northward_wind"):
            state[name] = state[name] + 2.0 * rng.standard_normal(state[name].shape)
        states.append(state)
        carries.append(gcm.reseed(gcm.initial_carry(state), 10 + i))
    before = np.asarray(gcm.state["eastward_wind"])

    f = gcm.ensemble_run_function(6, _plan())
    out_states, out_carries, emitted = f(_stack(states), gcm.params, _stack_carries(carries))

    assert np.shape(out_carries["step_index"]) == () and int(out_carries["step_index"]) == 6
    assert emitted["box"]["air_temperature"].shape == (3, 1, 10)    # member, period, level
    assert emitted["box"]["surface_temperature"].shape == (3, 1)
    assert f.emit_times == {"box": [timedelta(hours=3)], "global": [timedelta(hours=3)]}
    for i in range(3):
        state, carry, single = _alone(gcm, _plan(), 6, states[i], carries[i])
        _assert_close(_member(out_states, i), state)
        carry.pop("step_index")
        mine = {name: value for name, value in out_carries.items() if name != "step_index"}
        _assert_close(_member(mine, i), carry)
        _assert_close(_member(emitted, i), single)
    winds = np.asarray(out_states["eastward_wind"])
    assert not np.allclose(winds[0], winds[1]) and not np.allclose(winds[1], winds[2])
    # the model is where it was
    assert gcm.step_index == 0 and gcm.time == START
    assert_array_equal(np.asarray(gcm.state["eastward_wind"]), before)


def test_members_keep_their_own_clock():
    # one state, 12 h apart, under the sun
    model = _gcm(sun=True)
    first = model.initial_carry()
    second = {**first, "time_seconds": first["time_seconds"] + 43200.0}
    f = model.ensemble_run_function(6, _plan())
    states, carries, emitted = f(_stack([model.state] * 2), model.params,
                                 _stack_carries([first, second]))
    assert_array_equal(np.asarray(carries["time_seconds"]), [10800.0, 54000.0])
    shortwave = np.asarray(states["downwelling_shortwave_flux_in_air"])[:, -1]
    day = shortwave > 0
    assert not np.allclose(shortwave[0], shortwave[1])
    assert np.any(day[0] & ~day[1]) and np.any(day[1] & ~day[0])
    patterns = np.asarray(carries["stochastic"]["sppt"]["pattern"])
    assert not np.allclose(patterns[0], patterns[1])
    for i, carry in enumerate((first, second)):
        state, _, single = _alone(model, _plan(), 6, model.state, carry)
        _assert_close(_member(states, i), state)
        _assert_close(_member(emitted, i), single)


def _count(jaxpr, primitive):
    """The number of ``primitive`` equations in ``jaxpr`` and all it calls."""
    n = 0
    for eqn in jaxpr.eqns:
        n += eqn.primitive.name == primitive
        for inner in jaxprs_in_params(eqn.params):
            n += _count(inner, primitive)
    return n


def test_radiation_is_still_conditional(gcm):
    plan = _plan()
    single = gcm.run_function(6, plan)
    carry = gcm.initial_carry()
    alone = jax.make_jaxpr(single)(
        gcm.state, gcm.params, {"model": carry, "outputs": plan.device_init(jnp)})
    together = jax.make_jaxpr(gcm.ensemble_run_function(6, _plan()))(
        _stack([gcm.state] * 3), gcm.params, _stack_carries([carry] * 3))
    conditions = _count(alone.jaxpr, "cond")
    assert conditions >= 3        # shortwave, longwave, the ocean
    assert _count(together.jaxpr, "cond") == conditions


def test_a_counter_for_each_member_is_refused(gcm):
    f = gcm.ensemble_run_function(6, _plan())
    with pytest.raises(ValueError, match="step_index"):
        f(_stack([gcm.state] * 2), gcm.params, _stack([gcm.initial_carry()] * 2))


def test_counter_may_restart_at_a_day_boundary(gcm):
    """The second day is the same whether the counter goes on from 48 or from 0."""
    f = gcm.ensemble_run_function(48, _plan(hours=24))
    carries = _stack_carries([gcm.reseed(gcm.initial_carry(), seed) for seed in (1, 2)])
    states, carries, _ = f(_stack([gcm.state] * 2), gcm.params, carries)
    assert int(carries["step_index"]) == 48
    went_on = f(states, gcm.params, carries)
    restarted = f(states, gcm.params, {**carries, "step_index": jnp.asarray(0, jnp.int32)})
    assert int(went_on[1].pop("step_index")) == 96
    assert int(restarted[1].pop("step_index")) == 48
    for a, b in zip(jax.tree_util.tree_leaves(went_on), jax.tree_util.tree_leaves(restarted),
                    strict=True):
        assert_array_equal(np.asarray(a), np.asarray(b))
    assert np.all(np.isfinite(np.asarray(went_on[0]["air_temperature"])))


def test_part_of_an_output_period_is_refused(gcm, tmp_path):
    with pytest.raises(ValueError, match="box.*7 steps"):
        gcm.ensemble_run_function(7, _plan())
    with pytest.raises(ValueError, match="global"):
        gcm.ensemble_run_function(6, OutputPlan(None, [
            Output("box", ["surface_temperature"], [Mean(Every(hours=1))]),
            Output("global", ["surface_temperature"], [Mean(Every(days=1))])]))
    with pytest.raises(ValueError, match="monthly.*Every"):
        gcm.ensemble_run_function(48, OutputPlan(None, [
            Output("monthly", ["surface_temperature"], [Mean(Monthly())])]))
    with pytest.raises(ValueError, match="in-memory"):
        gcm.ensemble_run_function(6, OutputPlan(tmp_path / "run", [
            Output("box", ["surface_temperature"], [Mean(Every(hours=1))]),
            Checkpoint(Every(hours=1))]))


def _column(start):
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = demo_state("earth", components)
        state["time"] = start
        return climt.build_column_model(state, timestep=timedelta(minutes=10), backend="jax",
                                        **components)


def test_periods_count_from_the_start_of_the_call():
    """Also when the model's clock is inside a period of the calendar, and after it ran."""
    model = _column(datetime(2000, 1, 1, 1, 20))
    model.run(5, outputs=["air_temperature"])
    plan = OutputPlan(None, [
        Output("mean", ["air_temperature"], [Mean(Every(hours=1))]),
        Output("sample", ["air_temperature"], [Sample(Every(minutes=30)), Mean(Every(hours=1))])])
    warmer = {**model.state, "air_temperature": model.state["air_temperature"] + 1.0}
    states = [model.state, warmer]
    f = model.ensemble_run_function(12, plan)
    out, carries, emitted = f(_stack(states), model.params, _stack_carries([model.carry] * 2))
    assert f.emit_times["mean"] == [timedelta(hours=1), timedelta(hours=2)]
    assert int(carries["step_index"]) == 17
    every_step = model.run_function(12, outputs=["air_temperature"])
    for i, state in enumerate(states):
        final, _, record = every_step(state, model.params, model.carry)
        steps = np.asarray(record["air_temperature"])
        assert_allclose(emitted["mean"]["air_temperature"][i],
                        [steps[:6].mean(axis=0), steps[6:].mean(axis=0)], rtol=1e-12)
        assert_allclose(emitted["sample"]["air_temperature"][i],
                        [steps[[2, 5]].mean(axis=0), steps[[8, 11]].mean(axis=0)], rtol=1e-12)
        assert_allclose(out["air_temperature"][i], final["air_temperature"], rtol=1e-12)
    # a second call starts with empty means, and the plan serves another length too
    again = f(_stack(states), model.params, _stack_carries([model.carry] * 2))[2]
    assert_array_equal(again["mean"]["air_temperature"], emitted["mean"]["air_temperature"])
    short = model.ensemble_run_function(6, plan)(
        _stack(states), model.params, _stack_carries([model.carry] * 2))[2]
    assert_array_equal(short["mean"]["air_temperature"][:, 0],
                       emitted["mean"]["air_temperature"][:, 0])
