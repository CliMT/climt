"""SPPT in ``climt.build_gcm(stochastic=...)``: the carry, restarts and budgets."""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl
from numpy.testing import assert_allclose, assert_array_equal

jax = pytest.importorskip("jax")
pytest.importorskip("gfs_dynamical_core.jax.pure_step")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from climt import SPPT  # noqa: E402
from climt.io import Every, GlobalMean, Mean, Output, OutputPlan  # noqa: E402
from climt._core import gcm_jax  # noqa: E402
from climt._core.sppt_jax import (  # noqa: E402
    ENTHALPY_TENDENCY, WATER_TENDENCY, perturb_tendencies)
from tests.column_demo_cases import demo_components  # noqa: E402
from tests.jax_cases import planet as planet_context  # noqa: E402
from tests.test_build_gcm_jax import _gcm_state, _make_surface  # noqa: E402

pytestmark = pytest.mark.jax

DT = timedelta(minutes=30)
START = datetime(2000, 1, 1)
BOTH = {WATER_TENDENCY, ENTHALPY_TENDENCY}


@pytest.fixture(autouse=True)
def dataarray_backend():
    prev = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(prev)


def _build(stochastic, start=START, surface=True):
    """The Earth slab aquaplanet with CORK, 31 x 16 and 10 levels."""
    with planet_context("earth"):
        components = demo_components("earth", cork=True, wrap_steppers=True)
        state = _gcm_state("earth", components, nx=31, ny=16, nz=10, with_ocean=True,
                           start_time=start)
        return climt.build_gcm(
            state, timestep=DT, tendency_components=components["tendency_components"],
            surface=_make_surface("earth") if surface else None, stochastic=stochastic,
            backend="jax")


def _run(model, n_steps):
    model.run(n_steps, outputs=["surface_temperature"], output_every=n_steps)
    return model


def _assert_same_state(a, b, names=None):
    for name in names or a.state:
        assert_array_equal(np.asarray(a.state[name]), np.asarray(b.state[name]), err_msg=name)


def _differ(a, b):
    return not np.array_equal(np.asarray(a.state["air_temperature"]),
                              np.asarray(b.state["air_temperature"]))


def test_zero_amplitude_changes_nothing():
    plain, zero = _run(_build(None), 4), _run(_build(SPPT(standard_deviation=0.0)), 4)
    _assert_same_state(plain, zero, names=plain.state)
    for name in BOTH:
        assert_array_equal(np.asarray(zero.state[name]), 0.0)


def test_none_adds_no_fields_and_no_carry():
    plain, noisy = _build(None), _build(SPPT())
    assert set(noisy.state) - set(plain.state) == BOTH
    assert not BOTH & (set(plain.state) | set(plain.specs) | set(plain.static_fields))
    assert plain.carry["stochastic"] is None
    assert set(noisy.carry["stochastic"]["sppt"]) == {"pattern", "key"}
    assert noisy.state[WATER_TENDENCY].shape == (16, 31)
    assert noisy.specs[WATER_TENDENCY].units == "kg m^-2 s^-1"
    assert noisy.specs[ENTHALPY_TENDENCY].units == "W m^-2"


def test_the_names_are_registered_with_these_units():
    from climt._core.initialization import default_values

    for name, units in ((WATER_TENDENCY, "kg m^-2 s^-1"), (ENTHALPY_TENDENCY, "W m^-2")):
        entry = default_values[name]
        assert (entry["value"], entry["units"], entry["domain"]) == (
            0.0, units, "atmosphere_horizontal")


def test_only_sppt_settings_are_taken():
    with pytest.raises(climt.CompileError, match="stochastic"):
        _build({"standard_deviation": 0.5})


def test_same_seed_same_run_other_seed_other_run():
    a, b, other = (_run(_build(SPPT(seed=seed)), 4) for seed in (1, 1, 2))
    _assert_same_state(a, b)
    assert _differ(a, other)
    assert _differ(a, _run(_build(None), 4))
    for name, value in a.state.items():
        assert np.all(np.isfinite(np.asarray(value))), name


def test_restart_mid_day_is_bit_for_bit():
    start = datetime(2000, 1, 1, 9, 0)
    whole = _run(_build(SPPT(seed=3), start), 8)
    # after 3 steps, between two radiation steps: the cached radiation is needed too
    first = _run(_build(SPPT(seed=3), start), 3)
    checkpoint = first.checkpoint()
    assert all(isinstance(x, (np.ndarray, float, int)) for x in checkpoint["carry"])
    # another seed: the key comes from the checkpoint, not from the model
    second = _build(SPPT(seed=99), start)
    second.restore(checkpoint)
    _run(second, 5)
    assert second.time == whole.time and second.step_index == whole.step_index == 8
    _assert_same_state(whole, second)
    for a, b in zip(jax.tree_util.tree_leaves(whole.carry),
                    jax.tree_util.tree_leaves(second.carry)):
        assert_array_equal(np.asarray(a), np.asarray(b))


def test_checkpoint_without_sppt_is_refused():
    plain, noisy = _build(None), _build(SPPT())
    with pytest.raises(ValueError, match="without stochastic=SPPT"):
        noisy.restore(plain.checkpoint())
    with pytest.raises(ValueError, match="with stochastic=SPPT"):
        plain.restore(noisy.checkpoint())


def test_checkpoint_with_other_settings_is_refused():
    checkpoint = _build(SPPT()).checkpoint()
    other = _build(SPPT(standard_deviation=0.1, decorrelation_time=timedelta(hours=1), seed=4))
    with pytest.raises(ValueError, match="SPPT") as error:
        other.restore(checkpoint)
    for text in ("standard_deviation", "0.5", "0.1", "decorrelation_time"):
        assert text in str(error.value)
    for text in ("seed", "correlation_length_m", "taper"):
        assert text not in str(error.value)


def test_checkpoint_from_before_the_noise_goes_into_a_model_without_it():
    plain = _build(None)
    old = {name: value for name, value in plain.checkpoint().items() if name != "stochastic"}
    plain.restore(old)
    with pytest.raises(ValueError, match="without stochastic=SPPT"):
        _build(SPPT()).restore(old)


def test_without_noise_the_dynamics_get_what_the_physics_made(monkeypatch):
    """With ``stochastic=None`` nothing comes between the two, so the run is that of a model
    that knows of no noise."""
    seen = {}
    physics, dynamics = gcm_jax.run_physics_step, gcm_jax.gfs_step

    def run_physics_step(*args, **kwargs):
        seen["made"] = physics(*args, **kwargs)
        return seen["made"]

    def gfs_step(spec, grid, tendencies, setup):
        seen["given"] = tendencies
        return dynamics(spec, grid, tendencies, setup)

    monkeypatch.setattr(gcm_jax, "run_physics_step", run_physics_step)
    monkeypatch.setattr(gcm_jax, "gfs_step", gfs_step)
    model = _run(_build(None), 2)
    with jax.disable_jit():
        model._step(model.state, model.params, model.carry)
    made = seen["made"][2]
    assert {"air_temperature", "eastward_wind", "specific_humidity"} <= set(seen["given"])
    for name, tendency in seen["given"].items():
        assert_array_equal(tendency, model._gfs_tend_plans[name].apply(made[name], xp=np),
                           err_msg=name)


def test_steps_from_a_quarter_past_do_not_repeat_their_noise():
    # the clock is always half a step off whole steps (the hourly sea takes no such start)
    model = _build(SPPT(seed=1), datetime(2000, 1, 1, 0, 15), surface=False)
    phi, noise = np.exp(-1800.0 / 21600.0), []
    before = np.asarray(model.carry["stochastic"]["sppt"]["pattern"])
    for _ in range(4):
        after = np.asarray(_run(model, 1).carry["stochastic"]["sppt"]["pattern"])
        noise.append(after - phi * before)
        before = after
    for i, a in enumerate(noise):
        for b in noise[i + 1:]:
            assert not np.allclose(a, b, rtol=0, atol=1e-6)


def test_reseed_keeps_the_pattern():
    model = _build(SPPT(seed=1))
    carry = model.reseed(model.carry, 2)
    old, new = model.carry["stochastic"]["sppt"], carry["stochastic"]["sppt"]
    assert_array_equal(old["pattern"], new["pattern"])
    assert not np.array_equal(old["key"], new["key"])
    assert_array_equal(model.reseed(carry, 1)["stochastic"]["sppt"]["key"], old["key"])
    f = model.run_function(1, outputs=["air_temperature"])
    a, _, _ = f(model.state, model.params, model.carry)
    b, _, _ = f(model.state, model.params, carry)
    assert not np.array_equal(a["air_temperature"], b["air_temperature"])
    with pytest.raises(ValueError, match="stochastic"):
        plain = _build(None)
        plain.reseed(plain.carry, 2)


def _perturb(tendencies, q, r, config=SPPT(standard_deviation=1.0), taper=1.0, dt=1800.0,
             dp=1e4, g=9.8, cp=1004.0):
    shape = np.shape(q)
    return perturb_tendencies(
        {name: jnp.asarray(value) for name, value in tendencies.items()}, config,
        jnp.broadcast_to(r, shape[1:]), jnp.broadcast_to(taper, shape[:1]),
        specific_humidity=jnp.asarray(q), layer_pressure_thickness=jnp.broadcast_to(dp, shape),
        dt=dt, gravity=g, heat_capacity=cp)


def test_humidity_tendency_never_dries_below_zero():
    # q = 1e-6, dq * dt = -0.9e-6, factor = 1.9
    dt, q = 1800.0, np.full((1, 1, 1), 1e-6)
    dq = np.full((1, 1, 1), -0.9e-6 / dt)
    new, _ = _perturb({"specific_humidity": dq}, q, 2.0, dt=dt)
    assert q + dt * np.asarray(new["specific_humidity"]) >= 0
    assert new["specific_humidity"] < dq
    # with vapour to spare the factor acts in full
    new, _ = _perturb({"specific_humidity": dq}, 10 * q, 2.0, dt=dt)
    assert_allclose(new["specific_humidity"], 1.9 * dq, rtol=1e-14)
    # where the physics itself dries the air below zero, SPPT does no worse
    new, _ = _perturb({"specific_humidity": 2 * dq}, q, 2.0, dt=dt)
    assert_array_equal(new["specific_humidity"], 2 * dq)


def test_no_pattern_or_no_amplitude_leaves_every_tendency_alone():
    rng = np.random.default_rng(0)
    q = np.maximum(rng.normal(1e-6, 1e-6, (3, 4, 7)), 0.0)
    tendencies = {name: rng.normal(0, 1e-9, q.shape)
                  for name in ("air_temperature", "eastward_wind", "specific_humidity")}
    for r, sigma in ((0.0, 0.5), (0.3, 0.0)):
        new, diagnostics = _perturb(tendencies, q, r, SPPT(standard_deviation=sigma))
        for name in tendencies:
            assert_array_equal(new[name], tendencies[name], err_msg=name)
        for name in BOTH:
            assert_array_equal(diagnostics[name], np.zeros((4, 7)))


def test_the_factor_is_limited_and_acts_on_heat_wind_and_humidity_only():
    names = ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity",
             "surface_air_pressure", "dye")
    ones, q = np.ones((3, 1, 2)), np.ones((3, 1, 2))
    r = np.array([[0.2, -5.0]])
    new, _ = _perturb({name: ones for name in names}, q, r, SPPT(standard_deviation=0.1),
                      taper=np.array([0.0, 0.5, 1.0]))
    factor = np.array([[[1.0, 1.0]], [[1.1, 0.85]], [[1.2, 0.7]]])   # r >= -3 sigma = -0.3
    for name in names[:4]:
        assert_allclose(new[name], factor, rtol=1e-14, err_msg=name)
    for name in names[4:]:
        assert_array_equal(new[name], ones, err_msg=name)
    new, _ = _perturb({"air_temperature": ones}, q, r * 5)
    assert_allclose(new["air_temperature"][0], [[1.9, 0.1]], rtol=1e-14)


def test_diagnostics_are_the_added_water_and_heat(monkeypatch):
    """The two diagnostics of a step equal the column integrals of what the step gave
    the dynamics less what the physics made, recomputed in numpy."""
    seen = {}

    def spy(tendencies, *args, **kwargs):
        new, diagnostics = perturb_tendencies(tendencies, *args, **kwargs)
        seen.update(before=tendencies, given=new)
        return new, diagnostics

    given = {}
    gfs_step = gcm_jax.gfs_step

    def dynamics(spec, grid, tendencies, setup):
        given.update(tendencies)
        return gfs_step(spec, grid, tendencies, setup)

    monkeypatch.setattr(gcm_jax, "perturb_tendencies", spy)
    monkeypatch.setattr(gcm_jax, "gfs_step", dynamics)
    model = _build(SPPT(seed=5))
    _run(model, 2)
    before_state = dict(model.state)
    with jax.disable_jit():
        after, _ = model._step(model.state, model.params, model.carry)
    pressure = np.asarray(before_state["air_pressure_on_interface_levels"])
    with planet_context("earth"):
        gravity = float(sympl.get_constant("gravitational_acceleration", "m s^-2"))
        cp = float(sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"))
    weight = (pressure[:-1] - pressure[1:]) / gravity
    for name, diagnostic, factor in (("specific_humidity", WATER_TENDENCY, 1.0),
                                     ("air_temperature", ENTHALPY_TENDENCY, cp)):
        assert given[name] is seen["given"][name]
        added = np.asarray(given[name]) - np.asarray(seen["before"][name])
        expected = factor * np.sum(added * weight, axis=0)
        assert np.max(np.abs(expected)) > 0
        assert_allclose(np.asarray(after[diagnostic]), expected, rtol=1e-12,
                        atol=1e-12 * np.max(np.abs(expected)))


def test_size_of_the_sppt_water_leak():
    """SPPT does not conserve water. In the first 2 days from this start it adds
    1.45e-6 kg m^-2 s^-1 (0.13 mm/day) in the global mean, most of it on the first day
    (2.6e-6, then 0.3e-6; six seeds gave 0.9e-6 to 1.5e-6 over the 2 days, all of them
    positive). Bounded at twice that, so that a change in the leak is seen."""
    model = _build(SPPT(seed=0))
    plan = OutputPlan(None, [
        Output("leak", [WATER_TENDENCY], [GlobalMean(), Mean(Every(days=2))])])
    model.run(96, outputs=plan)
    (_, _, means), = plan.results["leak"]
    leak = float(means[WATER_TENDENCY])
    assert 0 < abs(leak) < 2 * 1.45e-6
