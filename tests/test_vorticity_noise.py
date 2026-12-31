"""``climt.VorticityNoise``: its wind, and what it does in ``climt.build_gcm(stochastic=...)``."""
from datetime import datetime, timedelta
import pickle

import numpy as np
import pytest
import sympl
from numpy.testing import assert_allclose, assert_array_equal

import climt
from climt import SPPT, VorticityNoise


def test_settings_are_checked_and_frozen():
    for bad in (dict(energy_input_rate=-1), dict(energy_input_rate=float("nan")),
                dict(correlation_length_m=0), dict(decorrelation_time=timedelta(0)),
                dict(surface_taper=(0.85, 0.95)), dict(stratosphere_taper=(0.10, 0.05)),
                dict(seed=-1)):
        with pytest.raises(ValueError, match="VorticityNoise"):
            VorticityNoise(**bad)
    with pytest.raises(AttributeError):
        VorticityNoise().seed = 3


jax = pytest.importorskip("jax")
pytest.importorskip("gfs_dynamical_core.jax.pure_step")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
from gfs_dynamical_core.jax.states import GridState  # noqa: E402
from gfs_dynamical_core.jax.transforms import (  # noqa: E402
    get_gaussian_latitudes, grid_to_spectral, s2_forward)

from climt._core import gcm_jax, sppt_jax  # noqa: E402
from climt._core.random_pattern_jax import vertical_taper  # noqa: E402
from climt._core.vorticity_noise_jax import (  # noqa: E402
    KINETIC_ENERGY_TENDENCY, add_wind_tendency, forcing_std, initial_streamfunction,
    next_streamfunction, random_key, wind_tendency)
from tests.golden import make_gcm_noise  # noqa: E402
from tests.jax_cases import planet as planet_context  # noqa: E402
from tests.test_build_gcm_sppt import (  # noqa: E402
    _assert_same_state, _build, _differ, _run, dataarray_backend)
from tests.test_ensemble_run_function import (  # noqa: E402
    _alone, _assert_close, _gcm, _member, _plan, _stack, _stack_carries)
from tests.test_sppt_jax import DT, RADIUS, _area_mean, _config, _keys  # noqa: E402

pytestmark = pytest.mark.jax
__all__ = ("dataarray_backend",)       # the fixture, used by every test here

#: rms of the default wind tendency, m s^-2: sqrt(1e-5 m^2 s^-3 / 6 h)
RMS = np.sqrt(1e-5 / 21600.0)


def _initial(tc, n, config=VorticityNoise()):
    return jax.vmap(lambda key: initial_streamfunction(config, key, tc, DT))(_keys(n))


def _winds(streamfunctions, tc):
    return jax.vmap(lambda psi: wind_tendency(psi, tc))(streamfunctions)


def _vorticity_and_divergence(u, v, tc):
    """The dynamical core's own forward transform of a wind on ``(lat, lon)``."""
    empty = jnp.zeros((1,) + u.shape)
    spectral = grid_to_spectral(GridState(
        u=u[None], v=v[None], temperature=empty, vorticity=empty, divergence=empty,
        log_surface_pressure=empty[0], tracers=empty[None]), tc)
    return np.asarray(spectral.vorticity[0]), np.asarray(spectral.divergence[0])


@pytest.mark.parametrize("L", [16, 32, 48])
def test_rms_of_the_wind_tendency(L):
    tc = _config(L)
    u, v = _winds(_initial(tc, 200), tc)
    assert u.shape == (200, L, 2 * L - 1)
    assert np.sqrt(_area_mean(u ** 2 + v ** 2, L).mean()) == pytest.approx(RMS, rel=0.03)


@pytest.mark.parametrize("L", [16, 32])
def test_rms_is_the_same_at_every_latitude(L):
    tc = _config(L)
    speed2 = jax.jit(jax.vmap(lambda key: sum(
        x ** 2 for x in wind_tendency(initial_streamfunction(VorticityNoise(), key, tc, DT), tc))))
    squares = np.mean([np.mean(np.asarray(speed2(keys)), axis=(0, 2))
                       for keys in _keys(4000).reshape(10, 400, 2)], axis=0)
    assert_allclose(np.sqrt(squares), RMS, rtol=0.05)


def test_no_divergence():
    # and finite in the rows next to the poles
    tc = _config(32)
    for psi in _initial(tc, 3):
        u, v = wind_tendency(psi, tc)
        assert np.all(np.isfinite(u)) and np.all(np.isfinite(v))
        vorticity, divergence = _vorticity_and_divergence(u, v, tc)
        assert np.max(np.abs(vorticity)) > 0
        assert np.max(np.abs(divergence)) < 1e-12 * np.max(np.abs(vorticity))


def test_vorticity_is_the_laplacian_of_the_streamfunction():
    tc = _config(32)
    psi = _initial(tc, 1)[0]
    vorticity, _ = _vorticity_and_divergence(*wind_tendency(psi, tc), tc)
    n = np.arange(32)
    expected = -(n * (n + 1) / RADIUS ** 2)[:, None] * np.asarray(psi)
    assert_allclose(vorticity, expected, rtol=0, atol=1e-12 * np.max(np.abs(expected)))
    # an eastward wind U cos(lat) everywhere has the streamfunction -a U sin(lat)
    lat = np.asarray(get_gaussian_latitudes(32))[:, None] * np.ones((1, 63))
    assert lat[0, 0] > 0
    u, v = wind_tendency(s2_forward(jnp.asarray(-RADIUS * 3.0 * np.sin(lat)), 32, "gl"), tc)
    assert_allclose(u, 3.0 * np.cos(lat), atol=1e-11)
    assert_allclose(v, 0.0, atol=1e-11)


def test_nothing_outside_the_truncation():
    tc = _config(16)
    std = np.asarray(forcing_std(VorticityNoise(), tc, DT))
    assert std[0] == 0.0 and np.all(std[tc.truncation + 1:] == 0.0)
    assert np.all(std[1:tc.truncation + 1] > 0.0)


def _advance(config, tc, n):
    return jax.jit(lambda psi, seconds: jax.vmap(
        lambda p, key: next_streamfunction(p, config, key, seconds, tc, DT))(psi, _keys(n)))


def test_autocorrelation_in_time():
    # 12 steps of 30 min = 6 h, the decorrelation time
    tc, config = _config(32), VorticityNoise()
    first = last = _initial(tc, 200)
    advance = _advance(config, tc, 200)
    for step in range(12):
        last = advance(last, step * DT)
    (u0, v0), (u1, v1) = _winds(first, tc), _winds(last, tc)
    assert np.sqrt(_area_mean(u1 ** 2 + v1 ** 2, 32).mean()) == pytest.approx(RMS, rel=0.03)
    covariance = _area_mean(u0 * u1 + v0 * v1, 32).mean()
    assert covariance / RMS ** 2 == pytest.approx(np.exp(-1), abs=0.05)


def test_a_free_wind_gains_the_stated_energy():
    """A wind that only the noise moves gains ``energy_input_rate`` once it has moved for
    several decorrelation times, and the diagnostic says so."""
    tc, config, members = _config(16), VorticityNoise(), 200
    dp, gravity = 1e4, 9.8
    advance = _advance(config, tc, members)
    psi = _initial(tc, members)
    u = v = np.zeros((members, 1, 16, 31))

    @jax.jit
    def step(psi, u, v):
        return jax.vmap(lambda p, a, b: add_wind_tendency(
            {}, config, p, jnp.ones(1), tc, eastward_wind=a, northward_wind=b,
            layer_pressure_thickness=jnp.full(a.shape, dp), dt=DT, gravity=gravity))(psi, u, v)

    gains = []
    for i in range(96):                         # 48 h, the first 24 h left out
        psi = advance(psi, i * DT)
        tendencies, diagnostics = step(psi, u, v)
        u, v = u + DT * tendencies["eastward_wind"], v + DT * tendencies["northward_wind"]
        if i >= 48:
            gains.append(_area_mean(diagnostics[KINETIC_ENERGY_TENDENCY], 16).mean())
    assert np.mean(gains) * gravity / dp == pytest.approx(1e-5, rel=0.1)


@pytest.mark.parametrize("case, stochastic", [("none", None), ("sppt", SPPT(seed=1))])
def test_sppt_and_none_are_unchanged(case, stochastic):
    """Bit for bit what climt gave before ``VorticityNoise``, where the machine and the versions
    are those of the stored run; elsewhere to 1e-9 of each field's largest value."""
    with np.load(make_gcm_noise.FILE) as stored:
        same_machine = str(stored["made_with"]) == make_gcm_noise.made_with()
        expected = {name.split("/")[1]: stored[name] for name in stored
                    if name.startswith(case + "/")}
    got = make_gcm_noise.run(stochastic)
    assert set(got) == set(expected)
    for name in got:
        if same_machine:
            assert_array_equal(got[name], expected[name], err_msg=name)
        else:
            assert_allclose(got[name], expected[name], rtol=0, err_msg=name,
                            atol=1e-9 * np.max(np.abs(expected[name])))


def test_names_and_carry():
    from climt._core.initialization import default_values

    entry = default_values[KINETIC_ENERGY_TENDENCY]
    assert (entry["value"], entry["units"], entry["domain"]) == (
        0.0, "W m^-2", "atmosphere_horizontal")
    plain, noisy, both = (_build(s) for s in (
        None, VorticityNoise(), (VorticityNoise(), SPPT())))
    assert set(noisy.state) - set(plain.state) == {KINETIC_ENERGY_TENDENCY}
    assert len(set(both.state) - set(plain.state)) == 3
    assert noisy.specs[KINETIC_ENERGY_TENDENCY].units == "W m^-2"
    assert set(noisy.carry["stochastic"]) == {"vorticity_noise"}
    assert set(both.carry["stochastic"]) == {"sppt", "vorticity_noise"}


@pytest.mark.parametrize("bad", [(SPPT(), SPPT()), (SPPT(), None), (), "noise",
                                 {"energy_input_rate": 1e-5}])
def test_other_values_of_stochastic_are_refused(bad):
    with pytest.raises(climt.CompileError, match="stochastic"):
        _build(bad)


@pytest.mark.parametrize("stochastic", [SPPT(), VorticityNoise(), (SPPT(), VorticityNoise())])
def test_steps_below_a_second_are_refused(stochastic):
    # the noise is numbered by whole seconds, so such steps would share it
    with pytest.raises(climt.CompileError, match="1 s"):
        climt.build_gcm({}, timestep=timedelta(milliseconds=999), stochastic=stochastic)
    for timestep, noise in ((timedelta(seconds=1), stochastic), (timedelta(seconds=0.5), None)):
        with pytest.raises(Exception) as error:         # there is no state
            climt.build_gcm({}, timestep=timestep, stochastic=noise)
        assert "1 s" not in str(error.value)


def test_equal_seeds_give_independent_noises():
    """No shared random numbers: the correlation of the two noises over all coefficients of
    200 seeds is that of independent numbers (0.01), for the initial patterns and for what the
    steps add, also the one a second before 2000-01-01, whose number SPPT's initial pattern has."""
    tc = _config(16)
    sppt, vorticity = SPPT(), VorticityNoise()
    used = slice(1, tc.truncation + 1)
    zero = jnp.zeros((16, 31), dtype=complex)

    def draws(seed):
        a, b = sppt_jax.random_key(seed), random_key(seed)
        std_a = sppt_jax.forcing_std(sppt, tc, DT)[used, None]
        std_b = forcing_std(vorticity, tc, DT)[used, None]
        first = (sppt_jax.initial_pattern(sppt, a, tc, DT)[used] / std_a,
                 initial_streamfunction(vorticity, b, tc, DT)[used] / std_b)
        steps = [(sppt_jax.next_pattern(zero, sppt, a, t, tc, DT)[used] / std_a,
                  next_streamfunction(zero, vorticity, b, t, tc, DT)[used] / std_b)
                 for t in (-1.0, 0.0, DT)]
        return [first] + steps

    drawn = jax.vmap(draws)(jnp.arange(200))
    for a, _ in drawn:
        for _, b in drawn:
            a, b = np.asarray(a).ravel(), np.asarray(b).ravel()
            correlation = np.sum(a * b.conj()).real / np.sqrt(
                np.sum(np.abs(a) ** 2) * np.sum(np.abs(b) ** 2))
            assert abs(correlation) < 0.05
    # in the model, at the start and after reseed
    model = _build((SPPT(seed=4), VorticityNoise(seed=4)))
    for carry in (model.carry, model.reseed(model.carry, 7)):
        noise = carry["stochastic"]
        assert not np.array_equal(noise["sppt"]["key"], noise["vorticity_noise"]["key"])


@pytest.mark.parametrize("noises", [
    lambda seed: VorticityNoise(seed=seed),
    lambda seed: (SPPT(seed=seed), VorticityNoise(seed=seed)),
], ids=["alone", "with SPPT"])
def test_restart_and_chunks_are_bit_for_bit(noises):
    start = datetime(2000, 1, 1, 9, 0)
    whole = _run(_build(noises(3), start), 8)
    # after 3 steps, between two radiation steps
    first = _run(_build(noises(3), start), 3)
    checkpoint = pickle.loads(pickle.dumps(first.checkpoint()))
    chunks = _run(first, 5)
    # another seed: the key comes from the checkpoint, not from the model
    restarted = _build(noises(99), start)
    restarted.restore(checkpoint)
    _run(restarted, 5)
    assert _differ(whole, _run(_build(None, start), 8))
    for other in (chunks, restarted):
        assert other.time == whole.time and other.step_index == whole.step_index == 8
        _assert_same_state(whole, other)
        for a, b in zip(jax.tree_util.tree_leaves(whole.carry),
                        jax.tree_util.tree_leaves(other.carry), strict=True):
            assert_array_equal(np.asarray(a), np.asarray(b))
    for name, value in whole.state.items():
        assert np.all(np.isfinite(np.asarray(value))), name


def test_reseeded_member_parts_at_its_first_step():
    model = _build((SPPT(seed=1), VorticityNoise(seed=1)))
    carry = model.reseed(model.carry, 2)
    old, new = model.carry["stochastic"], carry["stochastic"]
    for noise, pattern in (("sppt", "pattern"), ("vorticity_noise", "streamfunction")):
        assert_array_equal(old[noise][pattern], new[noise][pattern])
        assert not np.array_equal(old[noise]["key"], new[noise]["key"])
        assert_array_equal(model.reseed(carry, 1)["stochastic"][noise]["key"],
                           old[noise]["key"])
    # each noise by itself parts the two
    f = model.run_function(1, outputs=["eastward_wind"])
    a, _, _ = f(model.state, model.params, model.carry)
    for noise in old:
        one = {**model.carry, "stochastic": {**old, noise: new[noise]}}
        b, _, _ = f(model.state, model.params, one)
        assert not np.array_equal(a["eastward_wind"], b["eastward_wind"])


def test_members_match_single_runs():
    model = _gcm((SPPT(), VorticityNoise()))
    carries = [model.reseed(model.initial_carry(), 10 + i) for i in range(3)]
    f = model.ensemble_run_function(6, _plan())
    states, out, emitted = f(_stack([model.state] * 3), model.params, _stack_carries(carries))
    assert int(out.pop("step_index")) == 6
    for i in range(3):
        state, carry, single = _alone(model, _plan(), 6, model.state, carries[i])
        carry.pop("step_index")
        _assert_close(_member(states, i), state)
        _assert_close(_member(out, i), carry)
        _assert_close(_member(emitted, i), single)
    winds = np.asarray(states["eastward_wind"])
    assert not np.allclose(winds[0], winds[1]) and not np.allclose(winds[1], winds[2])


def test_zero_rate_changes_nothing():
    zero = VorticityNoise(energy_input_rate=0.0)
    for without, with_zero in ((None, zero), (SPPT(seed=1), (SPPT(seed=1), zero))):
        plain, noisy = _run(_build(without), 4), _run(_build(with_zero), 4)
        _assert_same_state(plain, noisy, names=plain.state)
        assert_array_equal(np.asarray(noisy.state[KINETIC_ENERGY_TENDENCY]), 0.0)


def test_energy_diagnostic_matches_the_change_of_the_added_wind(monkeypatch):
    """The diagnostic is the change of the columns' kinetic energy when the step's noise is
    added to the wind at its start; and the noise is added after SPPT, unmultiplied."""
    seen = {}

    def sppt(*args, **kwargs):
        seen["after_sppt"], diagnostics = sppt_jax.perturb_tendencies(*args, **kwargs)
        return seen["after_sppt"], diagnostics

    def noise(tendencies, *args, **kwargs):
        seen["before"] = tendencies
        return add_wind_tendency(tendencies, *args, **kwargs)

    gfs_step = gcm_jax.gfs_step

    def dynamics(spec, grid, tendencies, setup):
        seen["given"] = tendencies
        return gfs_step(spec, grid, tendencies, setup)

    monkeypatch.setattr(gcm_jax, "perturb_tendencies", sppt)
    monkeypatch.setattr(gcm_jax, "add_wind_tendency", noise)
    monkeypatch.setattr(gcm_jax, "gfs_step", dynamics)
    # tapers unlike SPPT's, which are the defaults
    config = VorticityNoise(seed=5, surface_taper=(0.8, 0.6), stratosphere_taper=(0.1, 0.4))
    model = _run(_build((config, SPPT(seed=5))), 2)
    before = dict(model.state)
    with jax.disable_jit():
        after, carry = model._step(model.state, model.params, model.carry)
    assert seen["before"] is seen["after_sppt"]

    pressure = np.asarray(before["air_pressure_on_interface_levels"])
    with planet_context("earth"):
        gravity = float(sympl.get_constant("gravitational_acceleration", "m s^-2"))
    mass = (pressure[:-1] - pressure[1:]) / gravity
    dt, gain, added = 1800.0, 0.0, {}
    for name in ("eastward_wind", "northward_wind"):
        wind = np.asarray(before[name])
        added[name] = np.asarray(seen["given"][name]) - np.asarray(seen["before"][name])
        gain = gain + np.sum(((wind + dt * added[name]) ** 2 - wind ** 2) / 2 * mass, axis=0) / dt
    assert np.max(np.abs(gain)) > 0
    assert_allclose(np.asarray(after[KINETIC_ENERGY_TENDENCY]), gain, rtol=0,
                    atol=1e-11 * np.max(np.abs(gain)))
    # the pattern of the end of the step, at each level times this noise's own taper (which the
    # model takes at a surface pressure of 1000 hPa)
    psi = carry["stochastic"]["vorticity_noise"]["streamfunction"]
    u, v = wind_tendency(psi, model._gfs_setup.trans_config)
    p_over_ps = np.mean(before["air_pressure"], axis=(1, 2)) / np.mean(
        before["surface_air_pressure"])
    own, sppts = (np.asarray(vertical_taper(c, p_over_ps)) for c in (config, SPPT()))
    assert np.max(np.abs(own - sppts)) > 0.5
    for name, wind in (("eastward_wind", u), ("northward_wind", v)):
        wind = np.asarray(wind)
        factor = np.sum(added[name] * wind, axis=(1, 2)) / np.sum(wind ** 2)
        assert_allclose(factor, own, atol=0.02, err_msg=name)
        assert_allclose(added[name], factor[:, None, None] * wind, rtol=0,
                        atol=1e-12 * np.max(np.abs(wind)), err_msg=name)


def test_wrong_checkpoint_is_refused_by_name():
    cases = {
        "none": None, "sppt": SPPT(), "vorticity": VorticityNoise(),
        "both": (SPPT(), VorticityNoise()), "stronger": VorticityNoise(energy_input_rate=2e-5),
        "seed": VorticityNoise(seed=8)}
    models = {name: _build(stochastic) for name, stochastic in cases.items()}
    saved = {name: model.checkpoint() for name, model in models.items()}
    for written, read, message in (
            ("none", "vorticity", "without stochastic=VorticityNoise"),
            ("vorticity", "none", "with stochastic=VorticityNoise"),
            ("both", "sppt", "with stochastic=VorticityNoise"),
            ("both", "vorticity", "with stochastic=SPPT"),
            ("sppt", "both", "without stochastic=VorticityNoise"),
            ("sppt", "vorticity", "with stochastic=SPPT"),
            ("vorticity", "stronger", "VorticityNoise: energy_input_rate=1e-05 .* 2e-05")):
        with pytest.raises(ValueError, match=message):
            models[read].restore(saved[written])
    models["seed"].restore(saved["vorticity"])
    models["both"].restore(saved["both"])
