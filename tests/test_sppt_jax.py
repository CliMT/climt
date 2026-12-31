"""The random pattern of ``climt.SPPT``: amplitude, memory, keys and taper."""
from datetime import timedelta

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

import climt
from climt import SPPT


def test_settings_are_checked():
    for bad in (dict(standard_deviation=-1), dict(correlation_length_m=0),
                dict(decorrelation_time=timedelta(0)), dict(standard_deviation=float("nan")),
                dict(surface_taper=(0.85, 0.95)), dict(stratosphere_taper=(0.10, 0.05)),
                dict(seed=-1)):
        with pytest.raises(ValueError):
            SPPT(**bad)


def test_settings_are_exported_and_frozen():
    assert climt.SPPT is SPPT
    with pytest.raises(AttributeError):
        SPPT().seed = 3


jax = pytest.importorskip("jax")
pytest.importorskip("gfs_dynamical_core.jax.pure_step")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
from gfs_dynamical_core.jax.transforms import TransformConfig, prebuild_kernels  # noqa: E402

from climt._core.sppt_jax import (  # noqa: E402
    forcing_std, initial_pattern, next_pattern, pattern_on_grid, vertical_taper)

DT = 1800.0
RADIUS = 6.371e6


def _config(L):
    prebuild_kernels(L, "gl")    # not traceable, so before any jit or vmap
    return TransformConfig(L=L, sampling="gl", radius=RADIUS)


def _keys(n, seed=0):
    return jax.random.split(jax.random.PRNGKey(seed), n)


def _area_mean(grid, L):
    """Gauss-weighted area mean of ``grid`` (..., lat, lon)."""
    weights = np.polynomial.legendre.leggauss(L)[1] / 2.0
    return np.sum(np.mean(np.asarray(grid), axis=-1) * weights, axis=-1)


def _initial(config, tc, n):
    return jax.vmap(lambda key: initial_pattern(config, key, tc, DT))(_keys(n))


def _on_grid(patterns, tc):
    return jax.vmap(lambda r: pattern_on_grid(r, tc))(patterns)


@pytest.mark.jax
@pytest.mark.parametrize("L", [16, 32, 48])
def test_pattern_has_the_requested_standard_deviation(L):
    tc = _config(L)
    grid = _on_grid(_initial(SPPT(standard_deviation=0.5), tc, 200), tc)
    assert grid.shape == (200, L, 2 * L - 1)
    assert _area_mean(grid ** 2, L).mean() == pytest.approx(0.25, rel=0.03)


@pytest.mark.jax
@pytest.mark.parametrize("L", [16, 32])
def test_standard_deviation_is_the_same_at_every_latitude(L):
    # next to a pole a pattern has one value on all longitudes, so this takes many patterns
    tc = _config(L)
    std = jax.jit(jax.vmap(lambda key: pattern_on_grid(
        initial_pattern(SPPT(standard_deviation=0.5), key, tc, DT), tc)))
    squares = np.mean([np.mean(np.asarray(std(keys)) ** 2, axis=(0, 2))
                       for keys in _keys(4000).reshape(10, 400, 2)], axis=0)
    assert_allclose(np.sqrt(squares), 0.5, rtol=0.05)


@pytest.mark.jax
def test_forcing_is_zero_outside_the_truncation():
    tc = _config(16)
    std = np.asarray(forcing_std(SPPT(), tc, DT))
    assert std.shape == (16,)
    assert std[0] == 0.0 and np.all(std[tc.truncation + 1:] == 0.0)
    assert np.all(std[1:tc.truncation + 1] > 0.0)


@pytest.mark.jax
def test_stepping_keeps_variance_and_decorrelates():
    # 200 patterns, 12 steps of 30 min = 6 h, the decorrelation time
    tc, config = _config(32), SPPT(standard_deviation=0.5)
    first = _initial(config, tc, 200)

    @jax.jit
    def advance(patterns, seconds):
        return jax.vmap(lambda r, key: next_pattern(r, config, key, seconds, tc, DT))(
            patterns, _keys(200))

    last = first
    for step in range(12):
        last = advance(last, step * DT)
    a, b = np.asarray(_on_grid(first, tc)), np.asarray(_on_grid(last, tc))
    variance_before = _area_mean(a ** 2, 32).mean()
    variance_after = _area_mean(b ** 2, 32).mean()
    correlation_with_start = _area_mean(a * b, 32).mean() / np.sqrt(
        variance_before * variance_after)
    assert variance_after == pytest.approx(0.25, rel=0.05)
    assert correlation_with_start == pytest.approx(np.exp(-1), abs=0.05)


@pytest.mark.jax
def test_noise_depends_on_time_and_key_only():
    tc, cfg = _config(16), SPPT()
    key, other_key = _keys(2)
    p = initial_pattern(cfg, key, tc, DT)
    a = next_pattern(p, cfg, key, 7200.0, tc, DT)
    assert_array_equal(a, next_pattern(p, cfg, key, 7200.0, tc, DT))
    assert not np.array_equal(a, next_pattern(p, cfg, key, 9000.0, tc, DT))
    assert not np.array_equal(a, next_pattern(p, cfg, other_key, 7200.0, tc, DT))


@pytest.mark.jax
def test_times_before_2000_have_their_own_noise():
    # The model counts seconds from 2000-01-01, so earlier times are negative.
    tc, cfg = _config(16), SPPT()
    key = _keys(1)[0]
    p = initial_pattern(cfg, key, tc, DT)
    step = jax.jit(lambda seconds: next_pattern(p, cfg, key, seconds, tc, DT))
    patterns = [np.asarray(step(s)) for s in (-3 * DT, -DT, 0.0, DT)]
    for i, a in enumerate(patterns):
        for b in patterns[i + 1:]:
            assert not np.array_equal(a, b)
    # nor does the step that ends at 2000-01-01 (number -1) repeat the initial noise
    noise = patterns[1] - np.exp(-DT / 21600.0) * np.asarray(p)
    assert not np.allclose(noise, np.sqrt(1 - np.exp(-2 * DT / 21600.0)) * np.asarray(p))


@pytest.mark.jax
@pytest.mark.parametrize("minutes", [5, 20, 30, 60])
@pytest.mark.parametrize("offset", [0, 0.25, 0.5, 0.75])
def test_no_two_steps_share_their_noise(minutes, offset):
    """Whatever the clock's offset from whole steps, before and long after 2000, and with
    round-off in the clock."""
    tc, cfg, key = _config(16), SPPT(), _keys(1)[0]
    zero = jnp.zeros((16, 31), dtype=complex)
    dt = 60.0 * minutes
    noise = jax.jit(jax.vmap(lambda t: next_pattern(zero, cfg, key, t, tc, dt)[1:4, 15:18]))
    round_off = np.random.default_rng(0).uniform(-1e-6, 1e-6, 400)
    for years in (-150, 0, 300):
        start = np.round(years * 365.25) * 86400.0 - 200 * dt + offset * dt
        times = start + dt * np.arange(400)
        for clock in (times, times + round_off):
            drawn = np.asarray(noise(jnp.asarray(clock))).reshape(400, -1)
            assert len(np.unique(drawn, axis=0)) == 400


@pytest.mark.jax
def test_taper():
    assert_allclose(vertical_taper(SPPT(), [1.0, 0.95, 0.85, 0.5, 0.1, 0.05, 0.01]),
                    [0, 0, 1, 1, 1, 0, 0], atol=1e-12)
    assert_allclose(vertical_taper(SPPT(), jnp.array([0.90, 0.075])), [0.5, 0.5], atol=1e-12)
