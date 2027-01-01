"""The cloud physics under JAX: the same numbers as NumPy, and gradients."""
import numpy as np
import pytest

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

from climt._core.cloud_physics import condensing_mass, rain_rates, saturating_mass  # noqa: E402
from climt._core.jax_support import JaxPrecisionError  # noqa: E402
from tests.test_cloud_physics import (  # noqa: E402
    AIR, both, budget_of, constants_of, curve, layers, planets, rain_of as rain)

rain_of = rain          # the fixture, under its name


@planets
@both
def test_condensing_mass_as_with_numpy(profile, fixed_pressure):
    c, layer = layers(profile)
    want = condensing_mass(*layer, fixed_pressure, c)
    got = jax.jit(lambda *a: condensing_mass(*a, fixed_pressure, c))(*map(jnp.asarray, layer))
    np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-13 * layer[0].min())


@planets
@both
def test_gradient_of_condensing_mass(profile, fixed_pressure):
    """By vapour, cloud and temperature, against centred differences, where cloud is left and where it is gone."""
    c, layer = layers(profile, n=30)
    for i in (1, 2, 4):
        def total(a):
            return condensing_mass(*layer[:i], a, *layer[i + 1:], fixed_pressure, c)

        slope = jax.grad(lambda a: total(a).sum())(jnp.asarray(layer[i]))
        h = 1e-5 * max(layer[i].max(), 1e-3)
        centred = (total(layer[i] + h) - total(layer[i] - h)) / (2 * h)
        x = total(layer[i])
        smooth = np.abs(x + np.maximum(layer[2], 0)) > 20 * h * (1 + np.abs(centred))      # not at the kink
        gone = x == -layer[2]
        ok = smooth | (gone & (np.abs(total(layer[i] + h) - x) <= h * 1.01))
        assert ok.sum() > 15
        np.testing.assert_allclose(np.asarray(slope)[ok], centred[ok], rtol=1e-6, atol=1e-6 * np.abs(centred).max())


@planets
def test_saturating_mass_as_with_numpy(profile):
    """The numbers, and the slopes by vapour and temperature against centred differences."""
    c, (_, layer) = budget_of(profile)[0], layers(profile, n=200)
    want = saturating_mass(*layer, True, c)
    got = jax.jit(lambda *a: saturating_mass(*a, True, c))(*map(jnp.asarray, layer))
    np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-13 * layer[0].min())
    for i in (1, 4):
        def total(a):
            return saturating_mass(*layer[:i], a, *layer[i + 1:], True, c)

        h = 1e-5 * layer[i].max()
        slope = np.asarray(jax.grad(lambda a: total(a).sum())(jnp.asarray(layer[i])))
        below, above = total(layer[i] - h), total(layer[i] + h)
        ok = (below > 0) & (above > 0)
        assert np.all(np.isfinite(slope)) and ok.sum() > 50
        np.testing.assert_allclose(slope[ok], ((above - below) / (2 * h))[ok], rtol=1e-6)
    assert np.all(np.isfinite(jax.grad(lambda *a: saturating_mass(500., *a, 8e4, 600., True, c), argnums=(0, 1, 2, 3))(
        0., 0., 0., 280. if profile == "earth" else 90.)))


@both
def test_gradient_without_water_is_finite(fixed_pressure):
    c = constants_of("earth")
    slopes = jax.grad(lambda *a: condensing_mass(500., *a, 8e4, 600., fixed_pressure, c), argnums=(0, 1, 2, 3))(
        0., 0., 0., 280.)
    assert np.all(np.isfinite(slopes))


def test_single_precision_is_refused():
    c = constants_of("earth")
    with pytest.raises(JaxPrecisionError):
        condensing_mass(jnp.float32(500.), 1., 0., 0., 280., 8e4, 600., False, c)


@planets
def test_rain_rates_as_with_numpy(rain_of, profile):
    c, r = constants_of(profile), rain_of(profile)
    p, T = map(np.array, zip(*AIR[profile]))
    rng = np.random.default_rng(3)
    full = curve(T, c)[0] / (c.r_vap * T)
    args = (rng.uniform(0, 1.2, 4) * full, np.array([0., 1e-4, 2e-3, 5e-3]), np.array([1e-3, 0., 1e-5, 4e-3]), T, p,
            p / (c.r_dry * T))
    for want, got in zip(rain_rates(*args, c, r), jax.jit(lambda *a: rain_rates(*a, c, r))(*map(jnp.asarray, args))):
        np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-25)


@pytest.mark.parametrize("which", (0, 1, 2))
def test_gradients_of_rain_rates(rain_of, which):
    """By vapour, cloud, rain and temperature: against centred differences with water, finite without."""
    c, r = constants_of("earth"), rain_of("earth")

    def one(vapour, cloud, rain, T):
        return rain_rates(vapour, cloud, rain, T, 9e4, 1.1, c, r)[which]

    at = np.array([3e-3, 2e-3, 1e-3, 285.])
    slopes = jax.grad(one, argnums=(0, 1, 2, 3))(*map(float, at))
    for i, slope in enumerate(slopes):
        h = np.zeros(4)
        h[i] = 1e-5 * at[i]
        centred = (one(*(at + h)) - one(*(at - h))) / (2 * h[i])
        np.testing.assert_allclose(slope, centred, rtol=1e-6, atol=1e-12)
    assert np.all(np.isfinite(jax.grad(one, argnums=(0, 1, 2, 3))(0., 0., 0., 285.)))
