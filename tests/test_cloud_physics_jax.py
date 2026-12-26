"""The cloud physics under JAX: the same numbers as NumPy, and gradients."""
import numpy as np
import pytest

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

from climt._core.cloud_physics import condensing_mass  # noqa: E402
from climt._core.jax_support import JaxPrecisionError  # noqa: E402
from tests.test_cloud_physics import both, constants_of, layers, planets  # noqa: E402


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
