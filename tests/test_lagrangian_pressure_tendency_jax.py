import numpy as np
import pytest

from climt import LagrangianPressureTendency

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)
jax.config.update("jax_platform_name", "cpu")

import jax.numpy as jnp  # noqa: E402

NAME = "lagrangian_tendency_of_air_pressure"


def _state(ny, nx, nlev=10, seed=0):
    """array_call state on a Gaussian grid, with random winds and surface pressure."""
    rng = np.random.default_rng(seed)
    lat_1d = np.rad2deg(np.arcsin(np.polynomial.legendre.leggauss(ny)[0]))
    lon, lat = np.meshgrid(np.arange(nx) * 360.0 / nx, lat_1d)
    ncol = ny * nx
    ps = 1.0e5 + rng.normal(0.0, 1.0e3, ncol)
    sigma = np.linspace(1.0, 0.001, nlev + 1)
    p_int = sigma[:, None] * ps
    return {
        "eastward_wind": rng.normal(0.0, 10.0, (nlev, ncol)),
        "northward_wind": rng.normal(0.0, 10.0, (nlev, ncol)),
        "air_pressure": 0.5 * (p_int[1:] + p_int[:-1]),
        "air_pressure_on_interface_levels": p_int,
        "latitude": lat.ravel(),
        "longitude": lon.ravel(),
    }


def _both(ny, nx):
    component = LagrangianPressureTendency(ny=ny, nx=nx)
    state = _state(ny, nx)
    jax_state = {name: jnp.asarray(value) for name, value in state.items()}
    return component.array_call(state)[NAME], component.array_call(jax_state)[NAME]


def test_omega_has_a_jax_kernel():
    assert LagrangianPressureTendency.has_jax_kernel


def test_omega_jax_matches_numpy():
    reference, result = _both(ny=48, nx=95)
    assert isinstance(result, jax.Array)
    assert np.any(reference != 0.0)
    np.testing.assert_allclose(np.asarray(result), reference, rtol=1e-10, atol=0.0)


def test_omega_single_column_is_zero():
    reference, result = _both(ny=1, nx=1)
    assert isinstance(result, jax.Array)
    np.testing.assert_array_equal(reference, 0.0)
    np.testing.assert_array_equal(np.asarray(result), 0.0)
