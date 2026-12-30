import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

from climt._core.tridiagonal import solve_tridiagonal_batched  # noqa: E402
from climt._core.tridiagonal_jax import solve_tridiagonal_jax  # noqa: E402
from tests.jax_cases import directional_fd_check  # noqa: E402


def _random_diagonally_dominant(batch_shape, n, seed=0):
    rng = np.random.default_rng(seed)
    diag = 4.0 + rng.random((*batch_shape, n))
    lower = rng.uniform(-1.0, 1.0, size=(*batch_shape, max(n - 1, 0)))
    upper = rng.uniform(-1.0, 1.0, size=(*batch_shape, max(n - 1, 0)))
    rhs = rng.standard_normal((*batch_shape, n))
    return lower, diag, upper, rhs


def test_matches_batched_numpy():
    lower, diag, upper, rhs = _random_diagonally_dominant((3, 4), 20, seed=0)
    expected = solve_tridiagonal_batched(lower, diag, upper, rhs)
    actual = solve_tridiagonal_jax(
        jnp.asarray(lower), jnp.asarray(diag), jnp.asarray(upper), jnp.asarray(rhs)
    )
    np.testing.assert_allclose(np.asarray(actual), expected, rtol=1e-12)


def test_single_unknown():
    lower, diag, upper, rhs = _random_diagonally_dominant((3, 4), 1, seed=1)
    actual = solve_tridiagonal_jax(
        jnp.asarray(lower), jnp.asarray(diag), jnp.asarray(upper), jnp.asarray(rhs)
    )
    expected = rhs / diag
    np.testing.assert_allclose(np.asarray(actual), expected, rtol=1e-14)


def test_jit_matches_eager():
    lower, diag, upper, rhs = _random_diagonally_dominant((3, 4), 20, seed=2)
    args = tuple(jnp.asarray(a) for a in (lower, diag, upper, rhs))
    eager = solve_tridiagonal_jax(*args)
    jitted = jax.jit(solve_tridiagonal_jax)(*args)
    np.testing.assert_allclose(np.asarray(jitted), np.asarray(eager), rtol=1e-14, atol=1e-14)


def test_gradient_matches_finite_difference():
    lower, diag, upper, rhs = _random_diagonally_dominant((3, 4), 20, seed=3)
    l_j, d_j, u_j, r_j = (jnp.asarray(a) for a in (lower, diag, upper, rhs))

    directional_fd_check(
        lambda r: jnp.sum(solve_tridiagonal_jax(l_j, d_j, u_j, r) ** 2),
        r_j,
        h=1e-6,
        seed=0,
    )
    directional_fd_check(
        lambda d: jnp.sum(solve_tridiagonal_jax(l_j, d, u_j, r_j) ** 2),
        d_j,
        h=1e-6,
        seed=1,
    )
