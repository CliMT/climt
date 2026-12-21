import numpy as np
import pytest

from climt._components.simple_boundary_layer.component import (
    _diffuse_profile,
    _diffuse_profile_with_response,
)


def _sample_column(nlev=10):
    p_int = np.linspace(100000.0, 10000.0, nlev + 1)
    p = 0.5 * (p_int[:-1] + p_int[1:])
    profile = np.linspace(290.0, 220.0, nlev)
    if nlev > 1:
        t_int = 0.5 * (profile[:-1] + profile[1:])
        rho = p_int[1:-1] / (287.05 * t_int)
        diff = np.linspace(25.0, 0.0, nlev - 1)
    else:
        rho = np.empty(0, dtype=np.float64)
        diff = np.empty(0, dtype=np.float64)
    return profile, p, p_int, rho, diff, 1800.0, 9.80665


@pytest.mark.parametrize("nlev", [1, 10])
def test_response_matches_finite_difference(nlev):
    profile, p, p_int, rho, diff, dt, g = _sample_column(nlev)
    surface_exchange = 0.5
    Ts = 292.0
    eps = 1e-3

    _, response = _diffuse_profile_with_response(
        profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_exchange * Ts
    )
    plus, _ = _diffuse_profile_with_response(
        profile,
        p,
        p_int,
        rho,
        diff,
        dt,
        g,
        surface_exchange,
        surface_exchange * (Ts + eps),
    )
    minus, _ = _diffuse_profile_with_response(
        profile,
        p,
        p_int,
        rho,
        diff,
        dt,
        g,
        surface_exchange,
        surface_exchange * (Ts - eps),
    )

    np.testing.assert_allclose(
        plus[0] - minus[0], response * 2.0 * eps, rtol=1e-9, atol=0.0
    )


@pytest.mark.parametrize("diff_scale", [0.0, 1.0, 1e3])
def test_response_bounds(diff_scale):
    profile, p, p_int, rho, diff, dt, g = _sample_column(10)
    diff = diff * diff_scale
    Ts = 292.0

    exchanges = (0.0, 1e-12, 1e-8, 1e-4, 1e-2, 0.1, 1.0, 10.0, 1e3, 1e6)
    responses = []
    for beta in exchanges:
        _, resp = _diffuse_profile_with_response(
            profile, p, p_int, rho, diff, dt, g, beta, beta * Ts
        )
        assert 0.0 <= resp < 1.0
        assert resp <= beta
        responses.append(resp)

    assert responses[0] == 0.0
    assert np.all(np.diff(responses) > 0.0)
    assert responses[1] < 1e-11


@pytest.mark.parametrize("nlev", [1, 10])
def test_new_profile_matches_diffuse_profile(nlev):
    profile, p, p_int, rho, diff, dt, g = _sample_column(nlev)
    surface_exchange = 0.5
    surface_source = surface_exchange * 292.0

    expected = _diffuse_profile(
        profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
    )
    actual, _ = _diffuse_profile_with_response(
        profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
    )

    assert np.array_equal(actual, expected)


@pytest.mark.jax
@pytest.mark.parametrize("nlev", [1, 10])
def test_response_matches_finite_difference_jax(nlev):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    from climt._components.stable_boundary_layer.kernels_jax import (
        diffuse_profile_jax,
        diffuse_profile_with_response_jax,
    )

    profile, p, p_int, rho, diff, dt, g = _sample_column(nlev)
    exchanges = np.array([0.0, 0.25, 2.0], dtype=np.float64)
    Ts = np.array([288.0, 292.0, 295.0], dtype=np.float64)
    eps = 1e-3

    ncol = exchanges.shape[0]
    prof_b = jnp.asarray(np.repeat(profile[:, None], ncol, axis=1))
    p_b = jnp.asarray(np.repeat(p[:, None], ncol, axis=1))
    p_int_b = jnp.asarray(np.repeat(p_int[:, None], ncol, axis=1))
    rho_b = jnp.asarray(np.repeat(rho[:, None], ncol, axis=1))
    diff_b = jnp.asarray(
        np.repeat(diff[:, None], ncol, axis=1) * np.array([1.0, 0.5, 4.0])[None, :]
    )
    beta_b = jnp.asarray(exchanges)
    Ts_b = jnp.asarray(Ts)

    base, response = diffuse_profile_with_response_jax(
        prof_b, p_b, p_int_b, rho_b, diff_b, dt, g, beta_b, beta_b * Ts_b
    )
    expected = diffuse_profile_jax(
        prof_b, p_b, p_int_b, rho_b, diff_b, dt, g, beta_b, beta_b * Ts_b
    )
    plus, _ = diffuse_profile_with_response_jax(
        prof_b, p_b, p_int_b, rho_b, diff_b, dt, g, beta_b, beta_b * (Ts_b + eps)
    )
    minus, _ = diffuse_profile_with_response_jax(
        prof_b, p_b, p_int_b, rho_b, diff_b, dt, g, beta_b, beta_b * (Ts_b - eps)
    )

    assert response.shape == (ncol,)
    assert np.array_equal(np.asarray(base), np.asarray(expected))
    np.testing.assert_allclose(
        np.asarray(plus[0] - minus[0]),
        np.asarray(response) * 2.0 * eps,
        rtol=1e-9,
        atol=0.0,
    )
    assert np.all((np.asarray(response) >= 0.0) & (np.asarray(response) < 1.0))
    assert np.asarray(response)[0] == 0.0


@pytest.mark.jax
@pytest.mark.parametrize("nlev", [1, 10])
def test_jax_matches_numpy_parity(nlev):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    from climt._components.stable_boundary_layer.kernels_jax import (
        diffuse_profile_with_response_jax,
    )

    profile, p, p_int, rho, diff, dt, g = _sample_column(nlev)
    exchanges = np.array([0.0, 1e-8, 0.25, 2.0, 1e3], dtype=np.float64)
    Ts = np.array([285.0, 288.0, 292.0, 295.0, 300.0], dtype=np.float64)
    diff_scales = np.array([0.0, 1.0, 0.5, 4.0, 20.0], dtype=np.float64)

    ncol = exchanges.shape[0]
    prof_np = np.repeat(profile[:, None], ncol, axis=1)
    p_np = np.repeat(p[:, None], ncol, axis=1)
    p_int_np = np.repeat(p_int[:, None], ncol, axis=1)
    rho_np = np.repeat(rho[:, None], ncol, axis=1)
    diff_np = np.repeat(diff[:, None], ncol, axis=1) * diff_scales[None, :]

    out_jx, resp_jx = diffuse_profile_with_response_jax(
        jnp.asarray(prof_np),
        jnp.asarray(p_np),
        jnp.asarray(p_int_np),
        jnp.asarray(rho_np),
        jnp.asarray(diff_np),
        dt,
        g,
        jnp.asarray(exchanges),
        jnp.asarray(exchanges * Ts),
    )

    for col in range(ncol):
        out_np, resp_np = _diffuse_profile_with_response(
            prof_np[:, col],
            p_np[:, col],
            p_int_np[:, col],
            rho_np[:, col],
            diff_np[:, col],
            dt,
            g,
            exchanges[col],
            exchanges[col] * Ts[col],
        )
        np.testing.assert_allclose(
            np.asarray(out_jx[:, col]), out_np, rtol=1e-12, atol=1e-12
        )
        np.testing.assert_allclose(
            np.asarray(resp_jx[col]), resp_np, rtol=1e-12, atol=1e-12
        )
