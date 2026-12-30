# tests/test_cork_h2o_interpolation.py
"""k is interpolated geometrically (log-k) along the H2O mole-fraction axis.

The X weight is f = (ln X - ln X0)/(ln X1 - ln X0). Blending k linearly with a
log-X weight over decade-spaced nodes overestimates any convex power law
between nodes (k ~ X by ~1.8x and k ~ X^2 by ~8x at X = 0.0166). The rule is
k = exp((1-f) ln k0 + f ln k1), with k0, k1 the (T, log p) bilinear values at
the two X nodes, and the linear blend when k0 <= 0 or k1 <= 0. All three
lookups (numpy ``interpolate_k``, the numba 7-D kernel and JAX
``compute_tau_jax``) must follow it.
"""
import os

import numpy as np
import pytest

X_NODES = np.array([1e-7, 1e-5, 1e-3, 1e-2, 1e-1])
T_NODES = np.linspace(150.0, 350.0, 6)
LOGP_NODES = np.linspace(np.log(1e1), np.log(1e6), 7)
C_NODES = np.array([1e-4, 1e-2])
X_HAB1_SFC = 0.0166


def _tp_factor(T, logp):
    # Linear in T and log p, so the (T, log p) bilinear step is exact.
    return 1.0 + 0.004 * (T - 150.0) + 0.05 * (logp - np.log(1e1))


def _power_law_table6(alpha, nband=2, ngpt=3):
    """6-D table k[0, b, g, T, P, X] = s_bg * F(T, log p) * X^alpha."""
    Tg, Pg, Xg = np.meshgrid(T_NODES, LOGP_NODES, X_NODES, indexing="ij")
    base = _tp_factor(Tg, Pg) * Xg ** alpha
    scale = np.arange(1, nband * ngpt + 1, dtype=float).reshape(nband, ngpt)
    k = scale[None, :, :, None, None, None] * base[None, None, None]
    return {
        "k_coefficients": k,
        "temperature_grid": T_NODES.copy(),
        "pressure_grid_log": LOGP_NODES.copy(),
        "h2o_vmr_grid": X_NODES.copy(),
    }, scale


def _with_co2_axis(table6):
    """Same table with a degenerate CO2 axis (two identical nodes), so the
    7-D numba and JAX paths can be compared with the 6-D numpy lookup."""
    k6 = np.asarray(table6["k_coefficients"], dtype=np.float64)
    k7 = np.ascontiguousarray(
        np.repeat(k6[..., None], C_NODES.size, axis=-1))
    out = dict(table6)
    out["k_coefficients"] = k7
    out["co2_vmr_grid"] = C_NODES.copy()
    out["overlap_method"] = np.asarray("additive")
    return out


def _numpy_k(table6, T, p, x):
    from climt._components.cork.optics.correlated_k import interpolate_k
    return interpolate_k(table6, T, p, h2o_vmr=x)  # (ngas, nband, ngpt, ncol)


def _numba_k(table6, T, p, x):
    """k from the 7-D numba kernel: tau with unit gas amount, one level."""
    from climt._components.cork.optics.correlated_k import (
        compute_ck_optical_depth)
    t7 = _with_co2_axis(table6)
    ncol = T.size
    gas = np.ones((1, 1, ncol))
    co2 = np.full((1, ncol), 1e-3)
    tau = compute_ck_optical_depth(
        t7, T[None, :], p[None, :], gas, h2o_vmr=x[None, :], co2_vmr=co2)
    return tau[:, :, 0, :]  # (nband, ngpt, ncol)


def _jax_setup():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_platform_name", "cpu")
    import jax.numpy as jnp
    from climt._components.cork.optics.correlated_k_jax import compute_tau_jax
    return jax, jnp, compute_tau_jax


def _jax_args(table6, T, p, x):
    _, jnp, _ = _jax_setup()
    t7 = _with_co2_axis(table6)
    x_grid = np.asarray(t7["h2o_vmr_grid"], dtype=np.float64)
    ncol = T.size
    log_x = np.log(np.maximum(
        np.clip(x, x_grid[0], x_grid[-1]), 1e-30))[None, :]
    nband = t7["k_coefficients"].shape[1]
    return dict(
        T=jnp.asarray(T[None, :]),
        log_p=jnp.asarray(np.log(np.maximum(p, 1.0))[None, :]),
        log_x=jnp.asarray(log_x),
        log_c=jnp.asarray(np.full((1, ncol), np.log(1e-3))),
        gas_amounts=jnp.ones((1, 1, ncol)),
        k=jnp.asarray(t7["k_coefficients"], dtype=jnp.float64),
        T_grid=jnp.asarray(t7["temperature_grid"], dtype=jnp.float64),
        p_grid_log=jnp.asarray(t7["pressure_grid_log"], dtype=jnp.float64),
        log_x_grid=jnp.log(jnp.asarray(x_grid)),
        log_c_grid=jnp.log(jnp.asarray(t7["co2_vmr_grid"], dtype=jnp.float64)),
        has_cont=False,
        log_cont=jnp.zeros((nband, 1, 1, 1)),
        co2_logk=True,
    )


def _jax_k(table6, T, p, x):
    _, _, compute_tau_jax = _jax_setup()
    tau = compute_tau_jax(**_jax_args(table6, T, p, x))
    return np.asarray(tau)[:, :, 0, :]  # (nband, ngpt, ncol)


def _columns():
    """Interior (T, p) points, all at the Hab1 surface mole fraction."""
    T = np.array([288.0, 251.3, 199.7])
    p = np.array([1.0e5, 3.7e4, 2.2e3])
    x = np.full(3, X_HAB1_SFC)
    return T, p, x


# ---------------------------------------------------------------------------
# (a) exact for a power law in X
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("alpha", [1.0, 2.0])
def test_numpy_power_law_exact(alpha):
    table, scale = _power_law_table6(alpha)
    T, p, x = _columns()
    expected = (scale[:, :, None] * _tp_factor(T, np.log(p))[None, None, :]
                * x[None, None, :] ** alpha)
    got = _numpy_k(table, T, p, x)[0]
    np.testing.assert_allclose(got, expected, rtol=1e-10, atol=0.0)


@pytest.mark.parametrize("alpha", [1.0, 2.0])
def test_numba_power_law_exact(alpha):
    table, scale = _power_law_table6(alpha)
    T, p, x = _columns()
    expected = (scale[:, :, None] * _tp_factor(T, np.log(p))[None, None, :]
                * x[None, None, :] ** alpha)
    np.testing.assert_allclose(_numba_k(table, T, p, x), expected,
                               rtol=1e-10, atol=0.0)


@pytest.mark.jax
@pytest.mark.parametrize("alpha", [1.0, 2.0])
def test_jax_power_law_exact(alpha):
    table, scale = _power_law_table6(alpha)
    T, p, x = _columns()
    expected = (scale[:, :, None] * _tp_factor(T, np.log(p))[None, None, :]
                * x[None, None, :] ** alpha)
    np.testing.assert_allclose(_jax_k(table, T, p, x), expected,
                               rtol=1e-10, atol=0.0)


# ---------------------------------------------------------------------------
# (b) a zero node falls back to the linear blend
# ---------------------------------------------------------------------------

def _zero_node_table():
    """g-point 1: k = 0 at the X = 0.1 node (lines absent); g-point 2: k = 0
    at both bracketing nodes. g-point 0 is the ordinary power law."""
    table, _ = _power_law_table6(1.0, nband=1, ngpt=3)
    k = table["k_coefficients"]
    k[0, 0, 1, :, :, 4] = 0.0
    k[0, 0, 2, :, :, 3:] = 0.0
    return table


def _zero_node_expected(T, p, x):
    F = _tp_factor(T, np.log(p))
    f = (np.log(x) - np.log(1e-2)) / (np.log(1e-1) - np.log(1e-2))
    g0 = 1.0 * F * x
    g1 = 2.0 * F * 1e-2 * (1.0 - f)  # linear blend toward 0
    g2 = np.zeros_like(F)
    return np.stack([g0, g1, g2])[None]  # (nband=1, ngpt=3, ncol)


def test_numpy_zero_node_linear_fallback():
    table = _zero_node_table()
    T, p, x = _columns()
    got = _numpy_k(table, T, p, x)[0]
    assert np.all(np.isfinite(got))
    np.testing.assert_allclose(got, _zero_node_expected(T, p, x),
                               rtol=1e-12, atol=0.0)


def test_numba_zero_node_linear_fallback():
    table = _zero_node_table()
    T, p, x = _columns()
    got = _numba_k(table, T, p, x)
    assert np.all(np.isfinite(got))
    # The CO2 step floors k at 1e-40 before its log-blend, so a k that is
    # exactly 0 comes back as 1e-40.
    np.testing.assert_allclose(got, _zero_node_expected(T, p, x),
                               rtol=1e-12, atol=1e-39)


@pytest.mark.jax
def test_jax_zero_node_linear_fallback_and_finite_grad():
    jax, jnp, compute_tau_jax = _jax_setup()
    table = _zero_node_table()
    T, p, x = _columns()
    got = _jax_k(table, T, p, x)
    assert np.all(np.isfinite(got))
    np.testing.assert_allclose(got, _zero_node_expected(T, p, x),
                               rtol=1e-12, atol=1e-39)

    args = _jax_args(table, T, p, x)
    static = {key: args[key] for key in args if key not in ("T", "log_x")}

    def scalar(Tj, lx):
        return jnp.sum(compute_tau_jax(T=Tj, log_x=lx, **static))

    gT, gX = jax.grad(scalar, argnums=(0, 1))(args["T"], args["log_x"])
    assert np.all(np.isfinite(np.asarray(gT)))
    assert np.all(np.isfinite(np.asarray(gX)))


# ---------------------------------------------------------------------------
# (c) at an X node the result is the old (T, log p) bilinear value
# ---------------------------------------------------------------------------

def _random_table6(seed=3):
    rng = np.random.RandomState(seed)
    k = rng.uniform(1e-6, 1e-2, size=(1, 2, 3, T_NODES.size,
                                      LOGP_NODES.size, X_NODES.size))
    return {
        "k_coefficients": k,
        "temperature_grid": T_NODES.copy(),
        "pressure_grid_log": LOGP_NODES.copy(),
        "h2o_vmr_grid": X_NODES.copy(),
    }


def _bilinear_at_node(table, T, p, ix):
    k = table["k_coefficients"][0]  # (nband, ngpt, nT, nP, nX)
    out = np.empty(k.shape[:2] + (T.size,))
    for c in range(T.size):
        iT = np.searchsorted(T_NODES, T[c]) - 1
        fT = (T[c] - T_NODES[iT]) / (T_NODES[iT + 1] - T_NODES[iT])
        lp = np.log(p[c])
        iP = np.searchsorted(LOGP_NODES, lp) - 1
        fP = (lp - LOGP_NODES[iP]) / (LOGP_NODES[iP + 1] - LOGP_NODES[iP])
        b = k[:, :, :, :, ix]
        out[:, :, c] = (b[:, :, iT, iP] * (1 - fT) * (1 - fP)
                        + b[:, :, iT + 1, iP] * fT * (1 - fP)
                        + b[:, :, iT, iP + 1] * (1 - fT) * fP
                        + b[:, :, iT + 1, iP + 1] * fT * fP)
    return out


@pytest.mark.parametrize("ix", [0, 2, 3, 4])
def test_exact_node_unchanged(ix):
    table = _random_table6()
    T, p, _ = _columns()
    x = np.full(T.size, X_NODES[ix])
    expected = _bilinear_at_node(table, T, p, ix)
    np.testing.assert_allclose(_numpy_k(table, T, p, x)[0], expected,
                               rtol=1e-13, atol=0.0)
    np.testing.assert_allclose(_numba_k(table, T, p, x), expected,
                               rtol=1e-13, atol=0.0)


# ---------------------------------------------------------------------------
# (d) numpy, numba and JAX agree on a real table for a moist column
# ---------------------------------------------------------------------------

HAB1_G2 = os.path.join(
    os.path.dirname(__file__), "..", "climt", "_data", "cork",
    "correlated_k", "trappist1e_hab1_lw_g2.nc")


def _moist_column(n=40):
    p = np.geomspace(1.0e5, 1.0e2, n)
    T = np.linspace(288.0, 190.0, n)
    x = np.geomspace(X_HAB1_SFC, 1e-6, n)
    return T, p, x


def _hab1_table():
    pytest.importorskip("scipy")
    from climt._components.cork.optics.correlated_k import load_k_table
    table = load_k_table(HAB1_G2)
    assert table["k_coefficients"].ndim == 6
    return table


def test_hab1_numba_matches_numpy():
    table = _hab1_table()
    T, p, x = _moist_column()
    np.testing.assert_allclose(_numba_k(table, T, p, x),
                               _numpy_k(table, T, p, x)[0],
                               rtol=1e-12, atol=0.0)


@pytest.mark.jax
def test_hab1_jax_matches_numpy():
    table = _hab1_table()
    T, p, x = _moist_column()
    np.testing.assert_allclose(_jax_k(table, T, p, x),
                               _numpy_k(table, T, p, x)[0],
                               rtol=1e-12, atol=0.0)
