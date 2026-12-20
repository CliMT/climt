"""Differentiable JAX correlated-k optics (5-, 6- and 7-D additive paths).

Mirrors the NumPy/Numba oracles in ``correlated_k.py``. Integer bracket
indices are gathered from the static k-table; gradients flow through the
fractional interpolation weights, which are smooth functions of the
atmospheric state.
"""
import jax.numpy as jnp

FLOOR = 1e-40


def _bracket(grid, v):
    """Index + fraction for multilinear interpolation. Matches _ck_bracket."""
    n = grid.shape[0]
    idx = jnp.clip(jnp.searchsorted(grid, v) - 1, 0, n - 2)
    lo = grid[idx]
    frac = jnp.clip((v - lo) / (grid[idx + 1] - lo), 0.0, 1.0)
    return idx, frac


def _x_blend(x0, x1, fX):
    """Blend k between two H2O nodes: geometric (log-k), linear if k <= 0.

    Matches ``_ck_x_blend``. The log is taken of ``where(pos, x, 1)`` so the
    unselected branch stays finite and its gradient cannot leak NaN.
    """
    pos = (x0 > 0.0) & (x1 > 0.0)
    l0 = jnp.log(jnp.where(pos, x0, 1.0))
    l1 = jnp.log(jnp.where(pos, x1, 1.0))
    geo = jnp.exp(l0 * (1 - fX) + l1 * fX)
    lin = x0 * (1 - fX) + x1 * fX
    return jnp.where(pos, geo, lin)


def _tp5(k, iT, fT, iP, fP):
    """Bilinear (T, log p) interpolation, linear in k, for 5-D tables.
    Returns (ngas, nband, ngpt, nlev, ncol)."""
    def g(dT, dP):
        return k[:, :, :, iT + dT, iP + dP]
    return (g(0, 0) * (1 - fT) * (1 - fP) + g(1, 0) * fT * (1 - fP)
            + g(0, 1) * (1 - fT) * fP + g(1, 1) * fT * fP)


def _txx6(k, iT, fT, iP, fP, iX, fX):
    """(T, P) bilinear at the two X nodes, then log-k in log X between them,
    for 6-D tables. Returns (ngas, nband, ngpt, nlev, ncol)."""
    def g(dT, dP, dX):
        return k[:, :, :, iT + dT, iP + dP, iX + dX]
    x0 = (g(0, 0, 0) * (1 - fT) * (1 - fP) + g(1, 0, 0) * fT * (1 - fP)
          + g(0, 1, 0) * (1 - fT) * fP + g(1, 1, 0) * fT * fP)
    x1 = (g(0, 0, 1) * (1 - fT) * (1 - fP) + g(1, 0, 1) * fT * (1 - fP)
          + g(0, 1, 1) * (1 - fT) * fP + g(1, 1, 1) * fT * fP)
    return _x_blend(x0, x1, fX)


def _txx7(k, iT, fT, iP, fP, iX, fX, iC):
    """(T,P) bilinear at the two X nodes, then log-k in log X between them,
    at fixed C index. Returns (ngas,nband,ngpt,nlev,ncol)."""
    def g(dT, dP, dX):
        return k[:, :, :, iT + dT, iP + dP, iX + dX, iC]
    x0 = (g(0, 0, 0) * (1 - fT) * (1 - fP) + g(1, 0, 0) * fT * (1 - fP)
          + g(0, 1, 0) * (1 - fT) * fP + g(1, 1, 0) * fT * fP)
    x1 = (g(0, 0, 1) * (1 - fT) * (1 - fP) + g(1, 0, 1) * fT * (1 - fP)
          + g(0, 1, 1) * (1 - fT) * fP + g(1, 1, 1) * fT * fP)
    return _x_blend(x0, x1, fX)


def _txx_cont(log_cont, iT, fT, iP, fP, iX, fX):
    """8-corner trilinear over (T,P,X) of log continuum. Returns (nband,nlev,ncol)."""
    def g(dT, dP, dX):
        return log_cont[:, iT + dT, iP + dP, iX + dX]
    x0 = (g(0, 0, 0) * (1 - fT) * (1 - fP) + g(1, 0, 0) * fT * (1 - fP)
          + g(0, 1, 0) * (1 - fT) * fP + g(1, 1, 0) * fT * fP)
    x1 = (g(0, 0, 1) * (1 - fT) * (1 - fP) + g(1, 0, 1) * fT * (1 - fP)
          + g(0, 1, 1) * (1 - fT) * fP + g(1, 1, 1) * fT * fP)
    return x0 * (1 - fX) + x1 * fX


def compute_tau_jax(T, log_p, log_x, log_c, gas_amounts,
                    k, T_grid, p_grid_log, log_x_grid, log_c_grid,
                    has_cont, log_cont, co2_logk, ndim=7):
    iT, fT = _bracket(T_grid, T)
    iP, fP = _bracket(p_grid_log, log_p)

    if ndim == 7:
        iX, fX = _bracket(log_x_grid, log_x)
        iC, fC = _bracket(log_c_grid, log_c)
        c0 = _txx7(k, iT, fT, iP, fP, iX, fX, iC)       # (ngas,nband,ngpt,nlev,ncol)
        c1 = _txx7(k, iT, fT, iP, fP, iX, fX, iC + 1)
        if co2_logk:
            l0 = jnp.log(jnp.maximum(c0, FLOOR))
            l1 = jnp.log(jnp.maximum(c1, FLOOR))
            kv = jnp.exp(l0 * (1 - fC) + l1 * fC)
        else:
            kv = c0 * (1 - fC) + c1 * fC
    elif ndim == 6:
        iX, fX = _bracket(log_x_grid, log_x)
        kv = _txx6(k, iT, fT, iP, fP, iX, fX)
    elif ndim == 5:
        kv = _tp5(k, iT, fT, iP, fP)
    else:
        raise ValueError(f"Unsupported correlated-k table ndim={ndim}; expected 5, 6, or 7.")

    # acc[ib,igp,nlev,ncol] = sum over gas of kv * gas_amount
    tau = jnp.sum(kv * gas_amounts[:, None, None, :, :], axis=0)

    if has_cont:
        cont_val = jnp.exp(_txx_cont(log_cont, iT, fT, iP, fP, iX, fX))  # (nband,nlev,ncol)
        tau = tau + cont_val[:, None, :, :] * gas_amounts[0][None, None, :, :]
    return tau
