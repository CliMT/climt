"""Differentiable JAX correlated-k optics (7-D additive-CO2 path, and 5-D without axes).

Mirrors the Numba oracle ``_ck_tau_additive_co2_kernel`` in
``correlated_k.py``, and ``interpolate_k`` for a table without H2O and CO2 axes. Integer bracket indices are gathered from the static
k-table; gradients flow through the fractional interpolation weights, which
are smooth functions of the atmospheric state.
"""
import jax.numpy as jnp

FLOOR = 1e-40


def _bracket(grid, v, step=None):
    """Index + fraction for multilinear interpolation. Matches _ck_bracket.
    ``step``: the node spacings, if not the differences of ``grid``."""
    n = grid.shape[0]
    idx = jnp.clip(jnp.searchsorted(grid, v) - 1, 0, n - 2)
    lo = grid[idx]
    width = grid[idx + 1] - lo if step is None else step[idx]
    frac = jnp.clip((v - lo) / width, 0.0, 1.0)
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


def _tp_blend(v00, v10, v01, v11, fT, fP, log_tp):
    """(T, ln p) bilinear blend. Matches ``_ck_tp_blend``: linear in k, or
    (``log_tp``, a static Python bool) ln k where all four corners are > 0."""
    lin = (v00 * (1 - fT) * (1 - fP) + v10 * fT * (1 - fP)
           + v01 * (1 - fT) * fP + v11 * fT * fP)
    if not log_tp:
        return lin
    pos = (v00 > 0.0) & (v10 > 0.0) & (v01 > 0.0) & (v11 > 0.0)

    def lg(v):
        return jnp.log(jnp.where(pos, v, 1.0))
    geo = jnp.exp(lg(v00) * (1 - fT) * (1 - fP) + lg(v10) * fT * (1 - fP)
                  + lg(v01) * (1 - fT) * fP + lg(v11) * fT * fP)
    return jnp.where(pos, geo, lin)


def _txx7(k, iT, fT, iP, fP, iX, fX, iC, log_tp=False):
    """(T,P) bilinear at the two X nodes, then log-k in log X between them,
    at fixed C index. Returns (ngas,nband,ngpt,nlev,ncol)."""
    def g(dT, dP, dX):
        return k[:, :, :, iT + dT, iP + dP, iX + dX, iC]
    x0 = _tp_blend(g(0, 0, 0), g(1, 0, 0), g(0, 1, 0), g(1, 1, 0), fT, fP, log_tp)
    x1 = _tp_blend(g(0, 0, 1), g(1, 0, 1), g(0, 1, 1), g(1, 1, 1), fT, fP, log_tp)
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


def compute_tau_without_axes_jax(T, log_p, air, k, T_grid, p_grid_log, T_step, p_step,
                                 log_tp=False):
    """k (1, nband, ngpt, nT, nP), per kg of air, times the air mass ``air`` (nlev, ncol)."""
    iT, fT = _bracket(T_grid, T, T_step)
    iP, fP = _bracket(p_grid_log, log_p, p_step)

    def g(dT, dP):
        return k[0][:, :, iT + dT, iP + dP]
    return _tp_blend(g(0, 0), g(1, 0), g(0, 1), g(1, 1), fT, fP, log_tp) * air


def compute_tau_jax(T, log_p, log_x, log_c, gas_amounts,
                    k, T_grid, p_grid_log, log_x_grid, log_c_grid,
                    has_cont, log_cont, co2_logk, log_tp=False):
    iT, fT = _bracket(T_grid, T)
    iP, fP = _bracket(p_grid_log, log_p)
    iX, fX = _bracket(log_x_grid, log_x)
    iC, fC = _bracket(log_c_grid, log_c)

    c0 = _txx7(k, iT, fT, iP, fP, iX, fX, iC, log_tp)   # (ngas,nband,ngpt,nlev,ncol)
    c1 = _txx7(k, iT, fT, iP, fP, iX, fX, iC + 1, log_tp)
    if co2_logk:
        l0 = jnp.log(jnp.maximum(c0, FLOOR))
        l1 = jnp.log(jnp.maximum(c1, FLOOR))
        kv = jnp.exp(l0 * (1 - fC) + l1 * fC)
    else:
        kv = c0 * (1 - fC) + c1 * fC

    # acc[ib,igp,nlev,ncol] = sum over gas of kv * gas_amount
    tau = jnp.sum(kv * gas_amounts[:, None, None, :, :], axis=0)

    if has_cont:
        cont_val = jnp.exp(_txx_cont(log_cont, iT, fT, iP, fP, iX, fX))  # (nband,nlev,ncol)
        tau = tau + cont_val[:, None, :, :] * gas_amounts[0][None, None, :, :]
    return tau
