# -*- coding: utf-8 -*-
"""JAX batched tridiagonal solver (Thomas algorithm via ``jax.lax.scan``).

Sibling of :mod:`climt._core.tridiagonal`. Not imported by ``climt`` on package
import so ``import climt`` stays free of JAX.
"""

import jax
import jax.numpy as jnp


def solve_tridiagonal_jax(lower, diag, upper, rhs):
    """Solve ``A x = rhs`` along the last axis via the Thomas algorithm.

    Matches :func:`climt._core.tridiagonal.solve_tridiagonal_batched`:
    ``lower`` (sub-diagonal, ``A[i, i-1]``) and ``upper`` (super-diagonal,
    ``A[i, i+1]``) have last-axis length ``n - 1``; ``diag`` and ``rhs`` have
    last-axis length ``n``. Leading axes form an arbitrary batch.
    """
    lower = jnp.asarray(lower)
    diag = jnp.asarray(diag)
    upper = jnp.asarray(upper)
    rhs = jnp.asarray(rhs)

    n = rhs.shape[-1]
    if n == 1:
        return rhs / diag

    cp0 = upper[..., 0] / diag[..., 0]
    dp0 = rhs[..., 0] / diag[..., 0]

    l_mid = jnp.moveaxis(lower[..., : n - 2], -1, 0)
    d_mid = jnp.moveaxis(diag[..., 1 : n - 1], -1, 0)
    u_mid = jnp.moveaxis(upper[..., 1 : n - 1], -1, 0)
    r_mid = jnp.moveaxis(rhs[..., 1 : n - 1], -1, 0)

    def fwd_step(carry, xs):
        cp_prev, dp_prev = carry
        l_i, d_i, u_i, r_i = xs
        m = d_i - l_i * cp_prev
        cp_i = u_i / m
        dp_i = (r_i - l_i * dp_prev) / m
        return (cp_i, dp_i), (cp_i, dp_i)

    (cp_last_prev, dp_last_prev), (cp_mid, dp_mid) = jax.lax.scan(
        fwd_step, (cp0, dp0), (l_mid, d_mid, u_mid, r_mid)
    )

    m_last = diag[..., -1] - lower[..., -1] * cp_last_prev
    dp_last = (rhs[..., -1] - lower[..., -1] * dp_last_prev) / m_last

    cp_all = jnp.concatenate([cp0[None, ...], cp_mid], axis=0)
    dp_init = jnp.concatenate([dp0[None, ...], dp_mid], axis=0)

    def bwd_step(x_next, xs):
        cp_i, dp_i = xs
        x_i = dp_i - cp_i * x_next
        return x_i, x_i

    _, x_init = jax.lax.scan(bwd_step, dp_last, (cp_all, dp_init), reverse=True)
    x_all = jnp.concatenate([x_init, dp_last[None, ...]], axis=0)
    return jnp.moveaxis(x_all, 0, -1)
