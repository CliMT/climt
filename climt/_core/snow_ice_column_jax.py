# -*- coding: utf-8 -*-
"""JAX twin of the column solver in :mod:`climt._core.snow_ice_column`.

Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp

from .snow_ice_column import _BC_DIRICHLET
from .tridiagonal_jax import solve_tridiagonal_jax


def solve_column_jax(rho, c, kappa, temperature, dt, dz, top_is_flux, top_value,
                     bottom_is_flux, bottom_value, top_coefficient=0.0):
    """Many columns of ``_solve_column_kernel`` at once.

    Index convention as there: level 0 is the bottom, level n-1 the top.
    ``temperature`` is ``(ncol, n)``; ``rho``, ``c`` and ``kappa`` are
    ``(ncol, n-1)``; ``dz``, the two flags and values and ``top_coefficient``
    are ``(ncol,)`` (scalars broadcast). A flag is true (1) for a flux boundary
    and false (0) for a fixed temperature.
    """
    temperature = jnp.asarray(temperature)
    ncol = temperature.shape[0]

    def column(x):
        return jnp.broadcast_to(jnp.asarray(x), (ncol,))

    dz = column(dz)
    top_value, bottom_value = column(top_value), column(bottom_value)
    top_coefficient = column(top_coefficient)
    top_dirichlet = column(top_is_flux) == _BC_DIRICHLET
    bottom_dirichlet = column(bottom_is_flux) == _BC_DIRICHLET

    K_mid = jnp.asarray(kappa)
    K_interface = 0.5 * (K_mid[:, :-1] + K_mid[:, 1:])
    heat_capacity = rho * c
    heat_capacity_int = 0.5 * (heat_capacity[:, :-1] + heat_capacity[:, 1:])
    mu_inv_int = dt / (heat_capacity_int * 2.0 * dz[:, None] * dz[:, None])

    zeros = jnp.zeros(temperature.shape, dtype=temperature.dtype)
    r = zeros.at[:, 1:-1].set(K_interface * mu_inv_int)
    dp = 1.0 + 2.0 * r
    dm = 1.0 - 2.0 * r
    a_sub = zeros.at[:, :-2].set(-mu_inv_int * K_mid[:, :-1])
    a_sup = zeros.at[:, 2:].set(-mu_inv_int * K_mid[:, 1:])

    rhs = dm * temperature
    rhs = rhs.at[:, 1:].add(-a_sub[:, :-1] * temperature[:, :-1])
    rhs = rhs.at[:, :-1].add(-a_sup[:, 1:] * temperature[:, 1:])

    # Top boundary (level n-1)
    dp = dp.at[:, -1].set(jnp.where(
        top_dirichlet, 1.0, -1.0 - top_coefficient * dz / K_mid[:, -1]))
    a_sub = a_sub.at[:, -2].set(jnp.where(top_dirichlet, 0.0, 1.0))
    rhs = rhs.at[:, -1].set(jnp.where(
        top_dirichlet, top_value, -top_value * dz / K_mid[:, -1]))

    # Bottom boundary (level 0)
    dp = dp.at[:, 0].set(jnp.where(bottom_dirichlet, 1.0, -1.0))
    a_sup = a_sup.at[:, 1].set(jnp.where(bottom_dirichlet, 0.0, 1.0))
    rhs = rhs.at[:, 0].set(jnp.where(
        bottom_dirichlet, bottom_value, -bottom_value * dz / K_mid[:, 0]))

    return solve_tridiagonal_jax(a_sub[:, :-1], dp, a_sup[:, 1:], rhs)
