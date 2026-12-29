"""Offline Codron tools: per-layer heat convergence and the deep-layer steady state.

These evaluate the ocean's transports for *given* temperatures, outside any
coupled run: the ocean-ladder start files (deep layer at its steady state under
observed SST) and the offline calibration demo. Arrays are in ocean
(south-to-north) order, as in ``kernels``; ``grid`` is an ``OceanGrid``
whose ``sea`` mask is concrete (``grid_to_jax`` keeps it so).
"""
import jax
import jax.numpy as jnp
import numpy as np

from .kernels import conductances, diffusion_rates, join_parameters, transport_rates, wind_mass_fluxes

#: Newton stops when max |sum over months of c2| falls below this (W m^-2).
STEADY_TOLERANCE = 1e-6
STEADY_MAX_ITERATIONS = 30
#: Jacobian columns computed together (bounds memory: each column evaluates
#: twelve months of transports on the whole grid).
JACOBIAN_BATCH = 128


def _jacobian(f, x):
    """Dense Jacobian of ``f`` at ``x``, its columns in batches of JACOBIAN_BATCH."""
    basis = jnp.eye(x.size, dtype=x.dtype)
    columns = jax.lax.map(lambda v: jax.jvp(f, (x,), (v,))[1], basis,
                          batch_size=JACOBIAN_BATCH)
    return columns.T


def layer_convergence(ts, td, tau_x, tau_y, grid, numbers, switches):
    """Heat convergence (W m^-2) into each layer from the ocean's transports.

    The sum of the Ekman/Sverdrup, Gent–McWilliams and diffusion tendencies
    that ``ocean_step`` applies, evaluated once at (``ts``, ``td``) and
    multiplied by ρ c H of the layer. Convective adjustment, the surface flux
    and the freezing floor are not included. Zero on land.

    Returns:
        (c1, c2): mixed-layer and deep-layer convergence, shape of ``ts``.
    """
    params = join_parameters(switches, numbers)
    sea = grid.sea > 0
    q, tau_x, tau_y = (jnp.where(sea, x, 0.0) for x in (jnp.stack([ts, td]), tau_x, tau_y))
    rates = jnp.zeros_like(q)
    if params.ekman or params.gent_mcwilliams:
        wind = wind_mass_fluxes(tau_x, tau_y, grid, params) if params.ekman else None
        rates = rates + transport_rates(q, wind, grid, params)[0].sum(axis=0)
    if params.diffusion:
        rates = rates + diffusion_rates(q, conductances(grid, params), grid)
    rho_c = numbers.sea_water_density * numbers.sea_water_heat_capacity
    return tuple(jnp.where(sea, rho_c * depth * rate, 0.0)
                 for depth, rate in zip((numbers.mixed_layer_depth, numbers.deep_layer_depth), rates))


def deep_steady_state(t_obs, tau_x, tau_y, grid, numbers, switches, td_guess):
    """The annual deep-layer temperature whose transports balance over a year.

    Solves Σₘ c2(t_obs[m], td, τ[m]) = 0 on every sea cell for one ``td``
    (c2 from ``layer_convergence``), by Newton with a dense Jacobian over the
    sea cells (built in batches of columns). The solve is a ``jax.lax.custom_root``, so ``jax.grad`` through
    it with respect to ``numbers`` uses the implicit function theorem.

    Args:
        t_obs, tau_x, tau_y: (12, nlat, nlon) monthly mixed-layer temperature
            and surface stress, ocean order.
        td_guess: (nlat, nlon) starting guess; its land values are returned.

    Raises:
        RuntimeError: if max |Σₘ c2| is not below ``STEADY_TOLERANCE`` after
            ``STEADY_MAX_ITERATIONS`` Newton steps (checked when not traced).
    """
    index = np.nonzero(np.asarray(grid.sea) > 0)
    td_guess = jnp.asarray(td_guess, dtype=float)

    def full(x):
        return td_guess.at[index].set(x)

    def residual(x):
        td = full(x)

        def month(ts, tx, ty):
            return layer_convergence(ts, td, tx, ty, grid, numbers, switches)[1]

        return jnp.sum(jax.vmap(month)(t_obs, tau_x, tau_y), axis=0)[index]

    def newton(f, x0):
        def cond(carry):
            k, _, size = carry
            return (k < STEADY_MAX_ITERATIONS) & (size >= STEADY_TOLERANCE)

        def body(carry):
            k, x, _ = carry
            x = x - jnp.linalg.solve(_jacobian(f, x), f(x))
            return k + 1, x, jnp.max(jnp.abs(f(x)))

        start = (0, x0, jnp.max(jnp.abs(f(x0))))
        return jax.lax.while_loop(cond, body, start)[1]

    def tangent_solve(g, y):
        return jnp.linalg.solve(_jacobian(g, y), y)

    x = jax.lax.custom_root(residual, td_guess[index], newton, tangent_solve)
    size = jax.lax.stop_gradient(jnp.max(jnp.abs(residual(x))))
    try:
        size = float(size)
    except jax.errors.ConcretizationTypeError:
        return full(x)
    if not size < STEADY_TOLERANCE:
        raise RuntimeError(
            "deep_steady_state: max |sum of deep-layer convergence| = {:.3e} W m^-2 "
            "after {} Newton steps (tolerance {:g})".format(
                size, STEADY_MAX_ITERATIONS, STEADY_TOLERANCE))
    return full(x)
