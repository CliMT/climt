"""Offline Codron tools: per-layer heat convergence and the deep-layer steady state.

These evaluate the ocean's transports for *given* temperatures, outside any
coupled run: the ocean-ladder start files (deep layer at its steady state under
observed SST) and the offline calibration demo. Arrays are in ocean
(south-to-north) order, as in ``kernels_jax``; ``grid`` is an ``OceanGrid``
whose ``sea`` mask is concrete (``grid_to_jax`` keeps it so).
"""
import jax
import jax.numpy as jnp
import numpy as np

from .kernels_jax import _GridArrays, _diffusion_tendencies, _transport_tendencies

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


def _arrays(grid):
    return _GridArrays(**{name: getattr(grid, name) for name in _GridArrays._fields})


def layer_convergence(ts, td, tau_x, tau_y, grid, numbers, switches):
    """Heat convergence (W m^-2) into each layer from the ocean's transports.

    The sum of the Ekman/Sverdrup, Gent–McWilliams and diffusion tendencies
    that ``_ocean_step`` applies, evaluated once at (``ts``, ``td``) and
    multiplied by ρ c H of the layer. Convective adjustment, the surface flux
    and the freezing floor are not included. Zero on land.

    Returns:
        (c1, c2): mixed-layer and deep-layer convergence, shape of ``ts``.
    """
    g = _arrays(grid)
    sea = g.sea > 0
    ts = jnp.where(sea, ts, 0.0)
    td = jnp.where(sea, td, 0.0)
    tau_x = jnp.where(sea, tau_x, 0.0)
    tau_y = jnp.where(sea, tau_y, 0.0)
    dts = jnp.zeros_like(ts)
    dtd = jnp.zeros_like(ts)
    if switches.ekman or switches.gent_mcwilliams:
        out = _transport_tendencies(ts, td, tau_x, tau_y, g, numbers, switches)
        for key in ("ekman", "gent_mcwilliams"):
            dts = dts + out[key][0]
            dtd = dtd + out[key][1]
    if switches.diffusion:
        a, b = _diffusion_tendencies(ts, td, g, numbers)
        dts = dts + a
        dtd = dtd + b
    rho_c = numbers.sea_water_density * numbers.sea_water_heat_capacity
    c1 = rho_c * numbers.mixed_layer_depth * dts
    c2 = rho_c * numbers.deep_layer_depth * dtd
    return jnp.where(sea, c1, 0.0), jnp.where(sea, c2, 0.0)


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
