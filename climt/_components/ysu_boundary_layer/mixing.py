"""Mixes a column with the diffusivities and nonlocal fluxes of the closure.

One source for NumPy and JAX (``xp``). Arrays are ``(nlev, ncol)`` with level 0
at the ground, and ``(nlev + 1, ncol)`` on interfaces. Fluxes are upward.
"""
from typing import NamedTuple


class Mixed(NamedTuple):
    """The column after the step, and the fluxes that brought it there.

    Each layer's change is the difference of the two fluxes through its faces.
    The temperature's also has the layer's friction heat, which arises there and
    which the sensible flux then mixes on.
    """

    T: object             # (nlev, ncol), K
    q: object
    u: object
    v: object
    tracers: tuple
    sensible: object      # (nlev + 1, ncol), W m^-2, of dry static energy
    vapour: object        # kg m^-2 s^-1
    momentum_u: object    # N m^-2
    momentum_v: object


def layer_mass(p_int, g):
    """kg m^-2 of each layer."""
    return (p_int[:-1] - p_int[1:]) / g


def _density_over_distance(p, column, g):
    """rho / dz at the interior interfaces, kg m^-4, with dz the hydrostatic distance:
    ``StableBoundaryLayer``'s form. Times K it is the conductance between two layers."""
    return g * column.rho * column.rho / (p[:-1] - p[1:])


def _friction_heat(old, new, momentum, xp):
    """W m^-2 per layer: the kinetic energy of one wind component that its
    momentum flux takes from the column in the step.

    A layer's kinetic energy changes by the convergence of ``momentum`` times
    the mean of the old and new wind. Summed over the column that leaves
    ``momentum`` times the step of this mean wind at each interface: the heat,
    half of it to either side. The ground is at rest, and what is lost there is
    given to the lowest layer. Where the flux runs up the gradient of the mean
    wind, the wind gains energy there and the heat is negative: a nonlocal
    flux can do it, and a shear that turns within the step. It is not clipped,
    or the energy would not close.
    """
    wind = 0.5 * (old + new)
    none = xp.zeros_like(wind[:1])
    between = -momentum[1:-1] * (wind[1:] - wind[:-1])
    at_ground = -momentum[:1] * wind[:1]
    from_below = xp.concatenate([at_ground, 0.5 * between])
    from_above = xp.concatenate([0.5 * between, none])
    return from_below + from_above


def mix_column(T, q, u, v, tracers, p, p_int, column, closure, heat_end, vapour_end, momentum_exchange,
               cp, g, dt, friction_heating, diffusion, xp):
    """One implicit step of mixing, a ``Mixed``.

    Args:
        T, q, u, v: temperature, specific humidity and winds.
        tracers: a sequence of other mixing ratios. They have vapour's
            diffusivity, no nonlocal flux and no flux at the ground.
        p, p_int: pressure of the layers and of the interfaces, Pa.
        column: a ``LouisColumn``, for the heights and the interface densities.
        closure: a ``Closure``.
        heat_end, vapour_end: ``(flux, exchange, target)`` at the ground: a flux
            known beforehand (W m^-2, kg m^-2 s^-1) and an implicit one,
            ``exchange`` (kg m^-2 s^-1) times ``target`` (K, kg/kg) less the new
            value of the lowest layer. Heat is T + g z / c_p.
        momentum_exchange: the drag on the lowest layer, rho C_m |v|, kg m^-2 s^-1.
        friction_heating: warm the air by the kinetic energy it loses.
        diffusion: ``climt_fv.column_diffusion``.
    """
    mass = layer_mass(p_int, g)
    density_over_distance = _density_over_distance(p, column, g)
    none = xp.zeros_like(T[:1])

    def mix(c, K, nonlocal_flux=0.0, end=(0.0, 0.0, 0.0)):
        flux, exchange, target = end
        between = column.rho * nonlocal_flux + xp.zeros_like(c[1:])
        return diffusion(c, mass, density_over_distance * K, xp.concatenate([none + flux, between, none]),
                         dt, first=(exchange, target))

    drag = (0.0, momentum_exchange, 0.0)
    new_u, momentum_u = mix(u, closure.K_momentum, closure.momentum_u, drag)
    new_v, momentum_v = mix(v, closure.K_momentum, closure.momentum_v, drag)

    # Dry static energy over c_p, not temperature: the heights are held, so this
    # is what conserves c_p T + g z.
    height = g * column.z / cp
    heat = T + height
    if friction_heating:
        # Before the solve, which mixes it: added after, the heat of the drag would pile up
        # in the lowest layer for the length of the step.
        friction = _friction_heat(u, new_u, momentum_u, xp) + _friction_heat(v, new_v, momentum_v, xp)
        heat = heat + dt * friction / (mass * cp)
    heat, heat_flux = mix(heat, closure.K_heat, closure.heat, (heat_end[0] / cp, *heat_end[1:]))
    new_q, vapour = mix(q, closure.K_scalar, closure.vapour, vapour_end)
    return Mixed(
        T=heat - height, q=new_q, u=new_u, v=new_v,
        tracers=tuple(mix(c, closure.K_scalar)[0] for c in tracers),
        sensible=cp * heat_flux, vapour=vapour, momentum_u=momentum_u, momentum_v=momentum_v)


def air_response(p, p_int, column, K_heat, g, dt, diffusion, xp):
    """What a flux of 1 kg m^-2 s^-1 into the lowest layer adds to it in one step
    of mixing with ``K_heat``: R of the implicit surface coupling, m^2 s kg^-1, ``(ncol,)``.

    A sensible heat flux H adds R H / c_p to its temperature and an evaporation E
    adds R E to its humidity. The mixing is linear in the flux, so this is the whole
    response at a given K.
    """
    nothing = xp.zeros_like(p)
    flux = xp.concatenate([xp.ones_like(p[:1]), nothing])
    added, _ = diffusion(nothing, layer_mass(p_int, g), _density_over_distance(p, column, g) * K_heat, flux, dt)
    return added[0]
