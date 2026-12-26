"""The buoyancy of cloud inside the boundary layer, as corrections to the YSU closure.

Condensation makes a flux of moisture about five times more buoyant, and radiation
that cools the top of a cloud drives eddies downwards. YSU knows neither. At 285 K
the flux of virtual potential temperature is

    clear:   w'theta_v' = 1.0 w'theta'   + 180 K w'q'
    cloudy:  w'theta_v' = 0.5 w'theta_l' + 1000 K w'q_t'

with theta_l and q_t kept when water condenses. This closure is climt's own, not
published. With no cloud and no radiative heating the corrections are zero.

The cloud is the one another component diagnosed. Its water is not known here, so
neither the parcel nor the air it is compared with carries the weight of any.

One source for NumPy and JAX (``xp``). Arrays are ``(nlev, ncol)`` with level 0 at the
ground, ``(nlev + 1, ncol)`` on interfaces.
"""
from typing import NamedTuple

import numpy as np

_PARCEL_NEWTON_STEPS = 12
# K. From a cold level Newton's first step overshoots, on an exponential, by a multiple of the
# whole warming, to where the vapour pressure exceeds the air's.
_LARGEST_NEWTON_STEP = 15.0


class Cloud(NamedTuple):
    """What the closure reads of the cloud and the radiation, ``(nlev, ncol)`` each."""

    fraction: object   # of the layer's area
    lift: object       # K: virtual potential temperature that air of the lowest layer gains by condensing on its way up
    heating: object    # K s^-1, by radiation
    T: object          # K, of the air


def _q_sat_and_slope(T, p, params, xp):
    if xp is np:
        from ..._core.saturation import huang_q_sat_and_slope_array
        return huang_q_sat_and_slope_array(T, p, params)
    from ..._core.saturation_jax import huang_q_sat_and_slope_jax
    return huang_q_sat_and_slope_jax(T, p, params)


def parcel_lift(theta1, q1, exner, p, eps_v, latent_heat, cp, saturation_params, xp):
    """``Cloud.lift``: what the virtual potential temperature of air of the lowest layer
    gains by the time it reaches each level, K, ``(nlev, ncol)``. It is 0 where the
    parcel is not saturated.

    Args:
        theta1, q1: potential temperature and humidity of the lowest layer, ``(ncol,)``.
        exner: T / theta of each level, with the same reference pressure as ``theta1``.
        p: Pa.
        saturation_params: ``SaturationParams`` of the active condensible.

    The parcel keeps c_p T + L q at its level: T = theta1 exner + L/c_p (q1 - q_sat(T)).
    """
    T_dry = theta1 * exner
    warming = latent_heat / cp
    q_sat, _ = _q_sat_and_slope(T_dry, p, saturation_params, xp)
    saturated = q1 > q_sat
    T = T_dry
    for _ in range(_PARCEL_NEWTON_STEPS):
        q_sat, slope = _q_sat_and_slope(T, p, saturation_params, xp)
        step = (T_dry + warming * (q1 - q_sat) - T) / (1.0 + warming * slope)
        T = xp.where(saturated, T + xp.minimum(step, _LARGEST_NEWTON_STEP), T)
    condensed = (T - T_dry) / warming
    lift = T / exner * (1.0 + eps_v * (q1 - condensed)) - theta1 * (1.0 + eps_v * q1)
    return xp.where(saturated, lift, 0.0)


def buoyancy_coefficients(T, theta, q, eps_v, Rv, latent_heat, cp):
    """``((heat, water) clear, (heat, water) cloudy)``: what a flux of heat (K m s^-1) and
    of water (m s^-1) are multiplied with to give the flux of virtual potential temperature.
    In cloud ``q`` is the saturation humidity, and heat and water include the condensate."""
    clear = 1.0 + eps_v * q, eps_v * theta
    slope = latent_heat * q / (Rv * T * T)         # d q_sat / dT
    heat = (1.0 - q + (1.0 + eps_v) * q * (1.0 + latent_heat / (Rv * T))) / (1.0 + latent_heat / cp * slope)
    return clear, (heat, heat * latent_heat / cp * theta / T - theta)


def buoyancy_gain_and_damping(cloud, heat_jump, vapour_jump, theta, q, z_interface, top, surface, eps_v, Rv,
                              latent_heat, cp, theta_v1, g, xp):
    """``(gain, damping)``: what cloud and radiation add to w*^3 is ``gain - w_e damping``,
    in m^3 s^-3 with w_e the entrainment rate, ``(ncol,)`` each.

    What is added is 2 P, with P the integral of g/theta_v times

        w'theta_v' with cloud and radiation - w'theta_v' without, at the same w_e,

    from the ground to the interface z_t under the first layer above the top. The factor
    follows from YSU's own w*^3, the buoyancy flux at the ground times g h / theta_v. As
    that flux falls linearly to -r of its surface value at the top, w*^3 is 2 / (1 - r)
    times the integral of all of it. A w*^3 larger by d entrains more, and the clear-air
    flux of that air, down to -r d at the top, takes r d / 2 from the integral. P leaves
    this out. So d = 2 / (1 - r) (P - r d / 2), which is d = 2 P.

    Without radiation the fluxes of heat and water in a well-mixed layer are linear in
    z / z_t, from their surface value to the entrainment flux, taken as -w_e times the jump
    (the flux applied at z_t is that times the shape of entrainment). With radiation it is
    the flux of heat and radiation together that is linear. The part that goes with w_e is
    ``damping``. It is usually negative: the air entrained is dry, evaporates cloud, sinks,
    and strengthens the eddies that entrain it.

    Args:
        cloud: a ``Cloud``.
        heat_jump, vapour_jump: across the top, those of the entrainment fluxes (K, kg/kg).
        theta, q: of the layers. ``theta`` has the reference pressure of the closure's.
        top: index of the first layer above the boundary layer, ``(ncol,)``.
        surface: the ``SurfaceLayer``, for its two fluxes.
        theta_v1: virtual potential temperature of the lowest layer.
    """
    z_top = xp.take_along_axis(z_interface, top[None], axis=0)
    z = xp.minimum(z_interface, z_top)
    thickness = z[1:] - z[:-1]          # 0 above the top
    x = z / z_top
    under_top = xp.arange(z.shape[0])[:, None] < top

    def on_interfaces(field):
        """Mean of the layers on either side; at the ground and the top the one inside."""
        below = xp.concatenate([field[:1], field])
        above = xp.concatenate([field, field[-1:]])
        return xp.where(under_top, 0.5 * (below + above), below)

    def integral(field):
        return (0.5 * (field[1:] + field[:-1]) * thickness).sum(axis=0)

    fraction = on_interfaces(cloud.fraction)
    clear, cloudy = buoyancy_coefficients(
        on_interfaces(cloud.T), on_interfaces(theta), on_interfaces(q), eps_v, Rv, latent_heat, cp)
    of_heat, of_water = (fraction * (wet - dry) for wet, dry in zip(cloudy, clear))

    # Upward flux of radiation, over rho c_p, less its value at the ground. The heating is
    # that of T, and the fluxes here are those of theta.
    radiation = xp.concatenate(
        [xp.zeros_like(z[:1]), xp.cumsum(-cloud.heating * theta / cloud.T * thickness, axis=0)])
    against_radiation = -(radiation - x * radiation[-1:])

    scale = 2.0 * g / theta_v1
    gain = integral((of_heat * surface.heat_flux + of_water * surface.moisture_flux) * (1.0 - x)
                    + (clear[0] + of_heat) * against_radiation)
    damping = integral(x * (of_heat * heat_jump + of_water * vapour_jump))
    return scale * gain, scale * damping
