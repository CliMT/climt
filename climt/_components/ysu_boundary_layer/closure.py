"""The YSU closure: depth of the boundary layer, diffusivities, and the fluxes
that do not follow the local gradient.

The scheme of Hong, Noh and Dudhia (2006, Mon. Wea. Rev. 134, 2318) as
``ysuvdif.F90`` of ccpp-physics has it, without its cloud-top term. Line numbers
below are those of ``fortran/_lib/ysu/ysuvdif.F90``, which is the reference for
this module. The upward flux of heat, vapour or momentum c, over density, is

    w'c' = -K (dc/dz - gamma) - w_e [c] ((z - z_1) / (h - z_1))^3

with h the depth, z_1 the height of the lowest layer, gamma the counter-gradient
term, w_e the entrainment rate and [c] the jump of c across the top. This module
gives K and the two terms without dc/dz; mixing down the gradient is left to an
implicit solve.

In a convective layer this is the Fortran, but for one addition. It departs from
it in three places:

- Entrainment takes no more vapour from a layer in a step than the layer holds.
  The Fortran has no such limit, and can leave negative humidity.
- A column that is not convective gets the free air's K at every height. The
  Fortran gives it the layer's profile of K wherever it finds a top above the
  lowest layer: in stable columns, by its first search or its second, and where
  the surface layer is unstable but the buoyancy flux is not upward.
- The height of such a column is where Ri first exceeds 0.25. The Fortran searches
  with 0.25 only if the surface layer is stable and the first search, with 0,
  ended inside the lowest layer. Otherwise it keeps the first height. (Over the
  ocean it has another critical Ri, from the roughness length.)

With a ``Cloud`` the buoyancy of cloud and of radiative heating inside the layer is
added (``cloud.py``), which is neither in the paper nor in the Fortran. The surface's
w*^3 gains a part driven from the cloud, w*^3_top:

- The depth: the thermal is taken as saturated in proportion to the cloud fraction.
- The entrainment rate: w_e = F max(w_m^3 + gain, 0) / max(1 + F damping, 1/2), with
  F = 0.15 theta_v / (g h [theta_v]). The flux that w_e makes is itself more buoyant
  in cloud, which is the denominator. Then w*^3_top = max(gain - w_e damping, 0).
- K has a second part, largest near the top, and w_s has w*^3 + w*^3_top.
- The counter-gradient of momentum keeps the surface's w*^3 in its numerator. It
  carries the surface's stress upwards, in eddies that start at the ground, and
  w*^3_top there would let it grow as 1/u*^2 in calm air. With the larger w_s it is
  never larger than without cloud.

One source for NumPy and JAX: every function takes the array module as ``xp``.
Arrays are ``(nlev, ncol)`` with level 0 at the ground, and ``(nlev - 1, ncol)``
at the interior interfaces: interface i lies between layers i and i + 1.

Every column goes through every formula, and ``where`` picks at the end. What it
throws away must still be finite, value and derivative, or JAX's gradients are
NaN: hence the stand-ins given to columns without a convective layer.
"""
from typing import NamedTuple

import numpy as np

from .cloud import buoyancy_gain_and_damping

# Exponents as the Fortran rounds them (``h1`` and ``h2``, line 66). 1/3 and 2/3
# would change the results in the seventh digit.
_THIRD = 0.33333335
_TWO_THIRDS = 0.6666667

# Critical Ri of the parcel that finds the top of a convective layer (``brcr_ub``).
_CONVECTIVE_CRITICAL_RICHARDSON = 0.0
# m^2 s^-2, floor of the wind squared in Ri, so that calm air does not divide by zero.
_SMALLEST_WIND_SQUARED = 1.0
# K, floor of the jump of temperature across the top, which w_e is divided by (``tmin``).
_SMALLEST_TEMPERATURE_JUMP = 0.01
# Floor of 1 + F damping, which w_e is divided by. At 0 the air entrained into cloud would
# sink fast enough to entrain as much again, without end. Here that at most doubles w_e.
_SMALLEST_ENTRAINMENT_DAMPING = 0.5
# m s^-1, a wind jump smaller than this entrains no momentum (``tmin`` again).
_SMALLEST_WIND_JUMP = 0.01

# Similarity functions of an unstable surface layer (``aphi16``):
# phi_m = (1 - 16 z/L)^(-1/4) and phi_h = (1 - 16 z/L)^(-1/2).
_SIMILARITY_UNSTABLE = 16.0
# Bounds of z_1/L (``rimin`` and ``zfmin``); the second keeps it negative.
_MOST_UNSTABLE_Z_OVER_L = -100.0
_LEAST_UNSTABLE_Z_OVER_L = -1.0e-8

# Bounds of w_s / u* (``aphi16``, and one over ``aphi5``).
_LARGEST_VELOCITY_RATIO = 16.0
_SMALLEST_VELOCITY_RATIO = 1.0 / 5.0
# w_s of the counter-gradient terms is taken at the middle of the layer.
_MIDDLE_OF_LAYER = 0.5

# Bounds of the Prandtl number (``prmin`` and ``prmax``), which the default parameters
# cannot reach over a heated surface, and how fast it tends to 1 above the surface
# layer, exp(-3 (z/h - 0.1)^2).
_SMALLEST_PRANDTL = 0.25
_LARGEST_PRANDTL = 4.0
_PRANDTL_DECAY = 3.0
# Floor of 1 - z/h in the profile of K (``zfmin``).
_SMALLEST_REMAINING_DEPTH = 1.0e-8

# The entrainment zone above the top. Its width is 0.02 h + 0.05 w_m^2 / (g/theta 0.001 K m^-1 h),
# at most 100 m (``d1``, ``d2``, ``d3``). The entrained part of K falls there as
# exp(-((z - h) / width)^2), and the zone ends where that is 1%, an exponent of 4.6.
# K itself is the geometric mean of this part and the free air's K.
_ZONE_DEPTH_FRACTION = 0.02
_ZONE_VELOCITY_WEIGHT = 0.05
_ZONE_LAPSE_RATE = 0.001
_ZONE_LARGEST_WIDTH = 100.0
_ZONE_LARGEST_EXPONENT = 4.6

# kg m^-2 lost per m s^-1 of entrainment. A layer that loses less than this cannot
# run dry, and dividing by it could overflow in a derivative.
_NEGLIGIBLE_VAPOUR_LOSS = 1.0e-30


class SurfaceLayer(NamedTuple):
    """The surface as the closure sees it, ``(ncol,)`` each.

    ``ustar`` and ``wind`` must be positive in every column, as in the Fortran,
    which divides by them: with u* going to zero the momentum counter-gradient
    grows without bound.
    """

    ustar: object          # friction velocity, m s^-1
    wind: object           # of the lowest layer, with gusts, m s^-1 (the Fortran's wspd); only in the momentum counter-gradient
    richardson: object     # bulk Ri between the surface and the lowest layer
    psim: object           # kappa |v| / u*
    psih: object           # kappa (theta_1 - theta_s) / theta_*
    heat_flux: object      # upward, kinematic: K m s^-1
    moisture_flux: object  # upward, kinematic: m s^-1
    rho: object            # kg m^-3, what turns the two fluxes into W m^-2 and kg m^-2 s^-1; not used here


class Closure(NamedTuple):
    """Fluxes are upward and divided by density. All are zero, and K is the free
    air's, in columns where ``convective`` is false."""

    height: object            # (ncol,), m
    convective: object        # (ncol,), bool: the surface drives a layer deeper than the lowest model layer
    entrainment_rate: object  # (ncol,), m s^-1, w_e >= 0
    K_heat: object            # (nlev - 1, ncol), m^2 s^-1
    K_scalar: object          # the same, for vapour and tracers
    K_momentum: object        # the same
    heat: object              # (nlev - 1, ncol), K m s^-1
    vapour: object            # m s^-1
    momentum_u: object        # m^2 s^-2
    momentum_v: object        # m^2 s^-2


class _ConvectiveLayer(NamedTuple):
    """The convective layer of each column, ``(ncol,)`` each. In a column that has
    none, ``height`` and ``top`` hold stand-ins that divide nothing by zero."""

    exists: object         # bool
    height: object         # h, m
    top: object            # index of the first layer above h, at least 1
    first_height: object   # h before the thermals' excess, which sets w*^3 and z/L
    buoyant_cubed: object  # w*^3 of the surface's buoyancy flux, m^3 s^-3
    shear_cubed: object    # u*^3
    velocity: object       # w_s of the counter-gradient terms, m s^-1
    heat_excess: object    # K, of a thermal in temperature alone
    cloud_cubed: object = 0.0   # w*^3_top, driven from the cloud


def root(x, exponent, xp):
    """``x**exponent`` where x > 0 and 0 elsewhere. Its derivative is finite
    everywhere; that of the plain power is infinite at 0 for exponents below 1."""
    positive = x > 0
    return xp.where(positive, xp.where(positive, x, 1.0) ** exponent, 0.0)


def _at(field, level, xp):
    """``field`` at one level per column."""
    return xp.take_along_axis(field, level[None], axis=0)[0]


def _jump(field, layer, xp):
    """The change of ``field`` across the top of the boundary layer."""
    return _at(field, layer.top, xp) - _at(field, layer.top - 1, xp)


def _bulk_richardson(theta_v, parcel, u, v, z, surface_richardson, g, xp):
    """Ri between a parcel from the lowest layer and every layer above it, with
    the surface layer's own Ri at level 0 (lines 401-402)."""
    wind_squared = xp.maximum(u * u + v * v, _SMALLEST_WIND_SQUARED)
    above = (theta_v - parcel) * (g * z / theta_v[0]) / wind_squared
    return xp.concatenate([surface_richardson[None], above[1:]])


def _find_top(richardson, critical, z, xp):
    """``(layer, height)`` where ``richardson`` first exceeds ``critical``.

    ``layer`` is the first layer above the lowest whose Ri exceeds it, or the
    model's top layer if none does. The height is interpolated between it and
    the layer below (lines 397-418): it is the height of the layer below if that
    exceeds the critical value already, which only the lowest layer can.
    """
    exceeds = richardson[1:] > critical
    layer = xp.where(exceeds.any(axis=0), xp.argmax(exceeds, axis=0) + 1, richardson.shape[0] - 1)
    below, above = _at(richardson, layer - 1, xp), _at(richardson, layer, xp)
    crossed = (below < critical) & (above > critical)
    fraction = xp.where(crossed, (critical - below) / xp.where(crossed, above - below, 1.0),
                        xp.where(below >= critical, 0.0, 1.0))
    z_below = _at(z, layer - 1, xp)
    return layer, z_below + fraction * (_at(z, layer, xp) - z_below)


def _counter_gradient_velocity(shear_cubed, buoyant_cubed, ustar, karman, params, xp):
    """w_s at the middle of the layer, held between u*/5 and 16 u* (lines 448-450)."""
    cubed = shear_cubed + params.velocity_coefficient * karman * buoyant_cubed * _MIDDLE_OF_LAYER
    velocity = xp.minimum(root(cubed, _THIRD, xp), _LARGEST_VELOCITY_RATIO * ustar)
    return xp.maximum(velocity, _SMALLEST_VELOCITY_RATIO * ustar)


def _thermal_excess(velocity, flux, largest, params, xp):
    """What a thermal has more than the lowest layer, (surface flux) / w_s."""
    return xp.minimum(params.counter_gradient_heat / velocity * flux, largest)


def _convective_layer(theta, theta_v, u, v, z, z_interface, surface, g, eps_v, karman, params, xp, lift=0.0):
    """Depth and velocity scales of the layer that the surface heats (lines 385-540).

    The depth is found twice. The first search lifts air of the lowest layer,
    and its depth sets the velocity scale. The second lifts a thermal, warmer
    and moister by (surface flux) / w_s, and its depth is the one kept. The
    vapour counter-gradient is this excess and nothing else: as in the Fortran,
    it makes no flux of vapour.

    ``lift`` (K, ``(nlev, ncol)``) is what the thermal gains by condensing, times
    the cloud fraction of the level that it is compared with.
    """
    buoyancy_flux = surface.heat_flux + surface.moisture_flux * eps_v * theta[0]

    def search(parcel):
        richardson = _bulk_richardson(theta_v, parcel, u, v, z, surface.richardson, g, xp)
        return _find_top(richardson, _CONVECTIVE_CRITICAL_RICHARDSON, z, xp)

    _, first_height = search(theta_v[0])
    # A top inside the lowest layer is no boundary layer for the model.
    exists = (surface.richardson <= 0.0) & (buoyancy_flux > 0.0) & (first_height >= z_interface[1])

    buoyant_cubed = g / theta[0] * xp.maximum(buoyancy_flux, 0.0) * first_height
    shear_cubed = surface.ustar ** 3
    velocity = _counter_gradient_velocity(shear_cubed, buoyant_cubed, surface.ustar, karman, params, xp)

    heat_excess = _thermal_excess(velocity, surface.heat_flux, params.max_thermal_excess, params, xp)
    humidity_excess = _thermal_excess(velocity, surface.moisture_flux, params.max_humidity_excess, params, xp)
    excess = xp.maximum(heat_excess + eps_v * theta[0] * humidity_excess, 0.0)
    # Less of it when the lowest layer lies deep in the surface layer, whose air is warm already.
    excess = excess * xp.minimum(z[0] / (params.surface_layer_fraction * first_height), 1.0)

    top, height = search(theta_v[0] + excess + lift)
    exists = exists & (height >= z_interface[1])
    return _ConvectiveLayer(
        exists=exists,
        height=xp.where(exists, height, z[1]),
        top=xp.where(exists, top, 1),
        first_height=first_height,
        buoyant_cubed=buoyant_cubed,
        shear_cubed=shear_cubed,
        velocity=velocity,
        heat_excess=xp.maximum(heat_excess, 0.0),
    )


def _stirred_by_cloud(layer, cloud_cubed, surface, karman, params, xp):
    """``layer`` with w*^3_top, in w_s and in the thermals' excess of the counter-gradient too."""
    velocity = _counter_gradient_velocity(
        layer.shear_cubed, layer.buoyant_cubed + cloud_cubed, surface.ustar, karman, params, xp)
    heat_excess = _thermal_excess(velocity, surface.heat_flux, params.max_thermal_excess, params, xp)
    return layer._replace(cloud_cubed=cloud_cubed, velocity=velocity, heat_excess=xp.maximum(heat_excess, 0.0))


def _entrainment_velocity_cubed(layer, params):
    """w_m^3, what thermals and shear together bring to the top (line 607)."""
    return layer.buoyant_cubed + params.entrainment_shear * layer.shear_cubed


def _entrainment_rate(layer, theta_v, g, params, xp, gain=0.0, damping=0.0):
    """w_e, from a buoyancy flux at the top that is a fixed part of w_m^3 / h, and
    at most w_m (lines 607-611).

    Cloud makes w_m^3 larger by ``gain - w_e damping``, and the equation is solved for
    w_e. The cap stays the w_m of the surface.
    """
    velocity_cubed = _entrainment_velocity_cubed(layer, params)
    jump = xp.maximum(_jump(theta_v, layer, xp), _SMALLEST_TEMPERATURE_JUMP)
    driven = xp.maximum(velocity_cubed + gain, 0.0)
    rate = params.entrainment_ratio * theta_v[0] / g * driven / layer.height / jump
    per_velocity_cubed = params.entrainment_ratio * theta_v[0] / g / layer.height / jump
    rate = rate / xp.maximum(1.0 + per_velocity_cubed * damping, _SMALLEST_ENTRAINMENT_DAMPING)
    return xp.minimum(rate, root(velocity_cubed, _THIRD, xp))


def _limited_by_vapour(rate, q, layer, entrainment_shape, mass, rho_interface, dt, xp):
    """w_e, lowered to where no layer loses more vapour to the entrainment flux
    in ``dt`` than it holds. Not in the Fortran.

    The flux is explicit, so under a strong inversion a long step could take
    more than there is. Mixing down the gradient is implicit and cannot make
    humidity negative by itself.
    """
    drying = xp.maximum(-_jump(q, layer, xp), 0.0)
    carried = rho_interface * entrainment_shape
    nothing = xp.zeros_like(carried[:1])
    leaving = xp.concatenate([carried, nothing]) - xp.concatenate([nothing, carried])
    loss = dt * drying * leaving
    loses = loss > _NEGLIGIBLE_VAPOUR_LOSS
    allowed = xp.where(loses, mass * xp.maximum(q, 0.0) / xp.where(loses, loss, 1.0), rate)
    return xp.minimum(rate, allowed.min(axis=0))


def _layer_diffusivities(layer, remaining, z, z_lowest, surface, karman, params, xp):
    """``(heat, scalar, momentum)`` inside the layer, floored and capped (lines
    712-749): K = kappa w_s z (1 - z/h)^2 over a Prandtl number.

    ``remaining`` is 1 - z/h, 1 at the lowest layer and 0 at the top. Eddies driven
    from the cloud add kappa (h - z) (z/h)^2 (8 kappa w*^3_top (1 - z/h))^(1/3), the
    shape of the Fortran's cloud-top term.
    """
    velocity_cubed = (layer.shear_cubed
                      + params.velocity_coefficient * karman * layer.buoyant_cubed * (1.0 - remaining))
    profile = karman * root(velocity_cubed, _THIRD, xp) * z * remaining ** 2
    from_cloud = root(params.velocity_coefficient * karman * layer.cloud_cubed * remaining, _THIRD, xp)
    # The interface under the first layer above h can itself lie above h.
    profile = profile + karman * xp.maximum(layer.height - z, 0.0) * (1.0 - remaining) ** 2 * from_cloud

    # At the top of the surface layer, Pr = phi_h/phi_m + b kappa z/h.
    z_over_L = surface.richardson * surface.psim * surface.psim / surface.psih
    z_over_L = xp.minimum(xp.maximum(z_over_L, _MOST_UNSTABLE_Z_OVER_L), _LEAST_UNSTABLE_Z_OVER_L)
    z_over_L = z_over_L * layer.first_height / z_lowest * params.surface_layer_fraction
    # phi_h / phi_m, the -1/2 power over the -1/4 power; the base is above 1.
    similarity = (1.0 - _SIMILARITY_UNSTABLE * z_over_L) ** -0.25
    prandtl = similarity + params.counter_gradient_heat * karman * params.surface_layer_fraction
    prandtl = xp.maximum(xp.minimum(prandtl, _LARGEST_PRANDTL), _SMALLEST_PRANDTL)
    # For heat it is lowered by the counter-gradient term of momentum. The Fortran
    # writes 15.9 X / (1 + 4 kappa X), X = (w*/u*)^3; this is the same without
    # dividing by u*^3, and its 4 is half the velocity coefficient.
    counter_gradient = params.counter_gradient_momentum * layer.buoyant_cubed / (
        layer.shear_cubed
        + params.velocity_coefficient * _MIDDLE_OF_LAYER * karman * (layer.buoyant_cubed + layer.cloud_cubed))
    prandtl_heat = prandtl / (1.0 + counter_gradient * karman * params.surface_layer_fraction)

    above_surface_layer = xp.maximum(z - params.surface_layer_fraction * layer.height, 0.0)
    decay = xp.exp(-_PRANDTL_DECAY * (above_surface_layer / layer.height) ** 2)

    def bounded(K, smallest):
        return xp.minimum(K + smallest, params.max_diffusivity)

    return (bounded(profile / (1.0 + (prandtl_heat - 1.0) * decay), params.min_diffusivity_heat),
            bounded(profile / (1.0 + (prandtl - 1.0) * decay), params.min_diffusivity_heat),
            bounded(profile, params.min_diffusivity_momentum))


def _entrainment_zone(layer, rate, theta, z, z_interior, K_free_heat, K_free_momentum, g, params, xp):
    """``(in_zone, heat, momentum)``: where air overshoots above the top, and K
    there (lines 695-703 and 831-835, with 1039-1043 for momentum).

    K of heat is the geometric mean of the free air's and w_e dz exp(-exponent),
    dz being the distance between the two layers around the top. K of momentum is
    the geometric mean of the free air's and that K of heat.
    """
    velocity_squared = root(_entrainment_velocity_cubed(layer, params), _TWO_THIRDS, xp)
    buoyancy = g / theta[0] * _ZONE_LAPSE_RATE * layer.height
    width = xp.minimum(_ZONE_DEPTH_FRACTION * layer.height + _ZONE_VELOCITY_WEIGHT * velocity_squared / buoyancy,
                       _ZONE_LARGEST_WIDTH)
    exponent = ((z_interior - layer.height) / width) ** 2
    entrained = rate * _jump(z, layer, xp) * xp.exp(-exponent)

    def mean(K, K_free, smallest):
        return xp.minimum(xp.maximum(root(K * K_free, 0.5, xp), smallest), params.max_diffusivity)

    K_heat = mean(entrained, K_free_heat, params.min_diffusivity_heat)
    return (exponent < _ZONE_LARGEST_EXPONENT, K_heat,
            mean(K_heat, K_free_momentum, params.min_diffusivity_momentum))


def _momentum_entrainment(rate, wind_jump, ustar, xp):
    """Upward flux of momentum at the top, against the jump and no larger than
    u*^2 (lines 679-694)."""
    limit = ustar * ustar
    flux = xp.minimum(xp.maximum(-rate * wind_jump, -limit), limit)
    return xp.where(xp.abs(wind_jump) > _SMALLEST_WIND_JUMP, flux, 0.0)


def ysu_closure(heat, theta, theta_v, q, u, v, z, z_interface, surface, K_free_heat, K_free_momentum,
                mass, rho_interface, dt, g, eps_v, karman, params, counter_gradient=True, entrainment=True,
                cloud=None, Rv=None, latent_heat=None, cp=None, xp=np):
    """Depth, diffusivities and nonlocal fluxes of the columns: a ``Closure``.

    Args:
        heat: what the caller mixes as heat, in K, ``(nlev, ncol)``: dry static
            energy over c_p, or theta to repeat the Fortran. Only its jump across
            the top is used.
        theta, theta_v, q, u, v: potential temperature, virtual potential
            temperature (K), specific humidity and winds, ``(nlev, ncol)``.
        z, z_interface: heights above the ground (m) of the layers and of all
            ``nlev + 1`` interfaces.
        surface: a ``SurfaceLayer``.
        K_free_heat, K_free_momentum: diffusivity of the free air (m^2 s^-1),
            ``(nlev - 1, ncol)``. It is returned untouched, without floor or cap,
            where the layer and its entrainment zone do not reach.
        mass: kg m^-2 of each layer.
        rho_interface: density at the interior interfaces, the one the caller
            multiplies the fluxes with. ``mass`` and ``rho_interface`` serve only
            the limit on the vapour that entrainment takes.
        dt: the step (s) over which the caller applies the fluxes. It serves
            only the same limit.
        g, eps_v, karman: gravity, R_v/R_d - 1 of the condensible (negative if
            its vapour is heavier than the air), von Karman's constant.
        params: a ``YSUParams``.
        counter_gradient: return the counter-gradient fluxes of heat and
            momentum. Off, the depth and K do not change.
        entrainment: entrain through the top. Off, the free air's K also replaces
            that of the entrainment zone.
        cloud: a ``Cloud``, to add the buoyancy of cloud and radiation in convective
            columns. The depth is found with the cloud fraction of each level that
            the thermal is compared with. With no cloud and no heating the result
            is that of ``None``, bit for bit.
        Rv, latent_heat, cp: gas constant of the vapour, latent heat and heat
            capacity of the air, read only with ``cloud``.
        xp: ``numpy`` or ``jax.numpy``.

    In a column that is not convective, ``height`` is where Ri first exceeds
    ``params.stable_critical_richardson``. It is a diagnostic, and nothing here
    depends on it.
    """
    layer = _convective_layer(
        theta, theta_v, u, v, z, z_interface, surface, g, eps_v, karman, params, xp,
        lift=0.0 if cloud is None else cloud.fraction * cloud.lift)
    z_interior = z_interface[1:-1]
    interface = xp.arange(z_interior.shape[0])[:, None]
    # Interface i is Fortran's k = i + 1, and layer.top its kpbl - 1.
    inside = layer.exists & (interface < layer.top)
    above = layer.exists & (interface >= layer.top)

    # 1 - z/h, measured from the lowest layer (line 715)
    remaining = xp.clip(1.0 - (z_interior - z[0]) / (layer.height - z[0]), _SMALLEST_REMAINING_DEPTH, 1.0)
    entrainment_shape = xp.where(inside, (1.0 - remaining) ** 3, 0.0)

    heat_jump = xp.maximum(_jump(heat, layer, xp), _SMALLEST_TEMPERATURE_JUMP)
    vapour_jump = xp.minimum(_jump(q, layer, xp), 0.0)      # air from above only ever dries the layer

    gain = damping = 0.0
    if cloud is not None:
        gain, damping = buoyancy_gain_and_damping(
            cloud, heat_jump, vapour_jump, theta, q, z_interface, layer.top, surface, eps_v, Rv,
            latent_heat, cp, theta_v[0], g, params.entrainment_ratio, xp)
    rate = xp.zeros_like(layer.height)
    if entrainment:
        rate = _limited_by_vapour(
            _entrainment_rate(layer, theta_v, g, params, xp, gain, damping),
            q, layer, entrainment_shape, mass, rho_interface, dt, xp)
        rate = xp.where(layer.exists, rate, 0.0)
    if cloud is not None:
        layer = _stirred_by_cloud(layer, xp.maximum(gain - rate * damping, 0.0), surface, karman, params, xp)

    K_heat, K_scalar, K_momentum = _layer_diffusivities(
        layer, remaining, z_interior, z[0], surface, karman, params, xp)

    def upward(K, gradient, at_top):
        """Counter-gradient plus entrainment flux; ``gradient`` in units of c per m."""
        flux = at_top * entrainment_shape
        if counter_gradient:
            flux = flux + K * gradient
        return xp.where(inside, flux, 0.0)

    # Lines 466-468 and 1033. Against the wind of the lowest layer: thermals lift slow air, so
    # they bring momentum down faster than the gradient alone would.
    momentum_gradient = -(params.counter_gradient_momentum * surface.ustar ** 2 / surface.wind
                          * layer.buoyant_cubed / layer.velocity ** 4) / layer.height

    if entrainment:
        in_zone, K_zone_heat, K_zone_momentum = _entrainment_zone(
            layer, rate, theta, z, z_interior, K_free_heat, K_free_momentum, g, params, xp)
        zone = above & in_zone
        K_outside_heat = xp.where(zone, K_zone_heat, K_free_heat)
        K_outside_momentum = xp.where(zone, K_zone_momentum, K_free_momentum)
    else:
        K_outside_heat, K_outside_momentum = K_free_heat, K_free_momentum

    _, height_if_not_convective = _find_top(
        _bulk_richardson(theta_v, theta_v[0], u, v, z, surface.richardson, g, xp),
        params.stable_critical_richardson, z, xp)

    return Closure(
        height=xp.where(layer.exists, layer.height, height_if_not_convective),
        convective=layer.exists,
        entrainment_rate=rate,
        K_heat=xp.where(inside, K_heat, K_outside_heat),
        K_scalar=xp.where(inside, K_scalar, K_outside_heat),
        K_momentum=xp.where(inside, K_momentum, K_outside_momentum),
        heat=upward(K_heat, layer.heat_excess / layer.height, -rate * heat_jump),
        vapour=xp.where(inside, -rate * vapour_jump * entrainment_shape, 0.0),
        momentum_u=upward(K_momentum, momentum_gradient * u[0],
                          _momentum_entrainment(rate, _jump(u, layer, xp), surface.ustar, xp)),
        momentum_v=upward(K_momentum, momentum_gradient * v[0],
                          _momentum_entrainment(rate, _jump(v, layer, xp), surface.ustar, xp)),
    )
