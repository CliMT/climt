"""Condensation and rain of any condensible, as amounts and speeds.

What a dynamical core with cloud water of its own needs to know: how much vapour
condenses, how fast cloud turns into rain, and how fast rain evaporates and falls. The
functions never return a temperature. The core that owns the air
turns the amount into one, with its own heat capacities, so that its energy budget
closes.

Every function is written once, for NumPy and for JAX arrays. Constants are gathered
beforehand (``condensation_constants``, ``rain_constants``), so nothing is read from the registry at call
time and ``import climt`` stays free of JAX.
"""
from typing import NamedTuple, Optional, Tuple

import numpy as np
from sympl import get_constant

from . import raindrops
from .atmospheric_properties import reference_air
from .condensibles import _lv, get_condensible_constants, get_condensible_params
from .jax_support import array_namespace
from .saturation import SaturationParams, _rk_es_and_dlnes_dT_np, saturation_params

# Newton steps to saturation. They reach round-off for air up to three times saturated, or
# with vapour up to 3 % of the dry air at any humidity; a time step stays far inside both.
# With vapour at 10 % of the air and ten times saturated they miss 3e-5 of it.
_NEWTON_STEPS = 7

# Rain at the ground on Earth has 8e6 drops per m^3 and m of diameter at size 0 (Marshall
# and Palmer 1948), where the capillary length of water is 2.739 mm. For another planet or
# condensible the number is not known. That all drops grow with the capillary length is an
# assumption; the number then goes with its power -4.
_MARSHALL_PALMER = 8e6                      # 1/m^4
_CAPILLARY_LENGTH_OF_WATER_ON_EARTH = 2.739e-3      # m
# The rain that is fitted: kg/m2/s, and layers down to this share of the surface pressure.
_FITTED_FLUXES = np.array([.1, .3, 1., 3., 10., 30., 100.]) / 3600
_FITTED_PRESSURES = np.linspace(1., .3, 5)
_FITTED_SIZES = 150                         # of drops: the sums are then within 0.1 %
# Below this content, kg/m3, rain falls no slower: the power law would end at 0.
_LEAST_CONTENT = 1e-9


class CondensationConstants(NamedTuple):
    """The gases and the condensate, in SI units. ``latent_heat`` is that at ``t_ref``,
    the reference temperature of ``saturation``, the Rankine-Kirchhoff curve. It must be
    this curve for water too: only it agrees with constant heat capacities, and so with
    the entropy of the air."""
    r_dry: float
    cp_dry: float
    r_vap: float
    cp_vap: float
    cp_cond: float
    latent_heat: float
    t_ref: float
    saturation: SaturationParams


def kirchhoff_constants(r_dry, cp_dry, r_vap, cp_vap, cp_cond, latent_heat, t_ref, p_ref) -> CondensationConstants:
    """``CondensationConstants`` with the saturation curve that these numbers imply:
    ``p_ref`` (Pa) is the saturation pressure at ``t_ref``."""
    slope = cp_vap - cp_cond
    curve = SaturationParams(T_min=0., T_max=1., epsilon=r_dry / r_vap, is_water=False, sat_T_ref=t_ref,
                             sat_p_ref=p_ref, sat_a=slope / r_vap, sat_b=(latent_heat - slope * t_ref) / r_vap)
    return CondensationConstants(r_dry, cp_dry, r_vap, cp_vap, cp_cond, latent_heat, t_ref, curve)


def condensation_constants() -> CondensationConstants:
    """``CondensationConstants`` of the active planet and condensible."""
    cond = get_condensible_params()
    curve = saturation_params()._replace(is_water=False)
    return CondensationConstants(
        r_dry=float(get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")),
        cp_dry=float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")),
        r_vap=float(cond.RV), cp_vap=float(cond.CPV), cp_cond=float(cond.CL),
        latent_heat=float(getattr(_lv, "py_func", _lv)(curve.sat_T_ref, cond)),
        t_ref=curve.sat_T_ref, saturation=curve)


def budget_constants(constants) -> CondensationConstants:
    """``constants`` for the budget of climt's column components, in which a layer's heat is
    M (cp_dry T + L q): every heat capacity is that of dry air, and L is the constant latent
    heat of the active condensible. The saturation curve stays as it is."""
    return constants._replace(cp_vap=constants.cp_dry, cp_cond=constants.cp_dry,
                              latent_heat=float(get_condensible_constants().Lv))


def _saturation_pressure(T, constants, xp):
    """Pa, on climt's one Rankine-Kirchhoff curve."""
    curve = constants.saturation
    if xp is np:
        return _rk_es_and_dlnes_dT_np(T, curve.sat_T_ref, curve.sat_p_ref, curve.sat_a, curve.sat_b)[0]
    from .saturation_jax import rk_es_jax
    return rk_es_jax(T, curve)


def _to_saturation(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants, least, most, xp):
    """The vapour, kg/m2, that condenses until the air is saturated, kept from ``least`` to ``most``. The other
    arguments are those of ``condensing_mass``."""
    c = constants
    liquid = cloud + rain
    dry = mass - vapour - liquid
    latent = c.latent_heat - (c.cp_vap - c.cp_cond) * c.t_ref          # continued to 0 K
    less = 0. if fixed_pressure else 1.                               # enthalpy or internal energy
    of_vapour = c.cp_vap - less * c.r_vap
    capacity = dry * (c.cp_dry - less * c.r_dry) + vapour * of_vapour + liquid * c.cp_cond
    change = c.cp_cond - of_vapour                                    # of the capacity per kg condensed

    def excess(x):
        """Vapour pressure less saturation pressure, times what makes it simplest, and
        its derivative by x. It falls with x and is concave, so Newton's method lands
        beyond the solution after one step and then comes down to it without passing it."""
        # The change of temperature and not its new value: exactly none for x = 0.
        warm = T + x * (latent - change * T) / (capacity + change * x)
        by_x = (latent - change * warm) / (capacity + change * x)
        left = vapour - x
        e_s = _saturation_pressure(warm, c, xp)
        e_by_x = e_s * (c.saturation.sat_b / warm + c.saturation.sat_a) / warm * by_x
        if fixed_pressure:                                            # times R of the layer's gas
            return (left * c.r_vap * (p - e_s) - e_s * dry * c.r_dry,
                    -c.r_vap * (p - e_s) - e_by_x * (left * c.r_vap + dry * c.r_dry))
        return (left * c.r_vap * warm / depth - e_s,
                (left * by_x - warm) * c.r_vap / depth - e_by_x)

    x = xp.zeros_like(vapour)
    for _ in range(_NEWTON_STEPS):
        f, slope = excess(x)
        x = xp.clip(x - f / slope, least, most)
    return x


def condensing_mass(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants):
    """The vapour, kg/m2, that must condense in each layer until its air is saturated.

    Below 0 it is cloud that evaporates, until the air is saturated or the cloud is
    gone. Rain neither forms nor evaporates here. Cloud below zero counts as none.

    Args:
        mass: of everything in the layer, kg/m2, as are the three waters
            ``vapour``, ``cloud`` and ``rain``.
        T: temperature, K.
        p: pressure, Pa; read only if ``fixed_pressure``.
        depth: of the layer, m; read only if not ``fixed_pressure``.
        fixed_pressure: True if the layer keeps its pressure and its enthalpy (a
            hydrostatic core), False if it keeps its volume and its internal energy.
        constants: ``CondensationConstants``.

    The condensate has no volume and the enthalpy cp_cond T less a constant, so the
    temperature after a given amount is explicit, and only the amount is sought.
    """
    xp = array_namespace(mass, vapour, cloud, rain, T, p, depth, *constants[:-1], *constants.saturation)
    least = -xp.maximum(cloud, 0.)
    return _to_saturation(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants,
                          least, xp.maximum(vapour, least), xp)


def saturating_mass(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants):
    """The vapour, kg/m2 and not below 0, that can evaporate into each layer until its air is
    saturated, however much liquid there is. Its heat comes from the layer. The arguments are
    those of ``condensing_mass``. In air so hot that the liquid would boil it may be less than
    what saturates, never more."""
    xp = array_namespace(mass, vapour, cloud, rain, T, p, depth, *constants[:-1], *constants.saturation)
    return -_to_saturation(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants, -np.inf, 0., xp)


class RainParams(NamedTuple):
    """The numbers of the rain that no drop physics gives.

    ``merging`` (1/s) and ``threshold`` (kg of cloud per kg of air): cloud above the
    threshold turns into rain at this rate by itself. They are those of Klemp and
    Wilhelmson (1978, J. Atmos. Sci. 35, 1070-1096), equation 2.13a, as the routine
    kessler.f90 of DCMIP 2016 has and cites them; the paper itself was not at hand. Off
    Earth they are a guess.

    ``drops_per_length`` (1/m^4): number of drops per volume and diameter at size 0; None
    scales Earth's by the capillary length."""
    merging: float = 1e-3
    threshold: float = 1e-3
    drops_per_length: Optional[float] = None


class RainFit(NamedTuple):
    """Fits factor * content^a * density^b to sums over a spectrum of drops, as (factor,
    a, b); content and density of the air in kg/m3. ``evaporation`` is per unit of
    subsaturation and times the sum of the two resistances; ``swept`` is the share of the
    cloud that rain sweeps up per second, if every cloud drop in its way sticks."""
    fall_speed: Tuple[float, float, float]
    evaporation: Tuple[float, float, float]
    swept: Tuple[float, float, float]
    number: float                           # of drops per volume and diameter at size 0, 1/m^4


class RainConstants(NamedTuple):
    """All that ``rain_rates`` needs beside ``CondensationConstants``."""
    drops: raindrops.DropConstants
    fit: RainFit
    params: RainParams


def fit_rain(constants, drops, params, surface_pressure, surface_temperature) -> RainFit:
    """Solve drops of all sizes in five layers of a dry adiabat and fit their sums; takes
    a second or so.

    Args:
        constants: ``CondensationConstants``.
        drops: ``raindrops.DropConstants``.
        params: ``RainParams``.
        surface_pressure: Pa.
        surface_temperature: K.
    """
    c, number = constants, params.drops_per_length
    if number is None:
        length = raindrops.capillary_length(surface_pressure / (c.r_dry * surface_temperature), drops)
        number = _MARSHALL_PALMER * (_CAPILLARY_LENGTH_OF_WATER_ON_EARTH / length) ** 4
    rows = []
    for share in _FITTED_PRESSURES:
        p, T = share * surface_pressure, surface_temperature * share ** (c.r_dry / c.cp_dry)
        density = p / (c.r_dry * T)
        sizes = raindrops.drops_of_all_sizes(density, raindrops.diffusivity(p, T, drops), drops,
                                             _FITTED_SIZES)
        for flux in _FITTED_FLUXES:
            sums = raindrops.rain_sums(flux, number, sizes)
            rows.append((sums.content, density, sums.fall_speed, sums.evaporation, sums.swept))
    content, density, *values = np.log(np.array(rows).T)
    known = np.stack([np.ones_like(content), content, density], axis=1)

    def powers(y):
        factor, a, b = np.linalg.lstsq(known, y, rcond=None)[0]
        return float(np.exp(factor)), float(a), float(b)

    return RainFit(*map(powers, values), number=float(number))


def rain_constants(params=RainParams()) -> RainConstants:
    """``RainConstants`` of the active planet and condensible. Raises
    ``ConstantNotFoundError`` if the planet's profile lacks a property of its air."""
    drops = raindrops.drop_constants()
    return RainConstants(drops, fit_rain(condensation_constants(), drops, params, *reference_air()), params)


def _power(content, density, fit, xp):
    """A fit, and 0 without rain. The power has no finite slope at 0, and ``jax.grad``
    takes that of both branches of a ``where``, so it is never taken of 0."""
    factor, by_content, by_density = fit
    none = content <= 0
    return xp.where(none, 0., factor * xp.where(none, 1., content) ** by_content * density ** by_density)


def fall_speed_power(density, rain_constants):
    """(factor, exponent, least): the fall speed of ``rain_rates`` in air of ``density`` (kg/m3) as
    factor * max(content, least)^exponent, in m/s, with the content of rain in kg/m3."""
    factor, by_content, by_density = rain_constants.fit.fall_speed
    return factor * density**by_density, by_content, _LEAST_CONTENT


def rain_rates(vapour, cloud, rain, T, p, density, constants, rain_constants):
    """How fast cloud turns into rain, and how fast rain evaporates and falls.

    Args:
        vapour, cloud, rain: contents, kg/m3. Below zero they count as none.
        T: temperature, K.
        p: pressure, Pa.
        density: of the air, kg/m3.
        constants: ``CondensationConstants``.
        rain_constants: ``RainConstants``.

    Returns:
        Cloud that turns into rain and rain that evaporates, kg/m3/s, and the fall speed
        of the rain, m/s. The rates are those of this moment: whoever holds them over a
        time step must see that no more water goes than there is.
    """
    c, (drops, fit, params) = constants, rain_constants
    xp = array_namespace(vapour, cloud, rain, T, p, density, *c[:-1], *c.saturation, *drops, *fit.fall_speed,
                         *fit.evaporation, *fit.swept, params.merging, params.threshold)
    there = xp.maximum(cloud, 0.)
    turned = (params.merging * xp.maximum(there - params.threshold * density, 0.)
              + _power(rain, density, fit.swept, xp) * there)

    e_s = _saturation_pressure(T, c, xp)
    latent = c.latent_heat + (c.cp_vap - c.cp_cond) * (T - c.t_ref)
    resistance = (raindrops.heat_resistance(T, latent, drops)
                  + raindrops.vapour_resistance(T, e_s, raindrops.diffusivity(p, T, drops), drops))
    deficit = xp.clip(1. - vapour * c.r_vap * T / e_s, 0., 1.)
    back = deficit * _power(rain, density, fit.evaporation, xp) / resistance

    return turned, back, _power(xp.maximum(rain, _LEAST_CONTENT), density, fit.fall_speed, xp)
