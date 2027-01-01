"""Saturation vapour pressure and specific humidity of the active condensible.

For water these are the Huang (2018, J. Appl. Meteor. Climatol. 57, 1265) fits
over liquid and over ice, mixed linearly in a liquid fraction that goes from 0
at ``T_min`` to 1 at ``T_max``. For any other condensible they are its own
Rankine-Kirchhoff curve (``_rk_es_and_dlnes_dT``), for both phases.

SimCloud, HuangCondensation, SundqvistCondensation, the surface models and
SurfaceSpecificHumidity all read them from here, so that every component sees
the same saturation humidity. The JAX twins are in ``saturation_jax.py``.

Temperatures are in K, pressures in Pa and humidities in kg/kg. The water fits
take the temperature in deg C, floored at -100 C so that they don't blow up.
Where ``p - (1 - epsilon) e_s`` falls below 1 Pa it is floored at 1 Pa, so the
humidity doesn't change sign at very low pressure.
"""
from typing import NamedTuple

import numpy as np
from sympl import get_constant

from .backend import jit_compile, jitable, prange
from .condensibles import _rk_es_and_dlnes_dT, get_condensible_constants

# The pure-Python body of the Rankine-Kirchhoff curve takes arrays.
_rk_es_and_dlnes_dT_np = getattr(_rk_es_and_dlnes_dT, "py_func", _rk_es_and_dlnes_dT)


class SaturationParams(NamedTuple):
    """What the saturation functions read.

    ``T_min`` and ``T_max`` (K) bound the liquid-ice ramp; ``epsilon`` is
    R_d / R_v. The ``sat_*`` fields are the Rankine-Kirchhoff curve, read only
    when ``is_water`` is False. ``SimCloudParams`` and ``CondensationParams``
    carry the same fields and can be passed in its place.
    """
    T_min: float
    T_max: float
    epsilon: float
    is_water: bool = True
    sat_T_ref: float = 0.0
    sat_p_ref: float = 0.0
    sat_a: float = 0.0
    sat_b: float = 0.0


def saturation_params(T_min=None, T_max=None) -> SaturationParams:
    """``SaturationParams`` of the active condensible and planet.

    ``T_min`` and ``T_max`` default to the condensible's homogeneous freezing
    temperature and 1/8 of the way from it to the freezing point (-40 C and
    -5 C for water), as in SimCloud.
    """
    cc = get_condensible_constants()
    rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    if cc.is_water:
        rv = get_constant("gas_constant_of_water_vapor", "J kg^-1 K^-1")
    else:
        rv = cc.Rv
    return SaturationParams(
        T_min=cc.T_min if T_min is None else T_min,
        T_max=cc.T_max if T_max is None else T_max,
        epsilon=rd / rv,
        is_water=cc.is_water,
        sat_T_ref=cc.sat_T_ref,
        sat_p_ref=cc.sat_p_ref,
        sat_a=cc.sat_a,
        sat_b=cc.sat_b,
    )


# ---- Huang's water fits: plain bodies take arrays, compiled ones scalars -------

def _es_liquid(tc):
    return np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57


def _es_ice(tc):
    return np.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0


@jitable
def huang_dlnes_liquid(tc):
    """d ln e_s / dT of ``huang_es_liquid``, 1/K, from deg C, also on arrays.
    Where the fit is held at its floor the caller takes 0."""
    return 4924.99 / (tc + 237.1) ** 2 - 1.57 / (tc + 105.0)


@jitable
def huang_dlnes_ice(tc):
    """d ln e_s / dT of ``huang_es_ice``, 1/K, from deg C, also on arrays.
    Where the fit is held at its floor the caller takes 0."""
    return 6545.8 / (tc + 278.0) ** 2 - 2.0 / (tc + 868.0)


#: Saturation vapour pressure over liquid water, Pa, from deg C (floored).
huang_es_liquid = jit_compile(cache=True)(_es_liquid)
#: Saturation vapour pressure over ice, Pa, from deg C (floored).
huang_es_ice = jit_compile(cache=True)(_es_ice)


@jit_compile(cache=True)
def huang_es(tc, lf):
    """Mixed-phase saturation vapour pressure, Pa, from temperature in deg C
    (already floored) and liquid fraction ``lf``."""
    return lf * huang_es_liquid(tc) + (1.0 - lf) * huang_es_ice(tc)


@jit_compile(cache=True)
def saturation_es(T, lf, params):
    """Saturation vapour pressure, Pa, at T (K): Huang's fits with liquid
    fraction ``lf``, or the condensible's own curve (``lf`` unused)."""
    if params.is_water:
        return huang_es(max(T - 273.15, -100.0), lf)
    return _rk_es_and_dlnes_dT(T, params.sat_T_ref, params.sat_p_ref,
                               params.sat_a, params.sat_b)[0]


@jit_compile(cache=True)
def huang_q_sat_and_slope(T, p, params):
    """Saturation specific humidity (kg/kg) and its derivative in T (kg/kg/K),
    for one temperature (K) and pressure (Pa).

    The derivative includes the slope of the liquid-ice ramp. Below -100 C the
    water fits are held at -100 C, so their slope there is 0. For another
    condensible there is one curve for both phases, so no ramp term."""
    if not params.is_water:
        es, dlnes = _rk_es_and_dlnes_dT(
            T, params.sat_T_ref, params.sat_p_ref, params.sat_a, params.sat_b)
        denom = p - (1.0 - params.epsilon) * es
        if denom < 1.0:
            return params.epsilon * es, params.epsilon * es * dlnes
        return params.epsilon * es / denom, params.epsilon * p * es * dlnes / denom ** 2
    tc = T - 273.15
    floored = tc < -100.0
    if floored:
        tc = -100.0

    span = params.T_max - params.T_min
    f = (T - params.T_min) / span
    df = 1.0 / span
    if f <= 0.0:
        f, df = 0.0, 0.0
    elif f >= 1.0:
        f, df = 1.0, 0.0

    es_w = huang_es_liquid(tc)
    es_i = huang_es_ice(tc)

    if floored:
        dlnes_w, dlnes_i = 0.0, 0.0
    else:
        dlnes_w = huang_dlnes_liquid(tc)
        dlnes_i = huang_dlnes_ice(tc)

    es = f * es_w + (1.0 - f) * es_i
    des_dT = f * es_w * dlnes_w + (1.0 - f) * es_i * dlnes_i + df * (es_w - es_i)

    denom = p - (1.0 - params.epsilon) * es
    if denom < 1.0:
        return params.epsilon * es, params.epsilon * des_dT
    return params.epsilon * es / denom, params.epsilon * p * des_dT / denom ** 2


@jit_compile(cache=True, parallel=True)
def huang_q_sat_and_slope_array(T, p, params):
    """``huang_q_sat_and_slope`` at every point of two 2-D float arrays of one shape."""
    q_sat, slope = np.empty(T.shape), np.empty(T.shape)
    for j in prange(T.shape[1]):
        for i in range(T.shape[0]):
            q_sat[i, j], slope[i, j] = huang_q_sat_and_slope(T[i, j], p[i, j], params)
    return q_sat, slope


def huang_q_sat(temperature, air_pressure, params):
    """Saturation specific humidity, kg/kg, on arrays.

    Args:
        temperature: K.
        air_pressure: Pa, broadcastable against ``temperature``.
        params: ``SaturationParams`` (or ``SimCloudParams``,
            ``CondensationParams``).

    Returns:
        An array of the broadcast shape.
    """
    if not params.is_water:
        es, _ = _rk_es_and_dlnes_dT_np(np.asarray(temperature, dtype=float),
                                       params.sat_T_ref, params.sat_p_ref,
                                       params.sat_a, params.sat_b)
        denom = np.maximum(air_pressure - (1.0 - params.epsilon) * es, 1.0)
        return params.epsilon * es / denom
    tc = np.maximum(temperature - 273.15, -100.0)
    liquid_fraction = np.clip((temperature - params.T_min) / (params.T_max - params.T_min),
                              0.0, 1.0)
    es = liquid_fraction * _es_liquid(tc) + (1.0 - liquid_fraction) * _es_ice(tc)
    denom = np.maximum(air_pressure - (1.0 - params.epsilon) * es, 1.0)
    return params.epsilon * es / denom
