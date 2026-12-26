"""Condensation and rain of any condensible, as amounts and speeds.

What a dynamical core with cloud water of its own needs to know: how much vapour
condenses. The functions never return a temperature. The core that owns the air
turns the amount into one, with its own heat capacities, so that its energy budget
closes.

Every function is written once, for NumPy and for JAX arrays. Constants are gathered
beforehand (``condensation_constants``), so nothing is read from the registry at call
time and ``import climt`` stays free of JAX.
"""
from typing import NamedTuple

import numpy as np
from sympl import get_constant

from .condensibles import _lv, get_condensible_params
from .jax_support import is_jax_array, require_x64
from .saturation import SaturationParams, _rk_es_and_dlnes_dT_np, saturation_params

# Newton steps to saturation: enough for round-off from any start (tests).
_NEWTON_STEPS = 7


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


def _namespace(*arrays):
    """``jax.numpy`` if any of ``arrays`` is a JAX array, else NumPy."""
    if not any(map(is_jax_array, arrays)):
        return np
    require_x64(*arrays)
    import jax.numpy as jnp
    return jnp


def _saturation_pressure(T, constants, xp):
    """Pa, on climt's one Rankine-Kirchhoff curve."""
    curve = constants.saturation
    if xp is np:
        return _rk_es_and_dlnes_dT_np(T, curve.sat_T_ref, curve.sat_p_ref, curve.sat_a, curve.sat_b)[0]
    from .saturation_jax import rk_es_jax
    return rk_es_jax(T, curve)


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
    c = constants
    xp = _namespace(mass, vapour, cloud, rain, T, p, depth, *c[:-1], *c.saturation)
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
        e_by_x = e_s * (latent + (c.cp_vap - c.cp_cond) * warm) / (c.r_vap * warm**2) * by_x
        if fixed_pressure:                                            # times R of the layer's gas
            return (left * c.r_vap * (p - e_s) - e_s * dry * c.r_dry,
                    -c.r_vap * (p - e_s) - e_by_x * (left * c.r_vap + dry * c.r_dry))
        return (left * c.r_vap * warm / depth - e_s,
                (left * by_x - warm) * c.r_vap / depth - e_by_x)

    least = -xp.maximum(cloud, 0.)
    most = xp.maximum(vapour, least)
    x = xp.zeros_like(vapour)
    for _ in range(_NEWTON_STEPS):
        f, slope = excess(x)
        x = xp.clip(x - f / slope, least, most)
    return x
