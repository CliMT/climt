"""Snow over ice as a column: the heat it conducts, what melts at its top, and what that leaves.

The temperatures are on levels ``dz`` apart, the first at the base and the last at the skin. Each is the centre of a
volume, and the first and the last have half of one. climt-fv takes the implicit step. NumPy and JAX arrays, with the
levels along axis 0.
"""
from typing import Any, NamedTuple

import numpy as np
from climt_fv import column_diffusion
from sympl import get_constant

from .jax_support import array_namespace, is_jax_array
from .surface_fluxes import (
    LATENT_FLUX_CORRECTION,
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION,
    SENSIBLE_FLUX_DERIVATIVE,
)


class IceStep(NamedTuple):
    """W m^-2. The heat of the column changes by ``base_flux + applied - melt_flux``."""

    T: Any
    base_flux: Any      # upward, into the base
    melt_flux: Any      # what melts at the top, 0 where nothing does
    applied: Any        # downward, the surface flux of the solve


def ice_step(T, dz, rho_c, kappa, flux, coefficient, T_melt, dt, base_temperature=None, base_flux=None):
    """The :class:`IceStep` of ``dt`` seconds of conduction, implicit in all levels.

    ``T`` is ``(n, ncol)``, at least three levels; ``rho_c`` (J m^-3 K^-1) and ``kappa`` (W m^-1 K^-1) are
    ``(n - 1, ncol)``, between them; the others are numbers or one value per column. The surface flux is
    ``flux - coefficient (T_top_new - T_top)``, downward. The base is held at ``base_temperature`` or gets ``base_flux``.

    A top that the flux would warm above ``T_melt`` is held there and melts with the flux it neither conducts nor
    needs to warm. Both cases are solved, and ``where`` picks; on NumPy the second only if some column melts.
    """
    xp = array_namespace(T, dz, rho_c, kappa, flux, coefficient, base_temperature, base_flux)
    n = T.shape[0]
    if n < 3:
        raise ValueError("a column of ice needs at least 3 levels, got %d" % n)
    half = 0.5 * dz * rho_c
    storage = xp.concatenate([half[:1], half[:-1] + half[1:], half[-1:]])
    conductance = kappa / dz
    none = xp.zeros_like(T[:1])
    if base_temperature is None:
        lowest, first, from_below = 0, (0.0, 0.0), none + base_flux
    else:
        lowest, first, from_below = 1, (conductance[0], base_temperature), none

    def diffuse(top, last, down):
        """The levels from ``lowest`` to below ``top``, whose upper face gets ``down`` and exchanges with ``last``."""
        known = xp.concatenate([from_below, xp.zeros_like(T[lowest + 1:top]), none - down])
        return column_diffusion(T[lowest:top], storage[lowest:top], conductance[lowest:top - 1], known, dt,
                                first=first, last=last)

    def whole(new, fluxes):
        """``(T, base_flux)`` with the base level, whose half volume the heat from below also warms."""
        if base_temperature is None:
            return new, fluxes[0]
        return (xp.concatenate([none + base_temperature, new]),
                fluxes[0] + storage[0] * (base_temperature - T[0]) / dt)

    top = T[-1]
    new, fluxes = diffuse(n, (coefficient, top), flux)
    applied = -fluxes[-1]
    new, base = whole(new, fluxes)
    melting = new[-1] > T_melt
    if xp is np and not melting.any():
        return IceStep(T=new, base_flux=base, melt_flux=np.zeros_like(base), applied=applied)

    held, fluxes = diffuse(n - 1, (conductance[-1], T_melt), 0.0)
    at_melt = flux - coefficient * (T_melt - top)
    left = at_melt + fluxes[-1] - storage[-1] * (T_melt - top) / dt
    held, held_base = whole(xp.concatenate([held, none + T_melt]), fluxes)
    return IceStep(T=xp.where(melting, held, new), base_flux=xp.where(melting, held_base, base),
                   melt_flux=xp.where(melting, left, 0.0), applied=xp.where(melting, at_melt, applied))


class IceConstants(NamedTuple):
    kappa_ice: float    # W m^-1 K^-1
    kappa_snow: float
    rho_ice: float      # kg m^-3
    rho_snow: float
    c_ice: float        # J kg^-1 K^-1
    c_snow: float
    fusion: float       # J kg^-1
    T_melt: float       # K


def read_ice_constants():
    return IceConstants(
        kappa_ice=get_constant("thermal_conductivity_of_solid_phase_as_ice", "W/m/degK"),
        kappa_snow=get_constant("thermal_conductivity_of_solid_phase_as_snow", "W/m/degK"),
        rho_ice=get_constant("density_of_solid_phase_as_ice", "kg/m^3"),
        rho_snow=get_constant("density_of_solid_phase_as_snow", "kg/m^3"),
        c_ice=get_constant("heat_capacity_of_solid_phase_as_ice", "J/kg/degK"),
        c_snow=get_constant("heat_capacity_of_solid_phase_as_snow", "J/kg/degK"),
        fusion=get_constant("latent_heat_of_fusion", "J/kg"),
        T_melt=get_constant("freezing_temperature_of_liquid_phase", "degK"))


class SnowAndIce(NamedTuple):
    """What :func:`step_snow_and_ice` leaves. In columns that are not ``active`` the numbers mean nothing."""

    T: Any
    snow: Any           # m
    ice_melt: Any       # m of ice that melted at the top, once the snow was gone
    melting: Any        # whether anything melted at the top
    base_flux: Any      # W m^-2, upward into the base
    surface_flux: Any   # W m^-2, downward into the ice at its surface: the flux applied, less what melts
    top_change: Any     # K
    rho_base: Any       # kg m^-3, of the lowest layer
    rho_top: Any        # and of the highest


def step_snow_and_ice(active, T, ice, snow, flux, coefficient, constants, dt,
                      base_temperature=None, base_flux=None):
    """One step of columns with ``snow`` over ``ice`` (m), a :class:`SnowAndIce`; the arguments are :func:`ice_step`'s.

    A layer between two levels is all snow or all ice. Columns that are not ``active`` are solved on made-up ice, so
    that nothing in them can give a NaN, also in JAX's derivatives.
    """
    c = constants
    xp = array_namespace(T, ice, snow, flux, coefficient, base_temperature, base_flux)

    def safe(value, instead):
        return None if value is None else xp.where(active, value, instead)

    T, ice, snow = safe(T, c.T_melt - 10.0), safe(ice, 1.0), safe(snow, 0.0)
    layers = T.shape[0] - 1
    depth = ice + snow
    snow_level = ((1.0 - snow / depth) * (layers + 1)).astype(int) - 1
    is_snow = xp.arange(layers)[:, None] > snow_level
    rho = xp.where(is_snow, c.rho_snow, c.rho_ice)
    kappa = xp.where(is_snow, c.kappa_snow, c.kappa_ice)
    dz = depth / layers
    step = ice_step(
        T, dz, rho * xp.where(is_snow, c.c_snow, c.c_ice), kappa, safe(flux, 0.0), safe(coefficient, 0.0),
        c.T_melt, dt, safe(base_temperature, c.T_melt - 10.0), safe(base_flux, 0.0))
    melted = step.melt_flux * dt / (rho[-1] * c.fusion)
    return SnowAndIce(
        T=step.T, snow=xp.maximum(snow - melted, 0.0), ice_melt=xp.maximum(melted - snow, 0.0), melting=melted > 0.0,
        base_flux=step.base_flux, surface_flux=step.applied - step.melt_flux, top_change=step.T[-1] - T[-1],
        rho_base=rho[0], rho_top=rho[-1])


def level_heights(depth, levels):
    """Heights (m) of ``levels`` levels over the base of ice and snow ``depth`` deep, one column each."""
    xp = array_namespace(depth)
    return depth * xp.arange(levels)[:, None] / (levels - 1)


def check_height(cells, depth, largest):
    """Refuse ice and snow deeper than ``largest`` (m) in ``cells``; inside JAX's ``jit`` nothing is known yet."""
    if is_jax_array(depth):
        import jax
        if isinstance(depth, jax.core.Tracer):
            return
    if np.any(cells & (np.asarray(depth) > largest)):
        raise ValueError("Total height exceeds maximum value of {} m.".format(largest))


def surface_heat_flux(state, implicit):
    """``(flux, coefficient)``: the net downward flux at the present skin (W m^-2) and, if the skin is ``implicit``,
    minus its derivative by the skin's temperature (W m^-2 K^-1), else 0."""
    flux = (state["downwelling_shortwave_flux_in_air"][:, 0] + state["downwelling_longwave_flux_in_air"][:, 0]
            - state["upwelling_shortwave_flux_in_air"][:, 0] - state["upwelling_longwave_flux_in_air"][:, 0]
            - state["surface_upward_sensible_heat_flux"] - state["surface_upward_latent_heat_flux"])
    return flux, state[SENSIBLE_FLUX_DERIVATIVE] + state[LATENT_FLUX_DERIVATIVE] if implicit else 0.0


def flux_corrections(active, state, top_change):
    """The two corrections (W m^-2, upward) of the turbulent fluxes for a skin that changed by ``top_change`` (K),
    0 where not ``active``, also where the state has NaN."""
    xp = array_namespace(top_change, *state.values())
    return {correction: xp.where(active, state[derivative] * top_change, 0.0) for derivative, correction in (
        (SENSIBLE_FLUX_DERIVATIVE, SENSIBLE_FLUX_CORRECTION), (LATENT_FLUX_DERIVATIVE, LATENT_FLUX_CORRECTION))}
