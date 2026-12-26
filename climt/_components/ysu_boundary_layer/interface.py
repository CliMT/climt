"""What the YSU boundary layers share: the state they read and write, the
constants, and the surface as the scheme sees it.

One place, so that one can replace the other in a column, under
``CoupledSurface`` or in the GFS core.
"""
from typing import NamedTuple

from sympl import get_constant

from ..._core.condensibles import get_condensible_constants
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
)
from ..._core.surface_fluxes import bulk_fluxes
from ..stable_boundary_layer.drag import LouisDrag

#: Fluxes between layers, on interface levels. At the ground they are the
#: surface's fluxes and stress, at the top they are zero.
SENSIBLE_FLUX = 'upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing'
VAPOUR_FLUX = 'upward_water_vapor_flux_in_air_due_to_boundary_layer_mixing'
EASTWARD_FLUX = 'downward_eastward_momentum_flux_in_air_due_to_boundary_layer_mixing'
NORTHWARD_FLUX = 'downward_northward_momentum_flux_in_air_due_to_boundary_layer_mixing'

DRAG_MOMENTUM = 'surface_drag_coefficient_for_momentum_in_air'
DRAG_HEAT = 'surface_drag_coefficient_for_heat_in_air'
SURFACE_HEAT_FLUXES = (
    'surface_upward_sensible_heat_flux', 'surface_upward_latent_heat_flux')
#: Radiative heating, which both components read in K s^-1 where they see cloud.
SHORTWAVE_HEATING = 'air_temperature_tendency_from_shortwave'
LONGWAVE_HEATING = 'air_temperature_tendency_from_longwave'
SURFACE_FLUX_MODES = ('bulk', 'external', None)

#: m s^-1. The scheme divides by u*^3, and its momentum counter-gradient under
#: a cooling cloud top grows as 1/u*^2, so u* must not go to zero with the drag
#: coefficient (``FriersonDrag``'s does over a very stable surface).
SMALLEST_FRICTION_VELOCITY = 0.01
#: Stand-ins for zero drag coefficients where the scheme divides by them.
_SMALLEST_MOMENTUM_COEFFICIENT = 1e-20
_SMALLEST_HEAT_COEFFICIENT = 1e-30


def _on(levels, units):
    return {'dims': [levels, '*'], 'units': units}


def _surface(units):
    return {'dims': ['*'], 'units': units}


OUTPUT_PROPERTIES = {
    'air_temperature': _on('mid_levels', 'degK'),
    'specific_humidity': _on('mid_levels', 'kg/kg'),
    'northward_wind': _on('mid_levels', 'm s^-1'),
    'eastward_wind': _on('mid_levels', 'm s^-1'),
}

_INPUT_PROPERTIES = {
    **OUTPUT_PROPERTIES,
    'air_pressure': _on('mid_levels', 'Pa'),
    'air_pressure_on_interface_levels': _on('interface_levels', 'Pa'),
    'surface_air_pressure': _surface('Pa'),
    'surface_temperature': _surface('degK'),
    'surface_specific_humidity': _surface('kg/kg'),
    DRAG_MOMENTUM: _surface('dimensionless'),
    DRAG_HEAT: _surface('dimensionless'),
}

_DIAGNOSTIC_PROPERTIES = {
    'surface_downward_northward_stress': _surface('Pa'),
    'surface_downward_eastward_stress': _surface('Pa'),
    'boundary_layer_height': _surface('m'),
    SENSIBLE_FLUX: _on('interface_levels', 'W m^-2'),
    VAPOUR_FLUX: _on('interface_levels', 'kg m^-2 s^-1'),
    EASTWARD_FLUX: _on('interface_levels', 'N m^-2'),
    NORTHWARD_FLUX: _on('interface_levels', 'N m^-2'),
}


HEATING_PROPERTIES = {name: _on('mid_levels', 'degK s^-1') for name in (SHORTWAVE_HEATING, LONGWAVE_HEATING)}


def component_properties(owner, surface_fluxes, diagnostics, extra_inputs, extra_diagnostics=()):
    """``(inputs, own_diagnostics, exposed)`` of the component ``owner``.

    ``owner`` is the component being built, with its ``output_properties``
    already set. ``diagnostics`` is its list of ``DiagnosticComponent``s and
    ``extra_inputs`` the properties of the inputs only it reads (tracers,
    clouds); ``extra_diagnostics`` those of the diagnostics only it reports.
    ``own_diagnostics`` are what the component itself reports, ``exposed``
    what its list reports through it.
    """
    if surface_fluxes not in SURFACE_FLUX_MODES:
        raise ValueError(
            "surface_fluxes must be 'bulk', 'external' or None, got %r"
            % (surface_fluxes,))
    own_inputs = {**_INPUT_PROPERTIES, **extra_inputs}
    own_diagnostics = {**_DIAGNOSTIC_PROPERTIES, **dict(extra_diagnostics)}
    heat_fluxes = {name: _surface('W m^-2') for name in SURFACE_HEAT_FLUXES}
    if surface_fluxes == 'bulk':
        own_diagnostics.update(heat_fluxes)
    elif surface_fluxes == 'external':
        own_inputs.update(heat_fluxes)
    inputs, exposed = merge_diagnostic_properties(
        own_inputs, diagnostics,
        parent_outputs={**own_diagnostics, **owner.output_properties},
        list_supplied=LIST_SUPPLIED_QUANTITIES,
        parent_name=type(owner).__name__,
    )
    return inputs, own_diagnostics, exposed


def drag_list(diagnostics, gustiness):
    """The component's list of diagnostics: the caller's, or ``LouisDrag``."""
    if not gustiness > 0.0:
        raise ValueError(
            "gustiness must be positive (calm air divides by it), got %r"
            % (gustiness,))
    return [LouisDrag(gustiness=gustiness)] if diagnostics is None else list(diagnostics)


class Constants(NamedTuple):
    """Physical constants, read when a component is built."""

    Rd: float
    Cp: float
    g: float
    karman: float
    Rv: float       # of the active condensible, like the three below
    Lv: float
    rho_l: float    # density of its liquid
    eps_v: float    # Rv / Rd - 1


def read_constants():
    condensible = get_condensible_constants()
    Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
    return Constants(
        Rd=Rd,
        Cp=get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'),
        g=get_constant('gravitational_acceleration', 'm s^-2'),
        karman=get_constant('von_karman_constant', 'dimensionless'),
        Rv=condensible.Rv,
        Lv=condensible.Lv,
        rho_l=(get_constant('density_of_liquid_water', 'kg m^-3')
               if condensible.is_water else condensible.rho_l),
        eps_v=condensible.Rv / Rd - 1.0,
    )


class Friction(NamedTuple):
    c_m: object      # the momentum coefficient, never zero
    stress: object   # u*^2, m^2 s^-2, with u* at least SMALLEST_FRICTION_VELOCITY
    psim: object     # kappa / sqrt(C_m)
    psih: object     # kappa sqrt(C_m) / C_h


def friction_scales(c_m, c_h, wind, karman, xp):
    """u*^2 and the two profile functions that go with the drag coefficients
    and the gusty ``wind``, safe to divide by."""
    c_m = xp.maximum(c_m, _SMALLEST_MOMENTUM_COEFFICIENT)
    c_h = xp.maximum(c_h, _SMALLEST_HEAT_COEFFICIENT)
    stress = xp.maximum(c_m * wind * wind, SMALLEST_FRICTION_VELOCITY ** 2)
    root_c_m = xp.sqrt(stress) / wind
    return Friction(c_m, stress, karman / root_c_m, karman * root_c_m / c_h)


def surface_heat_fluxes(surface_fluxes, field, z_lowest, wind, constants, xp):
    """Upward sensible and latent heat fluxes (W m^-2) at the start of the step.

    ``field(name)`` gives an input or a diagnostic of the component's list."""
    if surface_fluxes is None:
        return xp.zeros_like(wind), xp.zeros_like(wind)
    if surface_fluxes == 'external':
        return tuple(field(name) for name in SURFACE_HEAT_FLUXES)
    T, q, p = (field(name)[0] for name in ('air_temperature', 'specific_humidity', 'air_pressure'))
    fluxes = bulk_fluxes(
        wind_speed=wind,
        surface_temperature=field('surface_temperature'),
        # Dry static energy over c_p, as in StableBoundaryLayer.
        air_temperature=T + constants.g * z_lowest / constants.Cp,
        surface_specific_humidity=field('surface_specific_humidity'),
        air_specific_humidity=q,
        air_density=p / (constants.Rd * (1.0 + constants.eps_v * q) * T),
        bulk_coefficient=field(DRAG_HEAT),
        latent_heat=constants.Lv,
        heat_capacity=constants.Cp,
        liquid_density=constants.rho_l,
    )
    return fluxes['sensible_heat_flux'], fluxes['latent_heat_flux']
