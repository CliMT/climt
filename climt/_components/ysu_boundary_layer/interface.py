"""What the YSU boundary layers read from the state and write to it.

One place, so that one can replace the other in a column, under
``CoupledSurface`` or in the GFS core.
"""
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
)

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
SURFACE_FLUX_MODES = ('bulk', 'external', None)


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


def component_properties(owner, surface_fluxes, diagnostics, extra_inputs):
    """``(inputs, own_diagnostics, exposed)`` of the component ``owner``.

    ``owner`` is the component being built, with its ``output_properties``
    already set. ``diagnostics`` is its list of ``DiagnosticComponent``s and
    ``extra_inputs`` the properties of the inputs only it reads (tracers,
    clouds). ``own_diagnostics`` are what the component itself reports,
    ``exposed`` what its list reports through it.
    """
    if surface_fluxes not in SURFACE_FLUX_MODES:
        raise ValueError(
            "surface_fluxes must be 'bulk', 'external' or None, got %r"
            % (surface_fluxes,))
    own_inputs = {**_INPUT_PROPERTIES, **extra_inputs}
    own_diagnostics = dict(_DIAGNOSTIC_PROPERTIES)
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
