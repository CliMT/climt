"""Bare-soil visible and near-infrared surface albedos (BEST Eqs 5.5-5.8)."""

import numpy as np
from sympl import DiagnosticComponent

from climt._core.jax_support import array_namespace, numpy_unless_declared


class BareSoilAlbedo(DiagnosticComponent):
    """Diagnose bare-soil direct/diffuse shortwave and near-infrared albedos.

    Computes the surface wetness ``W = soil_liquid_water_content[-1] / soil_porosity``
    from the top soil node (last index along ``soil_interface_levels``), then
    evaluates the BEST bare-soil albedo relations (Eqs 5.5-5.8):

    * ``visible = albedo_of_wet_soil + 0.06 * (1 - W)``
    * ``near_infrared = 2 * visible``

    and assigns both direct and diffuse shortwave albedos to ``visible`` and
    both direct and diffuse near-infrared albedos to ``near_infrared``.

    Runs on JAX when any state value is a ``jax.Array`` (64-bit required).
    """

    has_jax_kernel = True

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        numpy_unless_declared(cls)

    input_properties = {
        "albedo_of_wet_soil": {"dims": ["*"], "units": "dimensionless"},
        "soil_porosity": {"dims": ["*"], "units": "dimensionless"},
        "soil_liquid_water_content": {
            "dims": ["soil_interface_levels", "*"],
            "units": "m^3/m^3",
        },
    }

    diagnostic_properties = {
        "surface_albedo_for_direct_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_direct_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def array_call(self, state):
        xp = array_namespace(*state.values())

        def field(name, at=...):
            return xp.asarray(state[name][at], dtype=np.float64)

        wetness = field("soil_liquid_water_content", -1) / field("soil_porosity")
        visible = field("albedo_of_wet_soil") + 0.06 * (1.0 - wetness)
        near_infrared = 2.0 * visible
        return {
            "surface_albedo_for_direct_shortwave": visible,
            "surface_albedo_for_diffuse_shortwave": visible.copy(),
            "surface_albedo_for_direct_near_infrared": near_infrared,
            "surface_albedo_for_diffuse_near_infrared": near_infrared.copy(),
        }
