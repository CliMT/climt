"""Bare-soil visible and near-infrared surface albedos (BEST Eqs 5.5-5.8)."""

import numpy as np
from sympl import DiagnosticComponent


class BareSoilAlbedo(DiagnosticComponent):
    """Diagnose bare-soil direct/diffuse shortwave and near-infrared albedos.

    Computes the surface wetness ``W = soil_liquid_water_content[-1] / soil_porosity``
    from the top soil node (last index along ``soil_interface_levels``), then
    evaluates the BEST bare-soil albedo relations (Eqs 5.5-5.8):

    * ``visible = albedo_of_wet_soil + 0.06 * (1 - W)``
    * ``near_infrared = 2 * visible``

    and assigns both direct and diffuse shortwave albedos to ``visible`` and
    both direct and diffuse near-infrared albedos to ``near_infrared``.
    """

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
        wet_albedo = np.asarray(state["albedo_of_wet_soil"], dtype=np.float64)
        porosity = np.asarray(state["soil_porosity"], dtype=np.float64)
        top_liquid = np.asarray(
            state["soil_liquid_water_content"][-1], dtype=np.float64
        )
        wetness = top_liquid / porosity
        visible = wet_albedo + 0.06 * (1.0 - wetness)
        near_infrared = 2.0 * visible
        return {
            "surface_albedo_for_direct_shortwave": visible,
            "surface_albedo_for_diffuse_shortwave": visible.copy(),
            "surface_albedo_for_direct_near_infrared": near_infrared,
            "surface_albedo_for_diffuse_near_infrared": near_infrared.copy(),
        }
