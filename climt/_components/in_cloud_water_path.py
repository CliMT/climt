"""Cloud-optics adapter converting grid-mean condensate into RRTMG in-cloud water paths."""
import numpy as np
from sympl import DiagnosticComponent, get_constant


class InCloudWaterPath(DiagnosticComponent):
    """
    Convert grid-mean cloud liquid and ice mixing ratios and cloud area fraction
    into the in-cloud liquid and ice water paths expected by RRTMG.

    RRTMG (both McICA and non-McICA modes) expects **in-cloud** water paths and
    applies the cloud area fraction internally. For layers with cloud fraction
    ``b >= min_cloud_fraction``::

        LWP = (max(q_c, 0) / b) * dp / g
        IWP = (max(q_i, 0) / b) * dp / g

    Layers with ``b < min_cloud_fraction`` receive zero water path to avoid
    amplifying small condensate values by ``1 / b``; the column-integrated mass
    of any positive condensate in those layers is reported in
    ``radiatively_ignored_condensate_path``.
    """

    input_properties = {
        "cloud_liquid_water_mixing_ratio": {
            "dims": ["mid_levels", "*"],
            "units": "kg/kg",
        },
        "cloud_ice_mixing_ratio": {
            "dims": ["mid_levels", "*"],
            "units": "kg/kg",
        },
        "cloud_area_fraction_in_atmosphere_layer": {
            "dims": ["mid_levels", "*"],
            "units": "dimensionless",
        },
        "air_pressure_on_interface_levels": {
            "dims": ["interface_levels", "*"],
            "units": "Pa",
        },
    }

    diagnostic_properties = {
        "mass_content_of_cloud_liquid_water_in_atmosphere_layer": {
            "dims": ["mid_levels", "*"],
            "units": "kg m^-2",
        },
        "mass_content_of_cloud_ice_in_atmosphere_layer": {
            "dims": ["mid_levels", "*"],
            "units": "kg m^-2",
        },
        "cloud_water_droplet_radius": {
            "dims": ["mid_levels", "*"],
            "units": "micrometer",
        },
        "cloud_ice_particle_size": {
            "dims": ["mid_levels", "*"],
            "units": "micrometer",
        },
        "radiatively_ignored_condensate_path": {
            "dims": ["*"],
            "units": "kg m^-2",
        },
    }

    def __init__(self, min_cloud_fraction=1e-4, reff_liq=14.0, reff_ice=25.0, **kwargs):
        if min_cloud_fraction <= 0.0:
            raise ValueError("min_cloud_fraction must be positive")
        self._min_cf = float(min_cloud_fraction)
        self._reff_liq = float(reff_liq)
        self._reff_ice = float(reff_ice)
        self._g = float(get_constant("gravitational_acceleration", "m/s^2"))
        super(InCloudWaterPath, self).__init__(**kwargs)

    def array_call(self, state):
        q_c = np.asarray(state["cloud_liquid_water_mixing_ratio"], dtype=np.float64)
        q_i = np.asarray(state["cloud_ice_mixing_ratio"], dtype=np.float64)
        b = np.asarray(state["cloud_area_fraction_in_atmosphere_layer"], dtype=np.float64)
        p_int = np.asarray(state["air_pressure_on_interface_levels"], dtype=np.float64)

        dp = np.abs(np.diff(p_int, axis=0))
        qc = np.maximum(q_c, 0.0)
        qi = np.maximum(q_i, 0.0)

        cloudy = b >= self._min_cf
        safe_b = np.where(cloudy, b, 1.0)
        lwp = np.where(cloudy, (qc / safe_b) * dp / self._g, 0.0)
        iwp = np.where(cloudy, (qi / safe_b) * dp / self._g, 0.0)
        ignored = np.sum(np.where(cloudy, 0.0, (qc + qi) * dp / self._g), axis=0)

        return {
            "mass_content_of_cloud_liquid_water_in_atmosphere_layer": lwp,
            "mass_content_of_cloud_ice_in_atmosphere_layer": iwp,
            "cloud_water_droplet_radius": np.full_like(q_c, self._reff_liq),
            "cloud_ice_particle_size": np.full_like(q_i, self._reff_ice),
            "radiatively_ignored_condensate_path": ignored,
        }
