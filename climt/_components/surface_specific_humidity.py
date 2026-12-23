import numpy as np
from sympl import DiagnosticComponent

from .._core.jax_support import is_jax_array, require_x64
from .simcloud.component import SimCloud, huang_q_sat


class SurfaceSpecificHumidity(DiagnosticComponent):
    """
    Saturation specific humidity at the surface temperature and pressure.

    SimpleBoundaryLayer and BucketHydrology compute surface evaporation from
    surface_specific_humidity, but no other climt component sets it, and its
    default value of 0 makes every surface drier than the air above it, so
    there is no evaporation at all. This sets it to saturation at the
    surface, using the same mixed-phase Huang (2018) formula as SimCloud and
    HuangCondensation. Over land, the bucket's soil-moisture factor then
    scales the evaporation down. For a condensible other than water the
    saturation is the condensible's own curve, as in SimCloud.
    """

    input_properties = {
        'surface_temperature': {'dims': ['*'], 'units': 'degK'},
        'surface_air_pressure': {'dims': ['*'], 'units': 'Pa'},
    }

    diagnostic_properties = {
        'surface_specific_humidity': {'dims': ['*'], 'units': 'kg/kg'},
    }

    def __init__(self, **kwargs):
        self._params = SimCloud().params    # T_min, T_max and Rd/Rv for the saturation formula
        super(SurfaceSpecificHumidity, self).__init__(**kwargs)

    def array_call(self, state):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            from .simcloud.condensation_jax import huang_q_sat_and_slope_jax

            import jax.numpy as jnp

            temperature = state['surface_temperature']
            pressure = state['surface_air_pressure']
            # NaN inputs (cells no surface needs) are kept out of the formula: its
            # derivative there would turn a gradient through the whole grid into NaN.
            missing = jnp.isnan(temperature) | jnp.isnan(pressure)
            q_sat, _ = huang_q_sat_and_slope_jax(
                jnp.where(missing, 1.0, temperature),
                jnp.where(missing, 1.0, pressure),
                self._params,
            )
            return {'surface_specific_humidity': jnp.where(missing, jnp.nan, q_sat)}
        q_sat = huang_q_sat(np.asarray(state['surface_temperature']),
                            np.asarray(state['surface_air_pressure']), self._params)
        return {'surface_specific_humidity': q_sat}
