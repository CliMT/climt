import numpy as np
from sympl import DiagnosticComponent, get_constant

from climt._core.jax_support import is_jax_array, require_x64

from .kernels import surface_layer_fields


class SurfaceLayerDiagnostics(DiagnosticComponent):
    """Near-surface diagnostics: 2 m temperature and humidity, 10 m wind.

    Values are interpolated between the surface and the lowest model level
    with the BEST stability-dependent surface-layer profile (the same
    formulas as ``SecondBEST``'s ``BestSurfaceLayer`` and
    ``SurfaceLayer.interpolate_to_height``). Differences from SecondBEST:

    * one ``roughness_length`` is used for every area type;
    * the stability factor is 1.0 over "sea" and "sea_ice", else 0.01;
    * q2m interpolates between ``surface_specific_humidity`` and the
      lowest-level ``specific_humidity`` (no evaporative beta);
    * the drag (Ri, C_D) uses the lowest-level wind speed floored at
      ``minimum_wind_speed``, but the 10 m wind is weight * (u1, v1), where
      weight is the profile value for a unit level speed. This equals
      SecondBEST whenever the lowest-level speed is at least the floor,
      keeps |U10| <= |U1|, and gives zero 10 m wind for a calm column.

    The lowest-level height is z1 = max((R_d T1 / g) ln(ps / p1), 2 m).

    The diagnostic names are also produced by ``SecondBEST``, so do not use
    both components in one model.

    Runs on JAX when any state value is a ``jax.Array`` (64-bit required).
    """

    has_jax_kernel = True

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "surface_air_pressure": {"dims": ["*"], "units": "Pa"},
        "surface_temperature": {"dims": ["*"], "units": "degK"},
        "surface_specific_humidity": {"dims": ["*"], "units": "kg/kg"},
        "area_type": {"dims": ["*"], "units": "dimensionless"},
    }
    diagnostic_properties = {
        "air_temperature_at_2m": {"dims": ["*"], "units": "degK"},
        "specific_humidity_at_2m": {"dims": ["*"], "units": "kg/kg"},
        "eastward_wind_at_10m": {"dims": ["*"], "units": "m s^-1"},
        "northward_wind_at_10m": {"dims": ["*"], "units": "m s^-1"},
    }

    def __init__(self, roughness_length=3.21e-5, minimum_wind_speed=1.0,
                 **kwargs):
        """
        Args:
            roughness_length (float, optional): Surface roughness length used
                for every area type, in m. Default 3.21e-5.
            minimum_wind_speed (float, optional): Floor on the lowest-level
                wind speed used to compute the drag coefficients, in m s^-1.
                Default 1.0.
        """
        self._z0 = float(roughness_length)
        self._min_wind = float(minimum_wind_speed)
        super().__init__(**kwargs)

    def array_call(self, state):
        kappa = get_constant("von_karman_constant", "dimensionless")
        g = get_constant("gravitational_acceleration", "m/s^2")
        rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
        # area_type is a NumPy string array on both paths.
        over_sea = np.isin(np.asarray(state["area_type"]).astype(str),
                           ("sea", "sea_ice"))
        args = (
            state["air_temperature"][0], state["specific_humidity"][0],
            state["eastward_wind"][0], state["northward_wind"][0],
            state["air_pressure"][0], state["surface_air_pressure"],
            state["surface_temperature"], state["surface_specific_humidity"],
            over_sea, self._z0, self._min_wind, kappa, g, rd,
        )
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            from .kernels_jax import surface_layer_fields_jax
            t2m, q2m, u10, v10 = surface_layer_fields_jax(*args)
        else:
            t2m, q2m, u10, v10 = surface_layer_fields(*args)
        return {
            "air_temperature_at_2m": t2m,
            "specific_humidity_at_2m": q2m,
            "eastward_wind_at_10m": u10,
            "northward_wind_at_10m": v10,
        }
