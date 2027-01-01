from sympl import DiagnosticComponent, get_constant

from climt._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from climt._core.jax_support import is_jax_array, require_x64

from .drag import SurfaceLayerDrag
from .kernels import surface_layer_fields

_CM_NAME = "surface_drag_coefficient_for_momentum_in_air"
_CH_NAME = "surface_drag_coefficient_for_heat_in_air"
_Z0_NAME = "surface_roughness_length"

_OWN_INPUT_PROPERTIES = {
    "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
    "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
    "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
    "surface_air_pressure": {"dims": ["*"], "units": "Pa"},
    "surface_temperature": {"dims": ["*"], "units": "degK"},
    "surface_specific_humidity": {"dims": ["*"], "units": "kg/kg"},
    _Z0_NAME: {"dims": ["*"], "units": "m"},
    _CM_NAME: {"dims": ["*"], "units": "dimensionless"},
    _CH_NAME: {"dims": ["*"], "units": "dimensionless"},
}
_OWN_DIAGNOSTIC_PROPERTIES = {
    "air_temperature_at_2m": {"dims": ["*"], "units": "degK"},
    "specific_humidity_at_2m": {"dims": ["*"], "units": "kg/kg"},
    "eastward_wind_at_10m": {"dims": ["*"], "units": "m s^-1"},
    "northward_wind_at_10m": {"dims": ["*"], "units": "m s^-1"},
}


class SurfaceLayerDiagnostics(DiagnosticComponent):
    """Near-surface diagnostics: 2 m temperature and humidity, 10 m wind.

    Values are interpolated between the surface (at ``surface_roughness_length``)
    and the lowest model level with the BEST stability-dependent surface-layer
    profile:

    * ``air_temperature_at_2m`` and ``specific_humidity_at_2m`` interpolate
      between ``surface_temperature`` / ``surface_specific_humidity`` and the
      lowest model level (no evaporative beta). For temperature it is dry static
      energy, ``T + g z / c_p`` with ``z`` above the surface, that is interpolated, so
      a well-mixed layer has the dry adiabat's temperature at 2 m;
    * the 10 m wind is ``weight * (u1, v1)``, where ``weight`` is the profile
      value for a unit level speed, keeping ``|U10| <= |U1|`` and giving zero
      10 m wind for a calm column.

    The stability correction is what the drag coefficients imply: positive in
    unstable air, where drag exceeds its neutral value. It is judged for heat and
    momentum separately. Where it is zero or negative it is linear in height; where
    it is positive the profile is the unstable one of Geleyn (1988, Tellus 40A,
    347-351), which puts most of the change close to the surface. Both are the
    logarithmic law at neutral. With ``C_Dh = 0`` temperature and humidity are linear
    in height, and so is the wind with ``C_Dm = 0``.

    The lowest-level height is ``z1 = max((R_d T1 / g) ln(ps / p1), 2 m)``.

    Surface drag coefficients come from ``diagnostics`` (default
    ``[SurfaceLayerDrag(minimum_wind_speed=minimum_wind_speed)]``). Any entry
    produced by ``diagnostics`` is exposed in ``diagnostic_properties``,
    removed from ``input_properties``, and used in place of any value already
    in ``state``. When ``diagnostics=[]``, ``surface_drag_coefficient_for_momentum_in_air``
    and ``surface_drag_coefficient_for_heat_in_air`` are read from ``state``
    (for instance, as diagnosed by a boundary-layer component).
    The constant-drag surfaces (``BucketHydrology``, ``DataOcean``, ``LandIceSurface``,
    ``ThicknessDistributionSeaIce``) use their own ``ConstantDrag`` by default and do not
    report it, so this component's drag stays the one in the state.
    ``surface_roughness_length`` remains an input unless supplied by
    ``diagnostics``, because the profile interpolation still uses ``z0``.

    Do not compute drag coefficients twice in one model: if another
    component (such as a boundary layer or land surface) already writes
    ``surface_drag_coefficient_for_momentum_in_air`` and
    ``surface_drag_coefficient_for_heat_in_air`` to ``state``, pass
    ``diagnostics=[]`` to one of them so that a single component owns the
    drag diagnostics.

    Runs on JAX when any state or diagnostic-list value is a ``jax.Array``
    (64-bit required).
    """

    has_jax_kernel = True
    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics

    def __init__(self, diagnostics=None, minimum_wind_speed=1.0, **kwargs):
        """
        Args:
            diagnostics (list of DiagnosticComponent, optional): Components run
                before interpolating the 2 m and 10 m profiles. ``None``
                defaults to ``[SurfaceLayerDrag(minimum_wind_speed=minimum_wind_speed)]``.
                ``[]`` reads both drag coefficients from the model state.
            minimum_wind_speed (float, optional): Floor on the lowest-level
                wind speed passed to the default ``SurfaceLayerDrag``, in
                m s^-1. Default 1.0. Ignored when a custom ``diagnostics``
                list is supplied.
        """
        self._min_wind = float(minimum_wind_speed)
        if diagnostics is None:
            self._diagnostics = [
                SurfaceLayerDrag(minimum_wind_speed=self._min_wind)
            ]
        else:
            self._diagnostics = list(diagnostics)
        merged_inputs, exposed_diags = merge_diagnostic_properties(
            _OWN_INPUT_PROPERTIES, self._diagnostics,
            parent_outputs=_OWN_DIAGNOSTIC_PROPERTIES,
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="SurfaceLayerDiagnostics",
        )
        self.input_properties = merged_inputs
        self._exposed_diagnostics = exposed_diags
        self.diagnostic_properties = {
            **exposed_diags,
            **_OWN_DIAGNOSTIC_PROPERTIES,
        }
        self._kappa = get_constant("von_karman_constant", "dimensionless")
        self._g = get_constant("gravitational_acceleration", "m/s^2")
        self._rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
        self._cp = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
        super().__init__(**kwargs)

    def array_call(self, state):
        kappa, g, rd, cp = self._kappa, self._g, self._rd, self._cp
        list_out = run_diagnostics(self._diagnostics, state)
        z0 = (list_out if _Z0_NAME in list_out else state)[_Z0_NAME]
        c_dm = (list_out if _CM_NAME in list_out else state)[_CM_NAME]
        c_dh = (list_out if _CH_NAME in list_out else state)[_CH_NAME]
        args = (
            state["air_temperature"][0], state["specific_humidity"][0],
            state["eastward_wind"][0], state["northward_wind"][0],
            state["air_pressure"][0], state["surface_air_pressure"],
            state["surface_temperature"], state["surface_specific_humidity"],
            z0, c_dm, c_dh, kappa, g, rd, cp,
        )
        if any(is_jax_array(v) for v in state.values()) or any(
            is_jax_array(v) for v in list_out.values()
        ):
            require_x64(*state.values(), *list_out.values())
            from .kernels_jax import surface_layer_fields_jax
            t2m, q2m, u10, v10 = surface_layer_fields_jax(*args)
        else:
            t2m, q2m, u10, v10 = surface_layer_fields(*args)
        return {
            **list_out,
            "air_temperature_at_2m": t2m,
            "specific_humidity_at_2m": q2m,
            "eastward_wind_at_10m": u10,
            "northward_wind_at_10m": v10,
        }
