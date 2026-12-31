import numpy as np
from sympl import DiagnosticComponent, get_constant

from climt._core.jax_support import is_jax_array, require_x64

from .kernels import surface_layer_drag


class SurfaceLayerDrag(DiagnosticComponent):
    """BEST stability-dependent surface drag coefficients for momentum and heat.

    Computes ``surface_drag_coefficient_for_momentum_in_air`` (``C_Dm``) and
    ``surface_drag_coefficient_for_heat_in_air`` (``C_Dh``) from the lowest
    model level and surface fields, using per-cell ``surface_roughness_length``
    and stability factor 1.0 over ``"sea"`` and ``"sea_ice"`` else 0.01.

    The bulk Richardson number is limited to ``0.25 / (1.0004 eps)``, with ``eps``
    the stability factor (BEST Eq. 6.6): in more stable air both coefficients keep
    the small values they have there.

    The lowest-level height is ``z1 = max((R_d T1 / g) ln(ps / p1), 2 m)``, and
    the lowest-level wind speed is floored at ``minimum_wind_speed``.

    Runs on JAX when any state value is a ``jax.Array`` (64-bit required).
    """

    has_jax_kernel = True

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "surface_air_pressure": {"dims": ["*"], "units": "Pa"},
        "surface_temperature": {"dims": ["*"], "units": "degK"},
        "surface_roughness_length": {"dims": ["*"], "units": "m"},
        "area_type": {"dims": ["*"], "units": "dimensionless"},
    }
    diagnostic_properties = {
        "surface_drag_coefficient_for_momentum_in_air": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_drag_coefficient_for_heat_in_air": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def __init__(self, minimum_wind_speed=1.0, **kwargs):
        """
        Args:
            minimum_wind_speed (float, optional): Floor on the lowest-level
                wind speed used to compute the drag coefficients, in m s^-1.
                Default 1.0.
        """
        self._min_wind = float(minimum_wind_speed)
        self._kappa = get_constant("von_karman_constant", "dimensionless")
        self._g = get_constant("gravitational_acceleration", "m/s^2")
        self._rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
        super().__init__(**kwargs)

    def array_call(self, state):
        kappa, g, rd = self._kappa, self._g, self._rd
        # area_type is a NumPy string array on both paths.
        over_sea = np.isin(
            np.asarray(state["area_type"]).astype(str), ("sea", "sea_ice")
        )
        args = (
            state["air_temperature"][0],
            state["eastward_wind"][0],
            state["northward_wind"][0],
            state["air_pressure"][0],
            state["surface_air_pressure"],
            state["surface_temperature"],
            state["surface_roughness_length"],
            over_sea,
            self._min_wind,
            kappa,
            g,
            rd,
        )
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            from .kernels_jax import surface_layer_drag_jax

            c_dm, c_dh = surface_layer_drag_jax(*args)
        else:
            c_dm, c_dh = surface_layer_drag(*args)
        return {
            "surface_drag_coefficient_for_momentum_in_air": c_dm,
            "surface_drag_coefficient_for_heat_in_air": c_dh,
        }


class ConstantDrag(DiagnosticComponent):
    """A drag coefficient for heat that is the same everywhere.

    Writes ``surface_drag_coefficient_for_heat_in_air`` equal to ``drag_coefficient``
    on every cell. It is the default ``diagnostics=`` list of the surfaces that used
    a fixed bulk coefficient (``BucketHydrology``, ``DataOcean``, ``LandIceSurface``,
    ``ThicknessDistributionSeaIce`` and ``CoupledSurface``'s bulk fluxes), so a
    boundary layer's own drag does not enter their fluxes unless they are given
    ``diagnostics=[]``.

    A subclass with its own ``array_call`` has no JAX path unless it sets
    ``has_jax_kernel = True`` itself.
    """

    has_jax_kernel = True       # a constant array, whatever the state's backend

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        # another array_call does not inherit the claim that it runs under JAX
        if "array_call" in vars(cls) and "has_jax_kernel" not in vars(cls):
            cls.has_jax_kernel = False

    input_properties = {"area_type": {"dims": ["*"], "units": "dimensionless"}}
    diagnostic_properties = {
        "surface_drag_coefficient_for_heat_in_air": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def __init__(self, drag_coefficient=None, **kwargs):
        """
        Args:
            drag_coefficient (float, optional): The coefficient. Default: the
                registry default of ``surface_drag_coefficient_for_heat_in_air``.
        """
        if drag_coefficient is None:
            from climt._core.initialization import default_values

            drag_coefficient = default_values[
                "surface_drag_coefficient_for_heat_in_air"]["value"]
        self._drag_coefficient = float(drag_coefficient)
        super().__init__(**kwargs)

    def array_call(self, state):
        shape = np.shape(state["area_type"])
        return {"surface_drag_coefficient_for_heat_in_air":
                np.full(shape, self._drag_coefficient)}
