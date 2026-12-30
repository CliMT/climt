"""Standalone Reed & Jablonowski (2012) surface drag coefficient diagnostic."""

import numpy as np
from sympl import DiagnosticComponent

from .kernel import _V20


class ReedJablonowskiDrag(DiagnosticComponent):
    """Reed and Jablonowski (2012) surface drag coefficients (eq. 13).

    Computes ``surface_drag_coefficient_for_heat_in_air`` (constant
    ``drag_coefficient_heat_fluxes``) and
    ``surface_drag_coefficient_for_momentum_in_air``
    (``base + wind_dependent * |v|`` for ``|v| < 20 m s^-1``, else
    ``maximum``) from the lowest-level winds.

    In calm air (``u = v = 0``), returns finite values
    ``C_m = base_momentum_drag_coefficient`` and
    ``C_h = drag_coefficient_heat_fluxes``.
    """

    input_properties = {
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    }

    diagnostic_properties = {
        "surface_drag_coefficient_for_heat_in_air": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_drag_coefficient_for_momentum_in_air": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def __init__(
        self,
        drag_coefficient_heat_fluxes=0.0011,
        base_momentum_drag_coefficient=0.0007,
        wind_dependent_momentum_drag_coefficient=0.000065,
        maximum_momentum_drag_coefficient=0.002,
        **kwargs,
    ):
        """
        Args:
            drag_coefficient_heat_fluxes (float):
                The wind speed independent drag coefficient for latent and
                sensible heat fluxes.
            base_momentum_drag_coefficient (float):
                The minimum drag coefficient for winds.
            wind_dependent_momentum_drag_coefficient (float):
                The part of the momentum drag coefficient that depends on the
                surface wind speed. Below ``20 m s^-1``, the momentum drag
                coefficient is
                ``base_momentum_drag_coefficient + wind_dependent_momentum_drag_coefficient * |v|``.
            maximum_momentum_drag_coefficient (float):
                The momentum drag coefficient used for surface wind speeds at
                or exceeding ``20 m s^-1``.
        """
        self._c_flux = float(drag_coefficient_heat_fluxes)
        self._cd0 = float(base_momentum_drag_coefficient)
        self._cd1 = float(wind_dependent_momentum_drag_coefficient)
        self._cm = float(maximum_momentum_drag_coefficient)
        super().__init__(**kwargs)

    def array_call(self, state):
        u0 = np.asarray(state["eastward_wind"][0], dtype=np.float64)
        v0 = np.asarray(state["northward_wind"][0], dtype=np.float64)
        wind = np.sqrt(u0 * u0 + v0 * v0)
        c_m = np.where(wind < _V20, self._cd0 + self._cd1 * wind, self._cm)
        c_h = np.full(wind.shape, self._c_flux, dtype=np.float64)
        return {
            "surface_drag_coefficient_for_heat_in_air": c_h,
            "surface_drag_coefficient_for_momentum_in_air": c_m,
        }
