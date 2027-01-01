"""Standalone Louis (1979) surface drag coefficient diagnostic."""
import copy

import numpy as np
from sympl import DiagnosticComponent, get_constant

from ..._core.backend import jit_compile, prange
from ..._core.condensibles import get_condensible_constants
from ..._core.jax_support import is_jax_array, require_x64
from .stability import (
    _STABLE_FUNCTIONS,
    StableBoundaryLayerParams,
    stability_function,
    surface_c,
)

_DEFAULTS = StableBoundaryLayerParams._field_defaults

#: Fields of ``StableBoundaryLayerParams`` that ``LouisDrag`` uses too.
_SHARED_WITH_THE_BOUNDARY_LAYER = (
    "Rd", "Cp", "g", "k", "eps_v", "P0", "b", "c_star_m", "c_star_h", "R", "gust")


def with_louis_parameters(drag, values):
    """``drag``, a ``LouisDrag``, with the parameters of ``values`` that it uses replaced.

    ``values`` maps fields of ``StableBoundaryLayerParams`` to numbers, or to JAX tracers.
    For a boundary layer that built its own drag, whose parameters must stay the same as its
    own. Returns a copy.
    """
    new = copy.copy(drag)
    for name in _SHARED_WITH_THE_BOUNDARY_LAYER:
        if name in values:
            setattr(new, "_" + name, values[name])
    return new


@jit_compile(parallel=True)
def _louis_drag_kernel(
    T0, q0, u0, v0, p0, ps, Ts, qs, z0, C_m, C_h,
    Rd, Cp, g, k, eps_v, P0, b, c_star_m, c_star_h, R, gust, long_tail, num_cols,
):
    kappa = Rd / Cp
    for col in prange(num_cols):
        z1 = Rd * (1.0 + eps_v * q0[col]) * T0[col] / g * np.log(ps[col] / p0[col])
        theta_v0 = T0[col] * np.power(P0 / p0[col], kappa) * (1.0 + eps_v * q0[col])
        theta_v_s = Ts[col] * np.power(P0 / ps[col], kappa) * (1.0 + eps_v * qs[col])
        wind = np.sqrt(u0[col] * u0[col] + v0[col] * v0[col] + gust * gust)
        log_z = np.log(z1 / z0[col])
        a2 = k * k / (log_z * log_z)
        Ri_B = g * z1 * (theta_v0 - theta_v_s) / (theta_v_s * wind * wind)
        C_m[col] = a2 * stability_function(
            Ri_B, surface_c(a2, z1, z0[col], b, c_star_m), b, long_tail)
        C_h[col] = a2 * stability_function(
            Ri_B, surface_c(a2, z1, z0[col], b, c_star_h), b, long_tail) / R


class LouisDrag(DiagnosticComponent):
    """Louis (1979) stability-dependent surface drag coefficients.

    Computes ``surface_drag_coefficient_for_momentum_in_air`` (``C_m``) and
    ``surface_drag_coefficient_for_heat_in_air`` (``C_h``) from the lowest
    model level and surface fields, using per-cell ``surface_roughness_length``
    and the moist hypsometric height, virtual potential temperatures, and bulk
    Richardson number with ``gustiness`` added in quadrature to the wind.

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
        "surface_roughness_length": {"dims": ["*"], "units": "m"},
    }

    diagnostic_properties = {
        "surface_drag_coefficient_for_momentum_in_air": {
            "dims": ["*"], "units": "dimensionless"},
        "surface_drag_coefficient_for_heat_in_air": {
            "dims": ["*"], "units": "dimensionless"},
    }

    def __init__(
        self,
        stability_constant=_DEFAULTS["b"],
        louis_c_star_momentum=_DEFAULTS["c_star_m"],
        louis_c_star_heat=_DEFAULTS["c_star_h"],
        neutral_drag_ratio=_DEFAULTS["R"],
        gustiness=_DEFAULTS["gust"],
        stable_function="long_tail",
        **kwargs,
    ):
        """
        Args:
            stability_constant: Louis's b; the stable branch uses b' = b/2,
                which keeps F and dF/dRi continuous at Ri = 0.
            louis_c_star_momentum, louis_c_star_heat: Louis's C* in the
                unstable coefficient c (eq. 20).
            neutral_drag_ratio: R, the ratio of the neutral momentum and heat
                exchange coefficients; heat and moisture use a^2 F / R.
            gustiness: velocity (m/s) added in quadrature to the lowest-level
                wind.
            stable_function: ``'long_tail'`` or ``'louis1979'``.
        """
        if stable_function not in _STABLE_FUNCTIONS:
            raise ValueError(
                "stable_function must be 'long_tail' or 'louis1979', got %r"
                % (stable_function,)
            )
        if not gustiness > 0.0:
            raise ValueError(
                "gustiness must be positive (calm air divides by it), got %r"
                % (gustiness,)
            )
        self._b = stability_constant
        self._c_star_m = louis_c_star_momentum
        self._c_star_h = louis_c_star_heat
        self._R = neutral_drag_ratio
        self._gust = gustiness
        self._long_tail = stable_function == "long_tail"

        rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        condensible = get_condensible_constants()
        self._Rd = rd
        self._Cp = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"
        )
        self._g = get_constant("gravitational_acceleration", "m s^-2")
        self._k = get_constant("von_karman_constant", "dimensionless")
        self._eps_v = condensible.Rv / rd - 1.0
        self._P0 = get_constant("reference_air_pressure", "Pa")
        super().__init__(**kwargs)

    def array_call(self, state):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            from .kernels_jax import louis_drag_jax

            c_m, c_h = louis_drag_jax(
                state["air_temperature"][0],
                state["specific_humidity"][0],
                state["eastward_wind"][0],
                state["northward_wind"][0],
                state["air_pressure"][0],
                state["surface_air_pressure"],
                state["surface_temperature"],
                state["surface_specific_humidity"],
                state["surface_roughness_length"],
                self._Rd,
                self._Cp,
                self._g,
                self._k,
                self._eps_v,
                self._P0,
                self._b,
                self._c_star_m,
                self._c_star_h,
                self._R,
                self._gust,
                self._long_tail,
            )
            return {
                "surface_drag_coefficient_for_momentum_in_air": c_m,
                "surface_drag_coefficient_for_heat_in_air": c_h,
            }

        ps = np.asarray(state["surface_air_pressure"], dtype=np.float64)
        col_shape = ps.shape
        num_cols = ps.size
        c_m = np.empty(num_cols, dtype=np.float64)
        c_h = np.empty(num_cols, dtype=np.float64)
        _louis_drag_kernel(
            np.asarray(state["air_temperature"][0], dtype=np.float64).reshape(num_cols),
            np.asarray(state["specific_humidity"][0], dtype=np.float64).reshape(num_cols),
            np.asarray(state["eastward_wind"][0], dtype=np.float64).reshape(num_cols),
            np.asarray(state["northward_wind"][0], dtype=np.float64).reshape(num_cols),
            np.asarray(state["air_pressure"][0], dtype=np.float64).reshape(num_cols),
            ps.reshape(num_cols),
            np.asarray(state["surface_temperature"], dtype=np.float64).reshape(num_cols),
            np.asarray(state["surface_specific_humidity"], dtype=np.float64).reshape(num_cols),
            np.asarray(state["surface_roughness_length"], dtype=np.float64).reshape(num_cols),
            c_m,
            c_h,
            self._Rd,
            self._Cp,
            self._g,
            self._k,
            self._eps_v,
            self._P0,
            self._b,
            self._c_star_m,
            self._c_star_h,
            self._R,
            self._gust,
            self._long_tail,
            num_cols,
        )
        return {
            "surface_drag_coefficient_for_momentum_in_air": c_m.reshape(col_shape),
            "surface_drag_coefficient_for_heat_in_air": c_h.reshape(col_shape),
        }
