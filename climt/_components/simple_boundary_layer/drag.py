"""Standalone Frierson et al. (2006) surface drag coefficient diagnostic."""
import numpy as np
from climt_fv import air_column
from sympl import DiagnosticComponent, get_constant

from ..._core.backend import jit_compile, prange
from ..._core.condensibles import get_condensible_constants
from .component import BoundaryLayerParams, surface_richardson_number

_DEFAULTS = BoundaryLayerParams._field_defaults


@jit_compile(parallel=True)
def _frierson_drag_kernel(
    T0, T1, q0, q1, u0, u1, v0, v1, p_int1, z_int1, ps, Ts, qs, z0, C_m,
    Rd, Cp, g, k, P0, Ri_c, eps_v, num_cols,
):
    for col in prange(num_cols):
        T_int0 = 0.5 * (T1[col] + T0[col])
        q_int0 = 0.5 * (q1[col] + q0[col])
        u_int0 = 0.5 * (u1[col] + u0[col])
        v_int0 = 0.5 * (v1[col] + v0[col])
        z_first = z_int1[col]
        wind_int0 = np.sqrt(v_int0 * v_int0 + u_int0 * u_int0)
        if wind_int0 < 1.0:
            wind_int0 = 1.0
        Ri_a = surface_richardson_number(
            T_int0, q_int0, p_int1[col], Ts[col], qs[col], ps[col],
            z_first, wind_int0, Rd, Cp, g, P0, eps_v,
        )
        if Ri_a < 0.0:
            C_m[col] = k * k * np.power(np.log(z_first / z0[col]), -2)
        elif Ri_a < Ri_c:
            C_m[col] = (
                k * k * np.power(np.log(z_first / z0[col]), -2)
                * np.power(1.0 - Ri_a / Ri_c, 2)
            )
        else:
            C_m[col] = 0.0


class FriersonDrag(DiagnosticComponent):
    """Frierson, Held & Zurita-Gotor (2006) surface drag coefficient.

    Computes ``surface_drag_coefficient_for_momentum_in_air`` and
    ``surface_drag_coefficient_for_heat_in_air`` (equal, returned as separate
    arrays) from the lowest interior interface (between mid levels 0 and 1) and
    surface fields using per-cell ``surface_roughness_length`` and a lowest
    interface wind speed floored at 1 m s^-1.

    For ``Ri_a < 0`` the neutral coefficient ``k^2 / ln(z / z0)^2`` is
    returned; for ``0 <= Ri_a < Ri_c`` it is multiplied by
    ``(1 - Ri_a / Ri_c)^2``; for ``Ri_a >= Ri_c`` it is ``0``.
    """

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "air_pressure_on_interface_levels": {
            "dims": ["interface_levels", "*"], "units": "Pa",
        },
        "surface_air_pressure": {"dims": ["*"], "units": "Pa"},
        "surface_temperature": {"dims": ["*"], "units": "degK"},
        "surface_specific_humidity": {"dims": ["*"], "units": "kg/kg"},
        "surface_roughness_length": {"dims": ["*"], "units": "m"},
    }

    diagnostic_properties = {
        "surface_drag_coefficient_for_momentum_in_air": {
            "dims": ["*"], "units": "dimensionless",
        },
        "surface_drag_coefficient_for_heat_in_air": {
            "dims": ["*"], "units": "dimensionless",
        },
    }

    def __init__(
        self,
        critical_richardson_number=_DEFAULTS["Ric"],
        **kwargs,
    ):
        """
        Args:
            critical_richardson_number: critical bulk Richardson number Ri_c
                above which the surface drag coefficient vanishes.
        """
        self._Ric = critical_richardson_number
        self._Rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        self._Cp = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"
        )
        self._g = get_constant("gravitational_acceleration", "m s^-2")
        self._k = get_constant("von_karman_constant", "dimensionless")
        self._P0 = get_constant("reference_air_pressure", "Pa")
        self._eps_v = get_condensible_constants().Rv / self._Rd - 1.0
        super().__init__(**kwargs)

    def array_call(self, state):
        ps = np.asarray(state["surface_air_pressure"], dtype=np.float64)
        col_shape = ps.shape
        num_cols = ps.size
        T = np.asarray(state["air_temperature"], dtype=np.float64).reshape(-1, num_cols)
        q = np.asarray(state["specific_humidity"], dtype=np.float64).reshape(-1, num_cols)
        u = np.asarray(state["eastward_wind"], dtype=np.float64).reshape(-1, num_cols)
        v = np.asarray(state["northward_wind"], dtype=np.float64).reshape(-1, num_cols)
        p_int = np.asarray(
            state["air_pressure_on_interface_levels"], dtype=np.float64
        ).reshape(-1, num_cols)
        p = np.asarray(state["air_pressure"], dtype=np.float64).reshape(-1, num_cols)
        # The two lowest layers have the interface between them in the same place as the whole column.
        lowest = air_column(T[:2], q[:2], p[:2], p_int[:3], ps.reshape(num_cols), self._Rd, self._g, self._eps_v)
        c_m = np.empty(num_cols, dtype=np.float64)
        _frierson_drag_kernel(
            T[0],
            T[1],
            q[0],
            q[1],
            u[0],
            u[1],
            v[0],
            v[1],
            p_int[1],
            lowest.z_interface[1],
            ps.reshape(num_cols),
            np.asarray(state["surface_temperature"], dtype=np.float64).reshape(num_cols),
            np.asarray(state["surface_specific_humidity"], dtype=np.float64).reshape(num_cols),
            np.asarray(state["surface_roughness_length"], dtype=np.float64).reshape(num_cols),
            c_m,
            self._Rd,
            self._Cp,
            self._g,
            self._k,
            self._P0,
            self._Ric,
            self._eps_v,
            num_cols,
        )
        c_h = c_m.copy()
        return {
            "surface_drag_coefficient_for_momentum_in_air": c_m.reshape(col_shape),
            "surface_drag_coefficient_for_heat_in_air": c_h.reshape(col_shape),
        }
