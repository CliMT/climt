from typing import NamedTuple

import numpy as np
from sympl import Stepper, get_constant

from ..._core.backend import jit_compile, prange
from .component import SimCloud


class CondensationParams(NamedTuple):
    Cpd: float
    Lv: float
    Lf: float
    g: float
    T_min: float
    T_max: float
    epsilon: float
    T_freeze: float = 273.15   # falling ice melts in air warmer than this (K)


class HuangCondensation(Stepper):
    """
    Grid-scale condensation with the mixed-phase Huang (2018) saturation
    formula that SimCloud uses for its relative humidity.

    Where a layer is supersaturated, the excess vapour condenses in one step
    (with the latent-heat feedback on saturation included through the slope
    of q_sat), the layer warms by the latent heat released (vapourisation,
    plus fusion for the ice part), and the condensate falls out immediately
    as precipitation. Between T_min and T_max the liquid share of the
    condensate goes linearly from 0 to 1, as in SimCloud.

    The ice melts on its way down. Each layer warmer than the freezing
    temperature melts as much of the falling ice as it can without cooling
    below that temperature, and pays the latent heat of fusion, before it
    condenses its own excess vapour (so the cooling cannot leave it
    supersaturated). Ice that is
    still frozen at the bottom of the column is melted by the lowest layer,
    standing in for the surface. Every kilogram of precipitation therefore
    leaves the column as liquid, and the column gains exactly ``Lv`` times the
    precipitation, the heat that evaporation took from the surface.
    """

    input_properties = {
        "air_temperature": {
            "dims": ["mid_levels", "*"],
            "units": "degK",
        },
        "specific_humidity": {
            "dims": ["mid_levels", "*"],
            "units": "kg/kg",
        },
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "air_pressure_on_interface_levels": {
            "dims": ["interface_levels", "*"],
            "units": "Pa",
        },
    }

    diagnostic_properties = {
        "precipitation_amount": {
            "dims": ["*"],
            "units": "kg m^-2",
        },
        "stratiform_precipitation_rate": {
            "dims": ["*"],
            "units": "m s^-1",
        },
    }

    output_properties = {
        "air_temperature": {"units": "degK"},
        "specific_humidity": {"units": "kg/kg"},
    }

    def __init__(self, **kwargs):
        self._update_constants()
        self._rho_water = float(get_constant("density_of_liquid_water", "kg m^-3"))
        super(HuangCondensation, self).__init__(**kwargs)

    def _update_constants(self):
        sc = SimCloud().params
        self._params = CondensationParams(
            Cpd=float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")),
            Lv=float(get_constant("latent_heat_of_condensation", "J/kg")),
            Lf=float(get_constant("latent_heat_of_fusion", "J/kg")),
            g=float(get_constant("gravitational_acceleration", "m/s^2")),
            T_min=float(sc.T_min),
            T_max=float(sc.T_max),
            epsilon=float(sc.epsilon),
            T_freeze=float(get_constant("freezing_temperature_of_liquid_phase", "degK")),
        )

    def array_call(self, state, timestep):
        t_new, q_new, precip = _condensation_kernel(
            np.ascontiguousarray(state["air_temperature"], dtype=np.float64),
            np.ascontiguousarray(state["specific_humidity"], dtype=np.float64),
            np.ascontiguousarray(state["air_pressure"], dtype=np.float64),
            np.ascontiguousarray(state["air_pressure_on_interface_levels"], dtype=np.float64),
            self._params,
        )
        # float() strips any unit wrapper from UnytTimeDelta.total_seconds().
        dt = float(timestep.total_seconds())
        return {
            "precipitation_amount": precip,
            "stratiform_precipitation_rate": precip / (self._rho_water * dt),
        }, {
            "air_temperature": t_new,
            "specific_humidity": q_new,
        }


@jit_compile
def _huang_q_sat_and_slope(T, p, params):
    """Saturation specific humidity (kg/kg) and its temperature derivative (kg/kg/K)."""
    tc = T - 273.15
    floored = tc < -100.0
    if floored:
        tc = -100.0

    span = params.T_max - params.T_min
    f = (T - params.T_min) / span
    df = 1.0 / span
    if f <= 0.0:
        f, df = 0.0, 0.0
    elif f >= 1.0:
        f, df = 1.0, 0.0

    es_w = np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57
    es_i = np.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0

    if floored:
        dlnes_w, dlnes_i = 0.0, 0.0
    else:
        dlnes_w = 4924.99 / (tc + 237.1) ** 2 - 1.57 / (tc + 105.0)
        dlnes_i = 6545.8 / (tc + 278.0) ** 2 - 2.0 / (tc + 868.0)

    es = f * es_w + (1.0 - f) * es_i
    des_dT = f * es_w * dlnes_w + (1.0 - f) * es_i * dlnes_i + df * (es_w - es_i)

    denom = p - (1.0 - params.epsilon) * es
    if denom < 1.0:
        return params.epsilon * es, params.epsilon * des_dT
    return params.epsilon * es / denom, params.epsilon * p * des_dT / denom ** 2


@jit_compile
def _condensation_kernel(T, q, p, p_int, params):
    nlev, ncol = T.shape
    new_T = T.copy()
    new_q = q.copy()
    precip = np.zeros(ncol)

    for i in prange(ncol):
        col_precip = 0.0
        ice = 0.0       # ice falling into the current layer from above, kg m^-2
        for k in range(nlev - 1, -1, -1):          # top of the column down
            dp = p_int[k, i] - p_int[k + 1, i]
            T_k = T[k, i]

            # the ice falling in melts first, cooling the layer no further
            # than freezing; the layer then condenses at its cooled temperature
            if ice > 0.0 and T_k > params.T_freeze:
                melt = min(ice, params.Cpd * (T_k - params.T_freeze) * dp / (params.g * params.Lf))
                T_k = T_k - params.Lf * params.g * melt / (params.Cpd * dp)
                ice -= melt

            q_sat_k, dqsat_dT = _huang_q_sat_and_slope(T_k, p[k, i], params)
            if q[k, i] > q_sat_k:
                f_liq = min(max((T_k - params.T_min) / (params.T_max - params.T_min), 0.0), 1.0)
                L = params.Lv + (1.0 - f_liq) * params.Lf

                condensed_q = (q[k, i] - q_sat_k) / (1.0 + L / params.Cpd * dqsat_dT)
                new_q[k, i] = q[k, i] - condensed_q
                T_k = T_k + L / params.Cpd * condensed_q

                condensed = condensed_q * dp / params.g
                col_precip += condensed
                ice += (1.0 - f_liq) * condensed
            new_T[k, i] = T_k

        if ice > 0.0:   # still frozen at the ground: the lowest layer melts it
            dp = p_int[0, i] - p_int[1, i]
            new_T[0, i] = new_T[0, i] - params.Lf * params.g * ice / (params.Cpd * dp)
        precip[i] = col_precip

    return new_T, new_q, precip
