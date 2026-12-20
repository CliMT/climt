import copy
from typing import NamedTuple

import numpy as np
from sympl import Stepper, get_constant

from ..._core.backend import jit_compile, prange
from ..._core.condensibles import _rk_es_and_dlnes_dT, get_condensible_constants
from ..._core.jax_support import is_jax_array, require_x64
from .component import SimCloud


class CondensationParams(NamedTuple):
    Cpd: float
    Lv: float
    Lf: float
    g: float
    T_min: float
    T_max: float
    epsilon: float
    is_water: bool = True      # Huang's water fits; else the condensible's own curve
    sat_T_ref: float = 0.0     # Rankine-Kirchhoff curve (_rk_es_and_dlnes_dT),
    sat_p_ref: float = 0.0     # read only when is_water is False
    sat_a: float = 0.0
    sat_b: float = 0.0
    T_freeze: float = 273.15   # falling ice melts in air warmer than this (K)


_JAX_PARAMETER_FIELDS = tuple(
    name for name, annotation in CondensationParams.__annotations__.items()
    if annotation is float
)


def huang_condensation_params() -> CondensationParams:
    """Build CondensationParams from the active atmospheric properties."""
    sc = SimCloud().params
    cc = get_condensible_constants()
    return CondensationParams(
        Cpd=float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")),
        Lv=cc.Lv,
        Lf=cc.Lf,
        g=float(get_constant("gravitational_acceleration", "m/s^2")),
        T_min=float(sc.T_min),
        T_max=float(sc.T_max),
        epsilon=float(sc.epsilon),
        is_water=cc.is_water,
        sat_T_ref=cc.sat_T_ref,
        sat_p_ref=cc.sat_p_ref,
        sat_a=cc.sat_a,
        sat_b=cc.sat_b,
        T_freeze=float(cc.cond.T_freeze),
    )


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

    The ice melts on its way down. Each layer warmer than the condensible's
    freezing temperature melts as much of the falling ice as it can without
    cooling below that temperature, and pays the latent heat of fusion,
    before it condenses its own excess vapour (so the cooling cannot leave it
    supersaturated).
    Ice that is still frozen at the bottom of the column is melted by the
    lowest layer, standing in for the surface. Every kilogram of
    precipitation therefore leaves the column as liquid, and the column gains
    exactly ``Lv`` times the precipitation, the heat that evaporation took
    from the surface.

    For a condensible other than water the saturation curve is its own
    Rankine-Kirchhoff curve, for liquid and ice alike, and the latent heats
    and liquid density are the condensible's.
    """

    has_jax_kernel = True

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
        self._rho_water = get_condensible_constants().rho_l
        super(HuangCondensation, self).__init__(**kwargs)

    def _update_constants(self):
        self._params = huang_condensation_params()

    #: Traced fields that are physical constants read from the registry when the
    #: component is built. They stay out of ``jax_parameters()`` (so a model's
    #: ``params`` hold only tunable numbers) but ``with_jax_parameters`` accepts them.
    jax_constant_fields = ("Cpd", "Lv", "Lf", "g", "epsilon", "sat_T_ref", "sat_p_ref", "sat_a", "sat_b",
                           "T_freeze")

    def jax_parameters(self):
        """Return the float CondensationParams fields traced by the JAX kernel."""
        return {name: float(getattr(self._params, name)) for name in _JAX_PARAMETER_FIELDS
                if name not in self.jax_constant_fields}

    def with_jax_parameters(self, values):
        """Return a shallow copy with the named JAX parameters replaced."""
        cls = type(self)
        for name in values:
            if name not in _JAX_PARAMETER_FIELDS:
                raise ValueError(
                    "{} does not declare {!r} as a JAX parameter; "
                    "declared: {}".format(cls.__name__, name, ", ".join(_JAX_PARAMETER_FIELDS))
                )
        new = copy.copy(self)
        new._params = self._params._replace(**values)
        return new

    def array_call(self, state, timestep):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            import jax.numpy as jnp
            from .condensation_jax import huang_condensation_jax

            T = jnp.asarray(state["air_temperature"])
            orig_shape = T.shape
            nlev = orig_shape[0]
            col_shape = orig_shape[1:]
            t_new, q_new, precip = huang_condensation_jax(
                T.reshape(nlev, -1),
                jnp.asarray(state["specific_humidity"]).reshape(nlev, -1),
                jnp.asarray(state["air_pressure"]).reshape(nlev, -1),
                jnp.asarray(state["air_pressure_on_interface_levels"]).reshape(nlev + 1, -1),
                self._params,
            )
            dt = float(timestep.total_seconds())
            precip_out = precip.reshape(col_shape)
            return {
                "precipitation_amount": precip_out,
                "stratiform_precipitation_rate": precip_out / (self._rho_water * dt),
            }, {
                "air_temperature": t_new.reshape(orig_shape),
                "specific_humidity": q_new.reshape(orig_shape),
            }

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
    """Saturation specific humidity (kg/kg) and its temperature derivative (kg/kg/K).

    Huang's mixed-phase water fits, or for another condensible its own
    curve (one curve for both phases, so no ramp-slope term)."""
    if not params.is_water:
        es, dlnes = _rk_es_and_dlnes_dT(
            T, params.sat_T_ref, params.sat_p_ref, params.sat_a, params.sat_b)
        denom = p - (1.0 - params.epsilon) * es
        if denom < 1.0:
            return params.epsilon * es, params.epsilon * es * dlnes
        return params.epsilon * es / denom, params.epsilon * p * es * dlnes / denom ** 2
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
def _huang_q_sat_flat(T_flat, p_flat, params):
    n = T_flat.shape[0]
    out = np.empty(n, dtype=np.float64)
    for i in range(n):
        out[i] = _huang_q_sat_and_slope(T_flat[i], p_flat[i], params)[0]
    return out


def huang_q_sat(T, p, params) -> np.ndarray:
    """Saturation specific humidity (kg/kg) using HuangCondensation's exact formula.

    Broadcasts ``T`` (K) and ``p`` (Pa) and evaluates ``_huang_q_sat_and_slope``
    element by element, returning an array of the broadcast shape.
    """
    T_arr, p_arr = np.broadcast_arrays(
        np.asarray(T, dtype=np.float64),
        np.asarray(p, dtype=np.float64),
    )
    out = _huang_q_sat_flat(
        np.ascontiguousarray(T_arr.ravel(), dtype=np.float64),
        np.ascontiguousarray(p_arr.ravel(), dtype=np.float64),
        params,
    )
    return out.reshape(T_arr.shape)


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
