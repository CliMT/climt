"""Differentiable JAX kernel for ``HuangCondensation``.

Mirrors :func:`climt._components.simcloud.condensation._huang_q_sat_and_slope`
and :func:`climt._components.simcloud.condensation._condensation_kernel`.
Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp


def huang_q_sat_and_slope_jax(T, p, params):
    """Saturation specific humidity (kg/kg) and d q_sat / dT (kg/kg/K) on JAX.

    Uses Huang (2018) mixed-phase water fits when ``params.is_water`` is True,
    or the active condensible's Rankine-Kirchhoff curve otherwise.
    """
    T = jnp.asarray(T)
    p = jnp.asarray(p)

    if not params.is_water:
        T_safe = jnp.maximum(T, 1.0)
        es = (
            params.sat_p_ref
            * jnp.power(T_safe / params.sat_T_ref, params.sat_a)
            * jnp.exp(params.sat_b * (1.0 / params.sat_T_ref - 1.0 / T_safe))
        )
        dlnes = params.sat_a / T_safe + params.sat_b / (T_safe * T_safe)
        denom = p - (1.0 - params.epsilon) * es
        low = denom < 1.0
        denom_safe = jnp.where(low, 1.0, denom)
        q_sat = jnp.where(low, params.epsilon * es, params.epsilon * es / denom_safe)
        dq_sat_dT = jnp.where(
            low,
            params.epsilon * es * dlnes,
            params.epsilon * p * es * dlnes / (denom_safe * denom_safe),
        )
        return q_sat, dq_sat_dT

    tc_raw = T - 273.15
    floored = tc_raw < -100.0
    tc = jnp.where(floored, -100.0, tc_raw)

    span = params.T_max - params.T_min
    f_raw = (T - params.T_min) / span
    f = jnp.clip(f_raw, 0.0, 1.0)
    in_ramp = (f_raw > 0.0) & (f_raw < 1.0)
    df = jnp.where(in_ramp, 1.0 / span, 0.0)

    es_w = jnp.exp(34.4942 - 4924.99 / (tc + 237.1)) / jnp.power(tc + 105.0, 1.57)
    es_i = jnp.exp(43.4942 - 6545.8 / (tc + 278.0)) / jnp.power(tc + 868.0, 2.0)

    dlnes_w = jnp.where(
        floored,
        0.0,
        4924.99 / ((tc + 237.1) ** 2) - 1.57 / (tc + 105.0),
    )
    dlnes_i = jnp.where(
        floored,
        0.0,
        6545.8 / ((tc + 278.0) ** 2) - 2.0 / (tc + 868.0),
    )

    es = f * es_w + (1.0 - f) * es_i
    des_dT = f * es_w * dlnes_w + (1.0 - f) * es_i * dlnes_i + df * (es_w - es_i)

    denom = p - (1.0 - params.epsilon) * es
    low = denom < 1.0
    denom_safe = jnp.where(low, 1.0, denom)
    q_sat = jnp.where(low, params.epsilon * es, params.epsilon * es / denom_safe)
    dq_sat_dT = jnp.where(
        low,
        params.epsilon * des_dT,
        params.epsilon * p * des_dT / (denom_safe * denom_safe),
    )
    return q_sat, dq_sat_dT


def huang_condensation_jax(T, q, p, p_int, params):
    """Vectorised grid-scale condensation on JAX over ``(nlev, ncol)``."""
    q_sat, dqsat_dT = huang_q_sat_and_slope_jax(T, p, params)
    supersat = q > q_sat

    f_liq = jnp.clip((T - params.T_min) / (params.T_max - params.T_min), 0.0, 1.0)
    L = params.Lv + (1.0 - f_liq) * params.Lf

    condensed_q = jnp.where(
        supersat,
        (q - q_sat) / (1.0 + L / params.Cpd * dqsat_dT),
        0.0,
    )
    new_q = q - condensed_q
    new_T = T + L / params.Cpd * condensed_q

    dp = p_int[:-1] - p_int[1:]
    precip = jnp.sum(condensed_q * dp / params.g, axis=0)
    return new_T, new_q, precip
