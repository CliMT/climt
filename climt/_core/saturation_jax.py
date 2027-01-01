"""JAX twins of :mod:`climt._core.saturation`, differentiable in T and p.

Not imported by ``climt`` on package import, so ``import climt`` stays free of
JAX.
"""
import jax.numpy as jnp


def huang_es_liquid_jax(tc):
    """Saturation vapour pressure over liquid water, Pa, from deg C (floored)."""
    return jnp.exp(34.4942 - 4924.99 / (tc + 237.1)) / jnp.power(tc + 105.0, 1.57)


def huang_es_ice_jax(tc):
    """Saturation vapour pressure over ice, Pa, from deg C (floored)."""
    return jnp.exp(43.4942 - 6545.8 / (tc + 278.0)) / jnp.power(tc + 868.0, 2.0)


def huang_dlnes_liquid_jax(tc):
    """d ln e_s / dT of ``huang_es_liquid_jax``, 1/K, from deg C. Where
    the fit is held at its floor the caller takes 0."""
    return 4924.99 / ((tc + 237.1) ** 2) - 1.57 / (tc + 105.0)


def huang_dlnes_ice_jax(tc):
    """d ln e_s / dT of ``huang_es_ice_jax``, 1/K, from deg C. Where the
    fit is held at its floor the caller takes 0."""
    return 6545.8 / ((tc + 278.0) ** 2) - 2.0 / (tc + 868.0)


def huang_es_jax(tc, lf):
    """Mixed-phase saturation vapour pressure, Pa, from deg C (floored) and
    liquid fraction ``lf``."""
    return lf * huang_es_liquid_jax(tc) + (1.0 - lf) * huang_es_ice_jax(tc)


def rk_es_jax(T, params):
    """Rankine-Kirchhoff saturation vapour pressure, Pa, of a condensible other
    than water (``_rk_es_and_dlnes_dT``)."""
    T_safe = jnp.maximum(T, 1.0)
    return (
        params.sat_p_ref
        * jnp.power(T_safe / params.sat_T_ref, params.sat_a)
        * jnp.exp(params.sat_b * (1.0 / params.sat_T_ref - 1.0 / T_safe))
    )


def saturation_es_jax(T, lf, params):
    """Saturation vapour pressure, Pa: Huang's fits with liquid fraction
    ``lf``, or the condensible's own curve (``lf`` unused)."""
    if params.is_water:
        return huang_es_jax(jnp.maximum(T - 273.15, -100.0), lf)
    return rk_es_jax(T, params)


def huang_q_sat_and_slope_jax(T, p, params):
    """Saturation specific humidity (kg/kg) and d q_sat / dT (kg/kg/K).

    Twin of :func:`climt._core.saturation.huang_q_sat_and_slope`, on arrays.
    """
    T = jnp.asarray(T)
    p = jnp.asarray(p)

    if not params.is_water:
        T_safe = jnp.maximum(T, 1.0)
        es = rk_es_jax(T, params)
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

    es_w = huang_es_liquid_jax(tc)
    es_i = huang_es_ice_jax(tc)

    dlnes_w = jnp.where(floored, 0.0, huang_dlnes_liquid_jax(tc))
    dlnes_i = jnp.where(floored, 0.0, huang_dlnes_ice_jax(tc))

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
