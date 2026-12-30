"""Differentiable JAX kernel for ``HuangCondensation``.

Mirrors :func:`climt._components.simcloud.condensation._condensation_kernel`;
the saturation humidity is :func:`climt._core.saturation_jax.huang_q_sat_and_slope_jax`.
Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp
from jax import lax

from ..._core.saturation_jax import huang_q_sat_and_slope_jax


def huang_condensation_jax(T, q, p, p_int, params):
    """Vectorised grid-scale condensation on JAX over ``(nlev, ncol)``.

    A ``lax.scan`` from the top of the column down, as in the NumPy kernel:
    each level first melts the ice falling into it (if warmer than
    ``params.T_freeze``, cooling no further than that), then condenses its
    excess vapour at the cooled temperature and adds its ice to what falls on.
    Ice still frozen at the ground is melted by the lowest level.
    """
    dp = p_int[:-1] - p_int[1:]

    def level(ice, inputs):
        T_k, q_k, p_k, dp_k = inputs
        room = params.Cpd * (T_k - params.T_freeze) * dp_k / (params.g * params.Lf)
        melt = jnp.minimum(ice, jnp.clip(room, 0.0, None))
        T_k = T_k - params.Lf * params.g * melt / (params.Cpd * dp_k)
        ice = ice - melt

        q_sat, dqsat_dT = huang_q_sat_and_slope_jax(T_k, p_k, params)
        f_liq = jnp.clip((T_k - params.T_min) / (params.T_max - params.T_min), 0.0, 1.0)
        L = params.Lv + (1.0 - f_liq) * params.Lf
        condensed_q = jnp.where(
            q_k > q_sat,
            (q_k - q_sat) / (1.0 + L / params.Cpd * dqsat_dT),
            0.0,
        )
        condensed = condensed_q * dp_k / params.g
        ice = ice + (1.0 - f_liq) * condensed
        return ice, (T_k + L / params.Cpd * condensed_q, q_k - condensed_q, condensed)

    ice_left, (new_T, new_q, condensed) = lax.scan(
        level, jnp.zeros_like(T[0]), (T, q, p, dp), reverse=True
    )
    new_T = new_T.at[0].add(-params.Lf * params.g * ice_left / (params.Cpd * dp[0]))
    return new_T, new_q, jnp.sum(condensed, axis=0)
