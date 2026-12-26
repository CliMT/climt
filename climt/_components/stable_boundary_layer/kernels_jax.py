"""Differentiable JAX kernel for ``StableBoundaryLayer`` (Louis 1979).

The diffusivity and surface-layer quantities come from ``diffusivity.py``;
the rest mirrors ``_stable_boundary_layer_kernel`` in ``component.py``. Not
imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp

from ..._core.surface_fluxes import bulk_conductance, bulk_fluxes, bulk_stress
from ..._core.tridiagonal_jax import solve_tridiagonal_jax
from .diffusivity import (
    bulk_richardson_number,
    gusty_wind_speed,
    louis_column,
    stability_function,
    surface_c,
)


def diffuse_profile_jax(
    profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
):
    """Batched implicit vertical diffusion via ``solve_tridiagonal_jax``.

    Args:
        profile, p: ``(nlev, ncol)``
        p_int: ``(nlev + 1, ncol)``
        rho, diff: ``(nlev - 1, ncol)``
        surface_exchange, surface_source: ``(ncol,)``
    """
    dp_layer = p_int[:-1] - p_int[1:]
    coeff = g * g * rho * rho * diff * dt / (p[:-1] - p[1:])
    diag_m_inner = coeff / dp_layer[1:]
    diag_p_inner = coeff / dp_layer[:-1]

    zeros_row = jnp.zeros((1, profile.shape[1]), dtype=profile.dtype)
    diag_m = jnp.concatenate([zeros_row, diag_m_inner], axis=0)
    diag_p = jnp.concatenate([diag_p_inner, zeros_row], axis=0)
    diag = (1.0 + diag_m + diag_p).at[0].add(surface_exchange)
    rhs = profile.at[0].add(surface_source)

    sol_T = solve_tridiagonal_jax(
        -diag_m_inner.T, diag.T, -diag_p_inner.T, rhs.T
    )
    return sol_T.T


def louis_drag_jax(
    T0,
    q0,
    u0,
    v0,
    p0,
    ps,
    Ts,
    qs,
    z0,
    Rd,
    Cp,
    g,
    k,
    eps_v,
    P0,
    b,
    c_star_m,
    c_star_h,
    R,
    gust,
    long_tail,
):
    """Louis (1979) surface drag coefficients (eqs. 11-14, 20) on JAX arrays."""
    z1, _, Ri_B = bulk_richardson_number(
        T0, q0, u0, v0, p0, ps, Ts, qs, Rd, Cp, g, eps_v, P0, gust, jnp
    )
    log_z = jnp.log(z1 / z0)
    a2 = k * k / (log_z * log_z)
    C_m = a2 * stability_function(
        Ri_B, surface_c(a2, z1, z0, b, c_star_m, jnp), b, long_tail, jnp
    )
    C_h = (
        a2
        * stability_function(
            Ri_B, surface_c(a2, z1, z0, b, c_star_h, jnp), b, long_tail, jnp
        )
        / R
    )
    return C_m, C_h


def stable_boundary_layer_jax(
    T,
    Ts,
    p,
    p_int,
    ps,
    q,
    qs,
    v,
    u,
    sensible,
    latent,
    C_m,
    C_h,
    params,
    dt,
    flux_mode,
    diffuse_dse,
    long_tail,
    liquid_density=None,
    report_response=False,
    tracers=(),
):
    """Vectorised Louis (1979) boundary-layer step on JAX over ``(nlev, ncol)``."""
    Rd = params.Rd
    Cp = params.Cp
    g = params.g
    eps_v = params.eps_v

    column = louis_column(T, q, u, v, p, p_int, ps, params, long_tail, jnp)
    rho, K_m, K_h = column.rho, column.K_m, column.K_h

    if diffuse_dse:
        geopotential_T = g * column.z / Cp
    else:
        geopotential_T = jnp.zeros_like(T)

    wind = gusty_wind_speed(u[0], v[0], params.gust, jnp)
    rho_1 = p[0] / (Rd * (1.0 + eps_v * q[0]) * T[0])
    cond_m = bulk_conductance(rho_1, C_m, wind)
    cond_h = bulk_conductance(rho_1, C_h, wind)

    dp0 = p_int[0] - p_int[1]
    beta_m = g * cond_m * dt / dp0
    beta_h = g * cond_h * dt / dp0
    zeros_col = jnp.zeros_like(Ts)
    if flux_mode == 1:
        exchange_h = beta_h
        source_T = beta_h * Ts
        source_q = beta_h * qs
    elif flux_mode == 2:
        exchange_h = zeros_col
        source_T = g * dt * sensible / (Cp * dp0)
        source_q = g * dt * latent / (params.Lv * dp0)
    else:
        exchange_h = zeros_col
        source_T = zeros_col
        source_q = zeros_col
    exchange_m = zeros_col if flux_mode == 0 else beta_m

    new_T = (
        diffuse_profile_jax(
            T + geopotential_T, p, p_int, rho, K_h, dt, g, exchange_h, source_T
        )
        - geopotential_T
    )
    new_q = diffuse_profile_jax(
        q, p, p_int, rho, K_h, dt, g, exchange_h, source_q
    )
    new_tracers = [
        diffuse_profile_jax(
            tracer, p, p_int, rho, K_h, dt, g, zeros_col, zeros_col
        )
        for tracer in tracers
    ]
    new_v = diffuse_profile_jax(
        v, p, p_int, rho, K_m, dt, g, exchange_m, zeros_col
    )
    new_u = diffuse_profile_jax(
        u, p, p_int, rho, K_m, dt, g, exchange_m, zeros_col
    )

    fluxes = bulk_fluxes(
        wind_speed=wind,
        surface_temperature=Ts,
        air_temperature=new_T[0] + geopotential_T[0],
        surface_specific_humidity=qs,
        air_specific_humidity=new_q[0],
        air_density=rho_1,
        bulk_coefficient=C_h,
        latent_heat=params.Lv,
        heat_capacity=Cp,
        liquid_density=liquid_density,
    )
    applied_sensible = fluxes["sensible_heat_flux"]
    applied_latent = fluxes["latent_heat_flux"]
    east_stress, north_stress = bulk_stress(wind, new_u[0], new_v[0], rho_1, C_m)

    out_response = {}
    if report_response:
        gamma = diffuse_profile_jax(
            jnp.zeros_like(T), p, p_int, rho, K_h, dt, g, zeros_col,
            jnp.ones_like(Ts),
        )[0]
        out_response["air_response"] = gamma * g * dt / dp0

    return {
        **out_response,
        "air_temperature": new_T,
        "specific_humidity": new_q,
        "northward_wind": new_v,
        "eastward_wind": new_u,
        "tracers": new_tracers,
        "surface_downward_northward_stress": north_stress,
        "surface_downward_eastward_stress": east_stress,
        "surface_upward_sensible_heat_flux": applied_sensible,
        "surface_upward_latent_heat_flux": applied_latent,
    }
