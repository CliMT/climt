"""Differentiable JAX kernel for ``StableBoundaryLayer`` (Louis 1979).

Mirrors ``climt._components.stable_boundary_layer.stability`` and
``_stable_boundary_layer_kernel`` in ``component.py``. Not imported by
``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp

from ..._core.surface_fluxes import (
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_DERIVATIVE,
    bulk_conductance,
    bulk_flux_derivatives,
    bulk_fluxes,
    bulk_stress,
)
from ..._core.tridiagonal_jax import solve_tridiagonal_jax


def stability_function_jax(Ri, c, b, long_tail):
    """Louis (1979) stability factor F(Ri) on JAX arrays."""
    unstable = Ri < 0.0
    neg_ri_safe = jnp.where(unstable, -Ri, 1.0)
    f_unstable = 1.0 - b * Ri / (1.0 + c * jnp.sqrt(neg_ri_safe))

    b_prime = 0.5 * b
    if long_tail:
        one_plus_ri_safe = jnp.where(unstable, 1.0, 1.0 + Ri)
        f_stable = 1.0 / (1.0 + 2.0 * b_prime * Ri / jnp.sqrt(one_plus_ri_safe))
    else:
        denom_safe = jnp.where(unstable, 1.0, 1.0 + b_prime * Ri)
        f_stable = 1.0 / (denom_safe * denom_safe)
    return jnp.where(unstable, f_unstable, f_stable)


def surface_c_jax(a2, z, z0, b, c_star):
    """Eq. 20: ``c = C* a^2 b sqrt(z / z0)`` for the surface layer."""
    return c_star * a2 * b * jnp.sqrt(z / z0)


def interface_c_jax(length, z_lower, z_upper, b, c_star):
    """Eq. 24 (corrected) between two levels."""
    dz = z_upper - z_lower
    ratio = jnp.power((z_lower + dz) / z_lower, 1.0 / 3.0) - 1.0
    return (
        c_star
        * length
        * length
        * b
        * jnp.power(ratio, 1.5)
        / (jnp.sqrt(z_lower) * jnp.power(dz, 1.5))
    )


def mixing_length_jax(z, k, lam):
    """Eq. 22 (Blackadar 1962): ``l = k z / (1 + k z / lambda)``."""
    return k * z / (1.0 + k * z / lam)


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


def diffuse_profile_with_response_jax(
    profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
):
    """Batched implicit vertical diffusion with level-0 surface response.

    Matches ``_diffuse_profile_with_response`` in
    ``climt._components.simple_boundary_layer.component``: solves the same
    tridiagonal system as :func:`diffuse_profile_jax` for both ``rhs`` and
    ``surface_exchange * e_0``.

    Args:
        profile, p: ``(nlev, ncol)``
        p_int: ``(nlev + 1, ncol)``
        rho, diff: ``(nlev - 1, ncol)``
        surface_exchange, surface_source: ``(ncol,)``

    Returns:
        ``(new_profile, response)`` with shapes ``(nlev, ncol)`` and
        ``(ncol,)``, where ``response = d(new_profile[0]) / d(X_s)`` for
        ``surface_source = surface_exchange * X_s``.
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

    lower_T = -diag_m_inner.T
    diag_T = diag.T
    upper_T = -diag_p_inner.T
    sol_T = solve_tridiagonal_jax(lower_T, diag_T, upper_T, rhs.T)

    unit_rhs = jnp.zeros_like(profile).at[0].set(surface_exchange)
    resp_T = solve_tridiagonal_jax(lower_T, diag_T, upper_T, unit_rhs.T)
    return sol_T.T, resp_T[:, 0]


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
    kappa = Rd / Cp
    z1 = Rd * (1.0 + eps_v * q0) * T0 / g * jnp.log(ps / p0)
    theta_v0 = T0 * jnp.power(P0 / p0, kappa) * (1.0 + eps_v * q0)
    theta_v_s = Ts * jnp.power(P0 / ps, kappa) * (1.0 + eps_v * qs)
    wind = jnp.sqrt(u0 * u0 + v0 * v0 + gust * gust)
    log_z = jnp.log(z1 / z0)
    a2 = k * k / (log_z * log_z)
    Ri_B = g * z1 * (theta_v0 - theta_v_s) / (theta_v_s * wind * wind)
    C_m = a2 * stability_function_jax(
        Ri_B, surface_c_jax(a2, z1, z0, b, c_star_m), b, long_tail
    )
    C_h = (
        a2
        * stability_function_jax(
            Ri_B, surface_c_jax(a2, z1, z0, b, c_star_h), b, long_tail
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
    evap_efficiency=None,
    sens_corr=None,
    lat_corr=None,
    sat_params=None,
    dqsat_step=0.01,
):
    """Vectorised Louis (1979) boundary-layer step on JAX over ``(nlev, ncol)``."""
    Rd = params.Rd
    Cp = params.Cp
    g = params.g
    k = params.k
    eps_v = params.eps_v
    kappa = Rd / Cp

    z0_mid = Rd * (1.0 + eps_v * q[0]) * T[0] / g * jnp.log(ps / p[0])
    T_int = 0.5 * (T[:-1] + T[1:])
    q_int = 0.5 * (q[:-1] + q[1:])
    dz_step = Rd * (1.0 + eps_v * q_int) * T_int / g * jnp.log(p[:-1] / p[1:])
    z_mid = jnp.cumsum(
        jnp.concatenate([z0_mid[None, :], dz_step], axis=0), axis=0
    )

    if diffuse_dse:
        geopotential_T = g * z_mid / Cp
    else:
        geopotential_T = jnp.zeros_like(T)

    theta_v = T * jnp.power(params.P0 / p, kappa) * (1.0 + eps_v * q)

    rho = p_int[1:-1] / (Rd * (1.0 + eps_v * q_int) * T_int)
    dz = z_mid[1:] - z_mid[:-1]
    z_if = 0.5 * (z_mid[:-1] + z_mid[1:])
    du = u[1:] - u[:-1]
    dv = v[1:] - v[:-1]
    shear = jnp.sqrt((du * du + dv * dv) / (dz * dz) + params.s_min * params.s_min)
    theta_mean = 0.5 * (theta_v[:-1] + theta_v[1:])
    Ri = g * (theta_v[1:] - theta_v[:-1]) / (theta_mean * shear * shear * dz)
    length = mixing_length_jax(z_if, k, params.lam)
    c_m = interface_c_jax(length, z_mid[:-1], z_mid[1:], params.b, params.c_star_m)
    c_h = interface_c_jax(length, z_mid[:-1], z_mid[1:], params.b, params.c_star_h)
    K_m = length * length * shear * stability_function_jax(Ri, c_m, params.b, long_tail)
    K_h = length * length * shear * stability_function_jax(Ri, c_h, params.b, long_tail)

    wind = jnp.sqrt(u[0] * u[0] + v[0] * v[0] + params.gust * params.gust)
    rho_1 = p[0] / (Rd * (1.0 + eps_v * q[0]) * T[0])
    cond_m = bulk_conductance(rho_1, C_m, wind)
    cond_h = bulk_conductance(rho_1, C_h, wind)

    dp0 = p_int[0] - p_int[1]
    beta_m = g * cond_m * dt / dp0
    beta_h = g * cond_h * dt / dp0
    zeros_col = jnp.zeros_like(Ts)
    if flux_mode == 1:
        exchange_h = beta_h
        exchange_q = beta_h
        source_T = beta_h * Ts
        source_q = beta_h * qs
    elif flux_mode == 2:
        exchange_h = zeros_col
        exchange_q = zeros_col
        source_T = g * dt * sensible / (Cp * dp0)
        source_q = g * dt * latent / (params.Lv * dp0)
    elif flux_mode == 3:
        from ..simcloud.condensation_jax import huang_q_sat_and_slope_jax

        q_sat_s, _ = huang_q_sat_and_slope_jax(Ts, ps, sat_params)
        q_sat_hi, _ = huang_q_sat_and_slope_jax(Ts + dqsat_step, ps, sat_params)
        q_sat_lo, _ = huang_q_sat_and_slope_jax(Ts - dqsat_step, ps, sat_params)
        dq_sat = (q_sat_hi - q_sat_lo) / (2.0 * dqsat_step)
        beta_q = jnp.ones_like(Ts) if evap_efficiency is None else evap_efficiency
        sh_corr = zeros_col if sens_corr is None else sens_corr
        lh_corr = zeros_col if lat_corr is None else lat_corr
        exchange_h = beta_h
        exchange_q = beta_q * beta_h
        source_T = beta_h * Ts + g * dt * sh_corr / (Cp * dp0)
        source_q = exchange_q * q_sat_s + g * dt * lh_corr / (params.Lv * dp0)
    else:
        exchange_h = zeros_col
        exchange_q = zeros_col
        source_T = zeros_col
        source_q = zeros_col
    exchange_m = zeros_col if flux_mode == 0 else beta_m

    if flux_mode == 3:
        new_s, r_T = diffuse_profile_with_response_jax(
            T + geopotential_T, p, p_int, rho, K_h, dt, g, exchange_h, source_T
        )
        new_T = new_s - geopotential_T
        new_q, r_q = diffuse_profile_with_response_jax(
            q, p, p_int, rho, K_h, dt, g, exchange_q, source_q
        )
        qs_flux = q_sat_s
        beta_flux = beta_q
    else:
        new_T = (
            diffuse_profile_jax(
                T + geopotential_T, p, p_int, rho, K_h, dt, g, exchange_h, source_T
            )
            - geopotential_T
        )
        new_q = diffuse_profile_jax(
            q, p, p_int, rho, K_h, dt, g, exchange_q, source_q
        )
        qs_flux = qs
        beta_flux = 1.0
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
        surface_specific_humidity=qs_flux,
        air_specific_humidity=new_q[0],
        air_density=rho_1,
        bulk_coefficient=C_h,
        latent_heat=params.Lv,
        beta=beta_flux,
        heat_capacity=Cp,
        liquid_density=liquid_density,
    )
    applied_sensible = fluxes["sensible_heat_flux"]
    applied_latent = fluxes["latent_heat_flux"]
    east_stress, north_stress = bulk_stress(wind, new_u[0], new_v[0], rho_1, C_m)

    out = {
        "air_temperature": new_T,
        "specific_humidity": new_q,
        "northward_wind": new_v,
        "eastward_wind": new_u,
        "surface_downward_northward_stress": north_stress,
        "surface_downward_eastward_stress": east_stress,
        "surface_upward_sensible_heat_flux": applied_sensible,
        "surface_upward_latent_heat_flux": applied_latent,
    }
    if flux_mode == 3:
        d_sh_bare, d_lh_bare = bulk_flux_derivatives(
            wind_speed=wind,
            air_density=rho_1,
            saturation_humidity_derivative=dq_sat,
            bulk_coefficient=C_h,
            latent_heat=params.Lv,
            beta=beta_q,
            heat_capacity=Cp,
        )
        out[SENSIBLE_FLUX_DERIVATIVE] = d_sh_bare * (1.0 - r_T)
        out[LATENT_FLUX_DERIVATIVE] = d_lh_bare * (1.0 - r_q)
    return out
