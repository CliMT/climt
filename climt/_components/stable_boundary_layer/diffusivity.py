"""Louis (1979) diffusivity and surface-layer quantities on whole arrays.

One source for NumPy and JAX: every function takes the array module as ``xp``.
``stability.py`` holds the same formulas for scalars, which the numba column
kernel calls and which is the reference for this module. Arrays are
``(nlev, ncol)``, level 0 at the ground.
"""
from typing import NamedTuple


class LouisColumn(NamedTuple):
    z: object            # (nlev, ncol), m, hypsometric, as in the numba kernel
    z_interface: object  # (nlev + 1, ncol), m
    rho: object          # (nlev - 1, ncol), at interior interfaces
    K_m: object          # (nlev - 1, ncol)
    K_h: object          # (nlev - 1, ncol)


def stability_function(Ri, c, b, long_tail, xp):
    """Louis (1979) stability factor F(Ri). ``long_tail`` is a Python bool."""
    unstable = Ri < 0.0
    # The unused branch gets safe values, so that gradients stay finite.
    neg_ri_safe = xp.where(unstable, -Ri, 1.0)
    f_unstable = 1.0 - b * Ri / (1.0 + c * xp.sqrt(neg_ri_safe))

    b_prime = 0.5 * b
    if long_tail:
        one_plus_ri_safe = xp.where(unstable, 1.0, 1.0 + Ri)
        f_stable = 1.0 / (1.0 + 2.0 * b_prime * Ri / xp.sqrt(one_plus_ri_safe))
    else:
        denom_safe = xp.where(unstable, 1.0, 1.0 + b_prime * Ri)
        f_stable = 1.0 / (denom_safe * denom_safe)
    return xp.where(unstable, f_unstable, f_stable)


def surface_c(a2, z, z0, b, c_star, xp):
    """Eq. 20: ``c = C* a^2 b sqrt(z / z0)`` for the surface layer."""
    return c_star * a2 * b * xp.sqrt(z / z0)


def interface_c(length, z_lower, z_upper, b, c_star, xp):
    """Eq. 24 (corrected) between two levels."""
    dz = z_upper - z_lower
    ratio = xp.power((z_lower + dz) / z_lower, 1.0 / 3.0) - 1.0
    return (
        c_star
        * length
        * length
        * b
        * xp.power(ratio, 1.5)
        / (xp.sqrt(z_lower) * xp.power(dz, 1.5))
    )


def mixing_length(z, k, lam):
    """Eq. 22 (Blackadar 1962): ``l = k z / (1 + k z / lambda)``."""
    return k * z / (1.0 + k * z / lam)


def hypsometric_thickness(T, q, p_lower, p_upper, Rd, g, eps_v, xp):
    """Depth (m) between two pressures of air at temperature T and humidity q."""
    return Rd * (1.0 + eps_v * q) * T / g * xp.log(p_lower / p_upper)


def virtual_potential_temperature(T, q, p, P0, kappa, eps_v, xp):
    """``T (P0 / p)^kappa (1 + eps_v q)``."""
    return T * xp.power(P0 / p, kappa) * (1.0 + eps_v * q)


def gusty_wind_speed(u, v, gust, xp):
    """Wind speed with ``gust`` added in quadrature."""
    return xp.sqrt(u * u + v * v + gust * gust)


def layer_heights(T, q, p, p_int, ps, Rd, g, eps_v, xp):
    """Hypsometric heights (m) above the ground of the layers, ``(nlev, ncol)``,
    and of the interfaces, ``(nlev + 1, ncol)``.

    The interface heights interpolate the layer heights linearly in ln p; the
    top one mirrors the interface below it through the top layer, because the
    top pressure may be zero.
    """
    z0_mid = hypsometric_thickness(T[0], q[0], ps, p[0], Rd, g, eps_v, xp)
    dz_step = hypsometric_thickness(
        0.5 * (T[:-1] + T[1:]), 0.5 * (q[:-1] + q[1:]), p[:-1], p[1:], Rd, g, eps_v, xp)
    z_mid = xp.cumsum(
        xp.concatenate([z0_mid[None, :], dz_step], axis=0), axis=0
    )
    weight = xp.log(p[:-1] / p_int[1:-1]) / xp.log(p[:-1] / p[1:])
    z_inner = z_mid[:-1] + weight * (z_mid[1:] - z_mid[:-1])
    z_bottom = xp.zeros_like(z_mid[:1])
    z_below = xp.concatenate([z_bottom, z_inner], axis=0)
    z_top = 2.0 * z_mid[-1:] - z_below[-1:]
    return z_mid, xp.concatenate([z_below, z_top], axis=0)


def louis_column(T, q, u, v, p, p_int, ps, params, long_tail, xp):
    """Heights, interface densities and Louis diffusivities of the columns.

    ``params`` is a ``StableBoundaryLayerParams``; the heights are those of
    ``layer_heights``.
    """
    Rd = params.Rd
    g = params.g
    eps_v = params.eps_v
    kappa = Rd / params.Cp

    z_mid, z_interface = layer_heights(T, q, p, p_int, ps, Rd, g, eps_v, xp)
    T_int = 0.5 * (T[:-1] + T[1:])
    q_int = 0.5 * (q[:-1] + q[1:])

    theta_v = virtual_potential_temperature(T, q, p, params.P0, kappa, eps_v, xp)

    rho = p_int[1:-1] / (Rd * (1.0 + eps_v * q_int) * T_int)
    dz = z_mid[1:] - z_mid[:-1]
    z_if = 0.5 * (z_mid[:-1] + z_mid[1:])
    du = u[1:] - u[:-1]
    dv = v[1:] - v[:-1]
    shear = xp.sqrt((du * du + dv * dv) / (dz * dz) + params.s_min * params.s_min)
    theta_mean = 0.5 * (theta_v[:-1] + theta_v[1:])
    Ri = g * (theta_v[1:] - theta_v[:-1]) / (theta_mean * shear * shear * dz)
    # Eq. 24 takes the lower level as z; l takes the mean of the two heights.
    length = mixing_length(z_if, params.k, params.lam)
    c_m = interface_c(length, z_mid[:-1], z_mid[1:], params.b, params.c_star_m, xp)
    c_h = interface_c(length, z_mid[:-1], z_mid[1:], params.b, params.c_star_h, xp)
    K_m = length * length * shear * stability_function(Ri, c_m, params.b, long_tail, xp)
    K_h = length * length * shear * stability_function(Ri, c_h, params.b, long_tail, xp)

    return LouisColumn(z_mid, z_interface, rho, K_m, K_h)


def bulk_richardson_number(
    T0, q0, u0, v0, p0, ps, Ts, qs, Rd, Cp, g, eps_v, P0, gust, xp
):
    """Height of the lowest level, gusty wind speed and bulk Richardson number."""
    kappa = Rd / Cp
    z1 = hypsometric_thickness(T0, q0, ps, p0, Rd, g, eps_v, xp)
    theta_v0 = virtual_potential_temperature(T0, q0, p0, P0, kappa, eps_v, xp)
    theta_v_s = virtual_potential_temperature(Ts, qs, ps, P0, kappa, eps_v, xp)
    wind = gusty_wind_speed(u0, v0, gust, xp)
    Ri_B = g * z1 * (theta_v0 - theta_v_s) / (theta_v_s * wind * wind)
    return z1, wind, Ri_B
