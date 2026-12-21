"""Vectorised surface-layer drag and height interpolation (NumPy).

Column-wise versions of ``BestSurfaceLayer.__call__`` and
``SurfaceLayer.interpolate_to_height`` from
``climt._components.second_best.processes.surface_layer``, with the same
formulas and clamps. The private ``_*`` functions take an array namespace
``xp`` so that ``kernels_jax`` can reuse them with ``jax.numpy``.
"""
import numpy as np


def _best_drag(xp, z1, z0, wind, t_surf, t_air, over_sea, kappa, g):
    U = xp.maximum(wind, 1e-3)
    c_dn = (kappa / (xp.log(z1) - xp.log(z0))) ** 2
    zeta = xp.exp(-kappa / xp.sqrt(c_dn))
    # Ri < 0 unstable (t_surf > t_air)
    Ri = -(g * z1 / (t_surf * U * U)) * (t_surf - t_air)
    eps = xp.where(over_sea, 1.0, 0.01)
    unstable = Ri < 0.0
    root = xp.sqrt(xp.abs(Ri) / zeta)
    c_dm = xp.where(
        unstable,
        c_dn * (1 - 8 * Ri / (1 + 56.768 * c_dn * root)),
        c_dn * ((1 - 4 * eps * Ri) ** 2) / (1 + 8 * (1 - eps) * Ri),
    )
    c_dh = xp.where(
        unstable,
        c_dn * (1 - 12 * Ri / (1 + 41.801 * c_dn * root)),
        c_dn * ((1 - 4 * eps * Ri) / (1 + (6 - 4 * eps) * Ri)) ** 2,
    )
    return c_dm, c_dh, c_dn


def _interpolate_wind(xp, c_dm, z0, z1, z_target, level_speed, kappa):
    ln_mid = xp.log(z1 / z0)
    ln_tgt = xp.log(z_target / z0)
    psi_m = ln_mid - kappa / xp.sqrt(c_dm)
    denom = ln_mid - psi_m
    weight = xp.clip((ln_tgt - psi_m * (z_target / z1)) / denom, 0.0, 1.0)
    return level_speed * weight


def _interpolate_scalar(xp, c_dm, c_dh, z0, z1, z_target, surface_value,
                        level_value, kappa):
    ln_mid = xp.log(z1 / z0)
    ln_tgt = xp.log(z_target / z0)
    psi_h = ln_mid - kappa * xp.sqrt(c_dm) / c_dh
    denom = ln_mid - psi_h
    weight = xp.clip((ln_tgt - psi_h * (z_target / z1)) / denom, 0.0, 1.0)
    return surface_value + (level_value - surface_value) * weight


def best_drag(z1, z0, wind, t_surf, t_air, over_sea, kappa, g):
    """BEST bulk drag coefficients per column.

    ``over_sea`` is a boolean array (True for "sea"/"sea_ice") that selects
    the stability factor eps = 1.0, else 0.01. Returns (c_dm, c_dh, c_dn).
    """
    return _best_drag(np, z1, z0, wind, t_surf, t_air, over_sea, kappa, g)


def interpolate_wind(c_dm, z0, z1, z_target, level_speed, kappa):
    """Wind speed at ``z_target`` from the speed ``level_speed`` at ``z1``."""
    return _interpolate_wind(np, c_dm, z0, z1, z_target, level_speed, kappa)


def interpolate_scalar(c_dm, c_dh, z0, z1, z_target, surface_value,
                       level_value, kappa):
    """Scalar at ``z_target`` between the surface (at z0) and ``z1``."""
    return _interpolate_scalar(np, c_dm, c_dh, z0, z1, z_target,
                               surface_value, level_value, kappa)


def lowest_level_height(xp, t1, p1, ps, rd, g):
    """Geometric height of the lowest model level above the surface, floored at 2 m."""
    return xp.maximum((rd * t1 / g) * xp.log(ps / p1), 2.0)


def _floored_wind_speed(xp, u1, v1, min_wind):
    # Double where: same values as sqrt(u1^2 + v1^2), but a finite JAX
    # gradient at u1 = v1 = 0.
    sq = u1 * u1 + v1 * v1
    safe = xp.where(sq > 0, sq, 1.0)
    speed = xp.where(sq > 0, xp.sqrt(safe), 0.0)
    return xp.maximum(speed, min_wind)


def _surface_layer_fields(xp, t1, q1, u1, v1, p1, ps, ts, qs, over_sea,
                          z0, min_wind, kappa, g, rd):
    z1 = lowest_level_height(xp, t1, p1, ps, rd, g)
    wind = _floored_wind_speed(xp, u1, v1, min_wind)
    c_dm, c_dh, _ = _best_drag(xp, z1, z0, wind, ts, t1, over_sea, kappa, g)
    t2m = _interpolate_scalar(xp, c_dm, c_dh, z0, z1, 2.0, ts, t1, kappa)
    q2m = _interpolate_scalar(xp, c_dm, c_dh, z0, z1, 2.0, qs, q1, kappa)
    weight = _interpolate_wind(xp, c_dm, z0, z1, 10.0, 1.0, kappa)
    return t2m, q2m, weight * u1, weight * v1


def surface_layer_fields(t1, q1, u1, v1, p1, ps, ts, qs, over_sea,
                         z0, min_wind, kappa, g, rd):
    """(T2m, q2m, U10, V10) per column from lowest-level and surface fields."""
    return _surface_layer_fields(np, t1, q1, u1, v1, p1, ps, ts, qs, over_sea,
                                 z0, min_wind, kappa, g, rd)


def _surface_layer_drag(xp, t1, u1, v1, p1, ps, ts, z0, over_sea, min_wind,
                        kappa, g, rd):
    z1 = lowest_level_height(xp, t1, p1, ps, rd, g)
    wind = _floored_wind_speed(xp, u1, v1, min_wind)
    c_dm, c_dh, _ = _best_drag(xp, z1, z0, wind, ts, t1, over_sea, kappa, g)
    return c_dm, c_dh


def surface_layer_drag(t1, u1, v1, p1, ps, ts, z0, over_sea, min_wind,
                       kappa, g, rd):
    """(C_Dm, C_Dh) per column from lowest-level and surface fields."""
    return _surface_layer_drag(np, t1, u1, v1, p1, ps, ts, z0, over_sea,
                               min_wind, kappa, g, rd)
