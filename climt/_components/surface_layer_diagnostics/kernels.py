"""Vectorised surface-layer drag and height interpolation (NumPy).

Column-wise BEST stability-dependent bulk drag and Monin-Obukhov-style
profile interpolation between the surface (at ``z0``) and the lowest model
level (``z1``), with a linear stability correction in stable air and
Geleyn's (1988) profile in unstable air. The private ``_*`` functions take an
array namespace ``xp`` so that ``kernels_jax`` can reuse them with ``jax.numpy``.
"""
import numpy as np


def _best_drag(xp, z1, z0, wind, t_surf, t_air, over_sea, kappa, g):
    U = xp.maximum(wind, 1e-3)
    c_dn = (kappa / (xp.log(z1) - xp.log(z0))) ** 2
    zeta = xp.exp(-kappa / xp.sqrt(c_dn))
    eps = xp.where(over_sea, 1.0, 0.01)
    # Ri < 0 unstable (t_surf > t_air). BEST limits it in stable air (Eq. 6.6), just
    # short of the zero of 1 - 4 eps Ri: beyond that zero the squares grow again.
    Ri = xp.minimum(-(g * z1 / (t_surf * U * U)) * (t_surf - t_air),
                    0.25 / (1.0004 * eps))
    unstable = Ri < 0.0
    # Only the unstable branch uses the root; 1 elsewhere keeps the JAX gradient
    # finite at neutral, where Ri = 0.
    root = xp.sqrt(xp.where(unstable, xp.abs(Ri), 1.0) / zeta)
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


def _level_weight(xp, drop, no_flux, z0, z1, z_target):
    """Weight of the lowest level (``z1``) at ``z_target``; the surface has the rest.

    ``drop`` is the difference between the lowest level and the surface in units of
    the flux scale over kappa: kappa / sqrt(C_Dm) for wind and
    kappa sqrt(C_Dm) / C_Dh for heat. In neutral air it is ln(z1/z0), and
    psi = ln(z1/z0) - drop is the stability correction at the lowest level. Where
    ``no_flux`` is true the drop is infinite, and the value passed is not used.

    *Stable and neutral* (psi <= 0). The correction is linear in height:

        weight = [ln(z/z0) - psi z/z1] / drop

    *Unstable* (psi > 0). The unstable profile of Geleyn (1988, Tellus 40A, 347-351),

        weight = [ln(1 + r (exp(ln(z1/z0)) - 1)) - ln(1 + r (exp(psi) - 1))] / drop,

    with r = (z - z0) / (z1 - z0). Geleyn's r is z/z1. Counted from z0, where the
    surface value holds in the stable form too, the first logarithm is exactly
    ln(z/z0). At neutral both forms are then the log law; with z/z1 the weight would
    jump there by up to z0/z over the drop. The two logarithms combine to

        weight = -ln(1 - f + f exp(-drop)) / drop,  f = (1 - z0/z) / (1 - z0/z1),

    which needs no exp(ln(z1/z0)), so nothing overflows for a tiny z0. It is 0 at z0
    and 1 at z1, and it grows with height in between.

    The sign of psi decides, for heat and for momentum on their own, and not the
    sign of the temperature difference. The profile has to pass through the drop
    that the drag coefficient implies, and it is this drop that the linear form
    cannot follow once psi > 0: its weight can pass 1 below the lowest level. With
    ``SurfaceLayerDrag`` both psi are > 0 exactly where the surface is warmer than
    the air.
    Drag from elsewhere (a constant, say) can have psi > 0 in any air, and a test on
    temperature would then make the weight jump as the difference changes sign.

    Without a flux (C_Dh = 0 for heat, C_Dm = 0 for wind, in very stable air) the
    weight is z/z1, the limit of the stable form as the drop grows.
    """
    # Each branch gets harmless values in the columns of the other one (double where),
    # so that its derivative is finite there too.
    drop = xp.where(no_flux, 1.0, drop)
    ln_mid = xp.log(z1 / z0)
    ln_tgt = xp.log(z_target / z0)
    psi = ln_mid - drop
    unstable = (psi > 0.0) & ~no_flux

    psi_stable = xp.where(unstable, 0.0, psi)
    denom = xp.where(unstable, 1.0, ln_mid - psi_stable)
    stable_weight = (ln_tgt - psi_stable * (z_target / z1)) / denom

    # The floor is for a drop of 0 (C_Dm = 0 with C_Dh > 0): the weight is then f.
    # 1 - f is taken from z0/z directly, because f rounds to 1 for a tiny z0.
    drop_unstable = xp.maximum(xp.where(unstable, drop, 1.0), 1e-6)
    z0_unstable = xp.where(unstable, z0, 0.0)
    one_minus_f = (xp.maximum(z0_unstable / z_target - z0_unstable / z1, 0.0)
                   / (1.0 - z0_unstable / z1))
    unstable_weight = -xp.log(
        one_minus_f + (1.0 - one_minus_f) * xp.exp(-drop_unstable)
    ) / drop_unstable

    weight = xp.where(unstable, unstable_weight, stable_weight)
    return xp.clip(xp.where(no_flux, z_target / z1, weight), 0.0, 1.0)


def _sqrt_or_zero(xp, x):
    # Double where: sqrt(x), with a finite JAX gradient at x = 0. NaN stays NaN.
    zero = x == 0.0
    return xp.where(zero, 0.0, xp.sqrt(xp.where(zero, 1.0, x)))


def _interpolate_wind(xp, c_dm, z0, z1, z_target, level_speed, kappa):
    no_flux = c_dm == 0.0
    drop = kappa / xp.sqrt(xp.where(no_flux, 1.0, c_dm))
    return level_speed * _level_weight(xp, drop, no_flux, z0, z1, z_target)


def _interpolate_scalar(xp, c_dm, c_dh, z0, z1, z_target, surface_value,
                        level_value, kappa):
    no_flux = c_dh == 0.0
    drop = kappa * _sqrt_or_zero(xp, c_dm) / xp.where(no_flux, 1.0, c_dh)
    weight = _level_weight(xp, drop, no_flux, z0, z1, z_target)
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


def _surface_layer_fields(xp, t1, q1, u1, v1, p1, ps, ts, qs,
                          z0, c_dm, c_dh, kappa, g, rd, cp):
    z1 = lowest_level_height(xp, t1, p1, ps, rd, g)
    # Turbulence mixes dry static energy, not temperature: interpolate T + g z / c_p.
    lapse = g / cp
    t2m = _interpolate_scalar(xp, c_dm, c_dh, z0, z1, 2.0, ts, t1 + lapse * z1,
                              kappa) - lapse * 2.0
    q2m = _interpolate_scalar(xp, c_dm, c_dh, z0, z1, 2.0, qs, q1, kappa)
    weight = _interpolate_wind(xp, c_dm, z0, z1, 10.0, 1.0, kappa)
    return t2m, q2m, weight * u1, weight * v1


def surface_layer_fields(t1, q1, u1, v1, p1, ps, ts, qs,
                         z0, c_dm, c_dh, kappa, g, rd, cp):
    """(T2m, q2m, U10, V10) per column from lowest-level, surface, and drag fields.

    T2m comes from dry static energy over c_p, T + g z / c_p with z above the surface:
    T2m = Ts + weight (T1 + g z1/c_p - Ts) - g (2 m)/c_p.
    """
    return _surface_layer_fields(np, t1, q1, u1, v1, p1, ps, ts, qs,
                                 z0, c_dm, c_dh, kappa, g, rd, cp)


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
