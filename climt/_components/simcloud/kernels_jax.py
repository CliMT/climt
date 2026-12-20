"""JAX port of SimCloud (``simcloud_core``). Imported lazily by the component.

An op-for-op port of the NumPy reference ``component.simcloud_core``, so the
two agree to round-off. The tunable numbers are traced, so gradients with
respect to them (above all ``qcl_val``) exist; the physical constants and
``do_add_stratocumulus`` are static. Nothing branches on array values: the
per-column stratocumulus level search is done with masks over the levels.

Gradients stay finite where a value does not: a branch that is computed but
not used, or clipped away, gets safe inputs through a second ``jnp.where``
(the "double where"), so its infinite derivative never meets a zero
cotangent. This covers the ELF square root at ``zlcl = 0``, ``(ps/p)**power``
where it is clipped, and the whole lifting-condensation-level chain (Lambert
W, the moist lapse rates, logarithms) in columns that get no stratocumulus:
land columns, columns without an inversion and columns whose inversion
levels are not subsiding.
"""
from functools import partial
from typing import NamedTuple

import jax
import jax.numpy as jnp

from climt._core.jax_support import require_x64

from .component import SimCloudParams, _NUMBER_FIELDS


SimCloudNumbers = NamedTuple("SimCloudNumbers", [(name, float) for name in _NUMBER_FIELDS])
SimCloudNumbers.__doc__ = ("Traced part of ``SimCloudParams``: the tunable floats, as "
                           "floats or JAX scalars, so gradients with respect to them exist. "
                           "reff_liq and reff_ice are carried but the kernel's outputs do "
                           "not use them; the component reads self.reff_liq and self.reff_ice.")

SimCloudConstants = NamedTuple("SimCloudConstants", [
    (name, bool if name == "do_add_stratocumulus" else float)
    for name in SimCloudParams._fields if name not in _NUMBER_FIELDS])
SimCloudConstants.__doc__ = ("Static (hashable) part of ``SimCloudParams``: the physical "
                             "constants and ``do_add_stratocumulus``.")


def split_parameters(params):
    """Split ``SimCloudParams`` into (static ``SimCloudConstants``, traced ``SimCloudNumbers``)."""
    constants = SimCloudConstants(**{n: getattr(params, n) for n in SimCloudConstants._fields})
    constants = constants._replace(do_add_stratocumulus=bool(constants.do_add_stratocumulus))
    numbers = SimCloudNumbers(**{n: getattr(params, n) for n in SimCloudNumbers._fields})
    return constants, numbers


# --- Lambert W, branch k = -1 --------------------------------------------------

_INV_E = 0.36787944117144233


def _lambertw_m1_value(x):
    """``component._lambertw_m1`` element-wise: the same initial guesses and
    Halley iteration, each element stopping when its own step is below
    1e-15 |w| (at most 50 steps). NaN outside -1/e <= x < 0."""
    invalid = (x < -_INV_E) | (x >= 0.0)
    xs = jnp.where(invalid, -0.2, x)
    p = -jnp.sqrt(2.0 * (1.0 + jnp.e * xs))          # near the branch point: series in p
    w_series = -1.0 + p - p * p / 3.0 + 11.0 / 72.0 * p * p * p
    l1 = jnp.log(-xs)                                 # near 0: asymptotic expansion
    w_asymptotic = l1 - jnp.log(-l1)
    w0 = jnp.where(xs < -0.25, w_series, w_asymptotic)

    def not_done(carry):
        step, _, done = carry
        return (step < 50) & ~jnp.all(done)

    def halley(carry):
        step, w, done = carry
        ew = jnp.exp(w)
        f = w * ew - xs
        wp1 = w + 1.0
        stop = done | (wp1 == 0.0)
        dw = f / (ew * wp1 - (w + 2.0) * f / (2.0 * wp1))
        w = jnp.where(stop, w, w - dw)
        return step + 1, w, stop | (jnp.abs(dw) <= 1e-15 * jnp.abs(w))

    _, w, _ = jax.lax.while_loop(not_done, halley, (0, w0, invalid))
    return jnp.where(invalid, jnp.nan, w)


@jax.custom_jvp
def lambertw_m1(x):
    """Lambert W, branch k = -1, for -1/e <= x < 0, with the exact derivative
    W' = W / (x (1 + W)) instead of differentiating the iteration."""
    return _lambertw_m1_value(x)


@lambertw_m1.defjvp
def _lambertw_m1_jvp(primals, tangents):
    (x,), (dx,) = primals, tangents
    w = _lambertw_m1_value(x)
    return w, dx * w / (x * (1.0 + w))


# --- column helpers ---------------------------------------------------------------

def _huang_es(tc, lf):
    """Saturation vapour pressure, Pa, from temperature in deg C (already floored) and liquid fraction."""
    es_w = jnp.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57
    es_i = jnp.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0
    return lf * es_w + (1.0 - lf) * es_i


def _rk_es(T, c):
    """Rankine-Kirchhoff saturation vapour pressure (Pa) for non-water condensibles."""
    T_safe = jnp.maximum(T, 1.0)
    return (
        c.sat_p_ref
        * jnp.power(T_safe / c.sat_T_ref, c.sat_a)
        * jnp.exp(c.sat_b * (1.0 / c.sat_T_ref - 1.0 / T_safe))
    )


def _saturation_es(T, lf, c):
    """Saturation vapour pressure, Pa: Huang's mixed-phase water fits with
    liquid fraction lf, or the condensible's own curve (lf unused)."""
    if c.is_water:
        return _huang_es(jnp.maximum(T - 273.15, -100.0), lf)
    return _rk_es(T, c)


def _gamma_moist(T, pres, c):
    """Moist-adiabatic potential-temperature lapse rate, K/m (Wood & Bretherton, 2006)."""
    if c.is_water:
        tc_c = jnp.maximum(T - 273.15, -100.0)
        es_m = jnp.exp(34.4942 - 4924.99 / (tc_c + 237.1)) / (tc_c + 105.0) ** 1.57
    else:
        es_m = _rk_es(T, c)
    qs_m = c.epsilon * es_m / (pres - (1.0 - c.epsilon) * es_m)
    R = (1.0 + c.L * qs_m / (c.Rd * T)) / (1.0 + c.L ** 2 * qs_m / (c.Cpd * c.Rv * T ** 2))
    return (c.g / c.Cpd) * (1.0 - R)


def _romps_lcl(t_s, rh_s, q_s, ps, c):
    """Romps (2017) lifting condensation level of surface air, per column:
    (T_lcl in K, z_lcl in m above the surface, p_lcl in Pa)."""
    # 200 K is the water guard; for another condensible only 0 K is guarded.
    t_s = jnp.maximum(t_s, 200.0 if c.is_water else 1.0)
    rh_s = jnp.maximum(rh_s, 1e-4)
    rm_s = (1.0 - q_s) * c.Rd + q_s * c.Rv
    cpm_s = (1.0 - q_s) * c.Cpd + q_s * c.c_pv
    a_r = (cpm_s / rm_s) + (c.c_vl - c.c_pv) / c.Rv
    b_r = -(c.E0v - (c.c_vv - c.c_vl) * c.T_trip) / (c.Rv * t_s)
    c_r = b_r / a_r
    arg_w = (rh_s + 1e-10) ** (1.0 / a_r) * c_r * jnp.exp(c_r)
    tlcl = (c_r / lambertw_m1(arg_w)) * t_s
    zlcl = cpm_s * (t_s - tlcl) / c.g
    plcl = ps * (tlcl / t_s) ** (cpm_s / rm_s)
    return tlcl, zlcl, plcl


def _low_cloud_fraction(t0, p0, rh0, q0, ps, t700, p700, n, c):
    """Park & Shin (2019) ELF low-cloud fraction per column, from the lowest
    level (t0, p0, rh0, q0), the surface pressure and the level nearest 700 hPa."""
    tlcl, zlcl, plcl = _romps_lcl(t0, rh0, q0, ps, c)
    theta_700 = t700 * (n.p_ref / p700) ** c.kappa
    lts = theta_700 - t0 * (n.p_ref / p0) ** c.kappa
    z700 = -(c.Rd * 0.5 * (t0 + t700) / c.g) * jnp.log(p700 / ps)
    g_lcl = _gamma_moist(tlcl, plcl, c)
    g_700 = _gamma_moist(t700, p700, c)
    zinv = jnp.clip(-lts / g_700 + z700 + 2750.0 * (g_lcl / g_700), zlcl, zlcl + 2750.0)
    f_fd_lowcloud = jnp.clip(q0 / n.qv_surface_lowcloud, 0.15, 1.0)
    # sqrt has an infinite derivative at 0 (saturated surface air, zlcl = 0).
    # ~(product <= 0) rather than product > 0, so a NaN product stays NaN, as
    # in the NumPy reference.
    product = zinv * jnp.maximum(zlcl, 0.0)
    positive = ~(product <= 0.0)
    root = jnp.where(positive, jnp.sqrt(jnp.where(positive, product, 1.0)), 0.0)
    elf = f_fd_lowcloud * (1.0 - root / 2750.0)
    return jnp.clip(n.park_a * elf + n.park_b, 0.0, 1.0)


# --- the kernel ---------------------------------------------------------------------

@partial(jax.jit, static_argnames=("constants",))
def _simcloud(air_pressure, temperature, q_vapor, surface_pressure, omega, is_ocean,
              numbers, constants):
    n, c = numbers, constants
    p, T, q = air_pressure, temperature, q_vapor
    ps = surface_pressure[jnp.newaxis, :]

    liquid_fraction = jnp.clip((T - n.T_min) / (n.T_max - n.T_min), 0.0, 1.0)
    es = _saturation_es(T, liquid_fraction, c)
    q_sat = c.epsilon * es / jnp.maximum(p - (1.0 - c.epsilon) * es, 1.0)
    relative_humidity = jnp.clip(q / q_sat, 0.0, 1.0)

    # Large-scale cloud: exp_arg is clipped at -50 once (ps/p)**power > 51, so
    # the power is taken only where log((ps/p)**power) stays below log(60);
    # elsewhere a ratio of 1 keeps the derivative of the unused power finite.
    ratio = ps / p
    unclipped = n.linear_power * jnp.log(ratio) < jnp.log(60.0)
    ratio_power = jnp.where(unclipped, ratio, 1.0) ** n.linear_power
    exp_arg = jnp.where(unclipped, jnp.clip(1.0 - ratio_power, -50.0, 1.0), -50.0)
    coeff_a = n.linear_a_top + (n.linear_a_surf - n.linear_a_top) * jnp.exp(exp_arg)
    large_scale = jnp.clip(coeff_a * (relative_humidity - 1.0) + 1.0, 0.0, 1.0)
    qv_crit = (p / ps) ** n.freezedry_power * n.qv_surface
    large_scale = large_scale * jnp.clip(q / qv_crit, 0.15, 1.0)

    cloud_fraction = large_scale
    if c.do_add_stratocumulus:
        theta = T * (n.p_ref / p) ** c.kappa
        # dth_dp[k]: jump from level k down to k - 1, on the upper level k; 0 on level 0.
        dth_dp = jnp.concatenate(
            [jnp.zeros_like(theta[:1]), jnp.diff(theta, axis=0) / jnp.diff(p, axis=0)], axis=0)
        passes = (p > 8.0e4) & (dth_dp * 100.0 < -0.05)
        # Sharpest inversion BEFORE the omega gate; Sc on kk and kk - 1, each
        # checked on its own. kk >= 1, since level 0 never passes.
        kk = jnp.argmin(jnp.where(passes, dth_dp, 1e10), axis=0)
        level = jnp.arange(p.shape[0])[:, jnp.newaxis]
        on_levels = (level == kk) | (level == kk - 1)
        subsiding = True if omega is None else omega > 0.0
        has_sc = on_levels & passes & subsiding & is_ocean[jnp.newaxis, :]
        uses_sc = jnp.any(has_sc, axis=0)

        k700 = jnp.argmin(jnp.abs(p - 0.7 * n.p_ref), axis=0)
        t700 = jnp.take_along_axis(T, k700[jnp.newaxis, :], axis=0)[0]
        p700 = jnp.take_along_axis(p, k700[jnp.newaxis, :], axis=0)[0]

        def used(x, safe):
            return jnp.where(uses_sc, x, safe)

        low_cld = _low_cloud_fraction(
            used(T[0], 290.0), used(p[0], 9.9e4), used(relative_humidity[0], 0.8),
            used(q[0], 0.01), used(surface_pressure, 1.0e5),
            used(t700, 285.0), used(p700, 7.0e4), n, c)
        stratocumulus = jnp.where(has_sc, low_cld[jnp.newaxis, :], 0.0)
        cloud_fraction = jnp.maximum(large_scale, stratocumulus)

    cloud_fraction = jnp.where(p < 10000.0, 0.0, cloud_fraction)

    qcl_val_kg = n.qcl_val / 1000.0
    in_cloud = jnp.minimum(qcl_val_kg, jnp.maximum(3e-7, qcl_val_kg * (T - 220.0) / 60.0))
    in_cloud_active = jnp.where(cloud_fraction > 0.0, in_cloud, 0.0)
    return {
        "cloud_fraction": cloud_fraction,
        "qcl": in_cloud_active * liquid_fraction,
        "qci": in_cloud_active * (1.0 - liquid_fraction),
        "liquid_fraction": liquid_fraction,
        "q_sat": q_sat,
    }


def simcloud_jax(air_pressure, interface_pressure, temperature, q_vapor,
                 surface_pressure, numbers, constants, omega=None, is_ocean=None):
    """``simcloud_core`` in JAX: the same arguments (with ``SimCloudParams``
    split by ``split_parameters`` into ``numbers``, traced, and ``constants``,
    static) and the same dict of (n_layer, n_profile) fields.

    ``interface_pressure`` is unused, as in ``simcloud_core``. Whether
    ``omega`` is given is a static choice; ``is_ocean`` (default all True) is
    a boolean NumPy or JAX array.
    """
    require_x64(air_pressure, temperature, q_vapor, surface_pressure, omega)

    def f64(x):
        return jnp.asarray(x, dtype=float)

    surface_pressure = f64(surface_pressure)
    if is_ocean is None:
        is_ocean = jnp.ones(surface_pressure.shape, dtype=bool)
    return _simcloud(f64(air_pressure), f64(temperature), f64(q_vapor), surface_pressure,
                     None if omega is None else f64(omega), jnp.asarray(is_ocean, dtype=bool),
                     numbers, constants)
