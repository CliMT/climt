import numpy as np
from collections import namedtuple
from sympl import (DiagnosticComponent, Stepper, get_constant,
                   initialize_numpy_arrays_with_properties, get_tracer_names)

from ..._core.backend import HAS_NUMBA, jit_compile, prange

SimCloudParams = namedtuple(
    'SimCloudParams',
    [
        'linear_a_surf',
        'linear_a_top',
        'linear_power',
        'p_ref',
        'qv_surface',
        'qv_surface_lowcloud',
        'freezedry_power',
        'park_a',
        'park_b',
        'T_min',
        'T_max',
        'reff_liq',
        'reff_ice',
        'qcl_val',
        'do_add_stratocumulus',
        'g', 'Rd', 'Rv', 'Cpd', 'L', 'epsilon', 'kappa',
        'c_vv',
        'c_vl',
        'c_pv',
        'E0v',
        'T_trip',
    ],
)


def huang_q_sat(temperature, air_pressure, P):
    """
    Saturation specific humidity, Huang (2018, JAMC) formula.

    Args:
        temperature: air temperature, K.
        air_pressure: air pressure, Pa.
        P: SimCloudParams (needs T_min, T_max, epsilon = Rd/Rv).

    Returns:
        Saturation specific humidity, kg/kg, same shape as temperature.
    """
    tc = np.maximum(temperature - 273.15, -100.0)  # deg C, floored so the fit doesn't blow up
    liquid_fraction = np.clip((temperature - P.T_min) / (P.T_max - P.T_min), 0.0, 1.0)
    es_w = np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57  # sat. vapor pressure over liquid, Pa
    es_i = np.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0    # sat. vapor pressure over ice, Pa
    es = liquid_fraction * es_w + (1.0 - liquid_fraction) * es_i
    denom = np.maximum(air_pressure - (1.0 - P.epsilon) * es, 1.0)  # floored to avoid a sign flip at very low pressure
    return P.epsilon * es / denom


# ---- scalar helpers, compiled with numba when it is installed ----------------

@jit_compile(cache=True)
def _lambertw_m1(x):
    """Lambert W, branch k=-1, for -1/e <= x < 0 (Halley's method)."""
    if x < -0.36787944117144233 or x >= 0.0:
        return np.nan
    if x < -0.25:                       # near the branch point: series in p
        p = -np.sqrt(2.0 * (1.0 + np.e * x))
        w = -1.0 + p - p * p / 3.0 + 11.0 / 72.0 * p * p * p
    else:                               # near 0: asymptotic expansion
        l1 = np.log(-x)
        w = l1 - np.log(-l1)
    for _ in range(50):
        ew = np.exp(w)
        f = w * ew - x
        wp1 = w + 1.0
        if wp1 == 0.0:
            break
        dw = f / (ew * wp1 - (w + 2.0) * f / (2.0 * wp1))
        w -= dw
        if abs(dw) <= 1e-15 * abs(w):
            break
    return w


@jit_compile(cache=True)
def _huang_es(tc, lf):
    """Saturation vapour pressure, Pa, from temperature in deg C (already floored) and liquid fraction."""
    es_w = np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57
    es_i = np.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0
    return lf * es_w + (1.0 - lf) * es_i


@jit_compile(cache=True)
def _gamma_moist(T, pres, P):
    """Moist-adiabatic potential-temperature lapse rate, K/m (Wood & Bretherton, 2006)."""
    tc_c = max(T - 273.15, -100.0)
    es_m = np.exp(34.4942 - 4924.99 / (tc_c + 237.1)) / (tc_c + 105.0) ** 1.57
    qs_m = P.epsilon * es_m / (pres - (1.0 - P.epsilon) * es_m)
    R = (1.0 + P.L * qs_m / (P.Rd * T)) / (1.0 + P.L ** 2 * qs_m / (P.Cpd * P.Rv * T ** 2))
    return (P.g / P.Cpd) * (1.0 - R)


@jit_compile(cache=True)
def _romps_lcl(t_s, rh_s, q_s, ps, P):
    """Lifting condensation level of surface air, exact expression of Romps
    (2017, JAS, Eq. 22a-d): returns (T_lcl in K, z_lcl in m above the
    surface, p_lcl in Pa). t_s and rh_s are floored first to guard against
    unphysical inputs (e.g. 0 K or negative RH)."""
    t_s = max(t_s, 200.0)
    rh_s = max(rh_s, 1e-4)
    rm_s = (1.0 - q_s) * P.Rd + q_s * P.Rv     # moist gas constant, J/kg/K
    cpm_s = (1.0 - q_s) * P.Cpd + q_s * P.c_pv  # moist heat capacity, J/kg/K (c_pv = c_vv + R_v)
    a_r = (cpm_s / rm_s) + (P.c_vl - P.c_pv) / P.Rv
    b_r = -(P.E0v - (P.c_vv - P.c_vl) * P.T_trip) / (P.Rv * t_s)
    c_r = b_r / a_r
    arg_w = (rh_s + 1e-10) ** (1.0 / a_r) * c_r * np.exp(c_r)
    tlcl = (c_r / _lambertw_m1(arg_w)) * t_s
    zlcl = cpm_s * (t_s - tlcl) / P.g
    plcl = ps * (tlcl / t_s) ** (cpm_s / rm_s)
    return tlcl, zlcl, plcl


def simcloud_core(air_pressure, interface_pressure, temperature, q_vapor,
                  surface_pressure, P, omega=None, is_ocean=None):
    """
    Framework-agnostic SimCloud physics: diagnoses cloud fraction and
    in-cloud liquid/ice mixing ratios from the current thermodynamic state.
    This is the readable numpy reference; SimCloud uses simcloud_kernel
    (same arithmetic, one column per loop iteration) when numba is installed.

    Args:
        air_pressure: (n_layer, n_profile) pressure at layer centers, Pa.
        interface_pressure: (n_layer+1, n_profile) pressure at layer
            interfaces, Pa (index 0 = surface, last index = TOA).
        temperature: (n_layer, n_profile) air temperature, K.
        q_vapor: (n_layer, n_profile) specific humidity, kg/kg.
        surface_pressure: (n_profile,) surface pressure, Pa.
        P: SimCloudParams namedtuple of tunable coefficients + constants.
        omega: (n_layer, n_profile) pressure-coordinate vertical velocity,
            Pa/s, or None. Gates marine stratocumulus to subsiding columns
            (omega > 0); the gate is skipped if omega isn't supplied.
        is_ocean: (n_profile,) boolean array or None. Restricts marine
            stratocumulus to ocean columns (True). Defaults to all True
            when None.

    Returns:
        dict of (n_layer, n_profile) fields:
            'cloud_fraction'  : total cloud area fraction, 0-1.
            'qcl'             : in-cloud liquid water mixing ratio, kg/kg
                                (0.0 where cloud_fraction == 0).
            'qci'             : in-cloud ice water mixing ratio, kg/kg
                                (0.0 where cloud_fraction == 0).
            'liquid_fraction' : liquid share of the condensate, 0-1
                (function of temperature only; applies to both the
                large-scale and stratocumulus contributions).
            'q_sat'           : saturation specific humidity, kg/kg.
    """
    air_pressure = np.asarray(air_pressure)
    temperature = np.asarray(temperature)
    q_vapor = np.asarray(q_vapor)
    surface_pressure = np.asarray(surface_pressure)

    n_layer, n_profile = air_pressure.shape
    surface_pressure_2d = surface_pressure[np.newaxis, :]

    liquid_fraction = np.clip((temperature - P.T_min) / (P.T_max - P.T_min), 0.0, 1.0)
    sat_specific_humidity = huang_q_sat(temperature, air_pressure, P)
    relative_humidity = np.clip(q_vapor / sat_specific_humidity, 0.0, 1.0)  # capped at 1 (100%)

    # Large-scale cloud fraction: linear ramp from 0 at the critical RH
    # Hc = 1 - 1/coeff_a, up to 1 at full saturation. coeff_a itself varies
    # with height, interpolating between linear_a_top (TOA) and
    # linear_a_surf (surface) via an exponential profile in pressure.
    exp_arg = np.clip(1.0 - (surface_pressure_2d / air_pressure)**P.linear_power, -50, 1.0)
    coeff_a = P.linear_a_top + (P.linear_a_surf - P.linear_a_top) * np.exp(exp_arg)
    large_scale_cloud_fraction = np.clip(coeff_a * (relative_humidity - 1.0) + 1.0, 0.0, 1.0)

    # Freeze-dry adjustment: suppresses cloud fraction where specific
    # humidity q_vapor sits well below qv_crit, a threshold that decays
    # with height -- mainly affects cold/dry polar and upper-tropospheric
    # columns, where the large-scale RH trigger alone over-predicts cloud.
    # Uses qv_surface (q0 = 6 g/kg in the paper) for the large-scale term;
    # the marine stratocumulus term below uses its own, smaller q0.
    qv_crit = (air_pressure / surface_pressure_2d)**P.freezedry_power * P.qv_surface
    f_fd = np.clip(q_vapor / qv_crit, 0.15, 1.0)
    large_scale_cloud_fraction = large_scale_cloud_fraction * f_fd

    # Marine stratocumulus: diagnosed only at the base of the column's
    # strongest low-level temperature inversion, sized via the Estimated
    # Low-level cloud Fraction (ELF) proxy of Park & Shin (2019).
    stratocumulus_cloud_fraction = np.zeros_like(large_scale_cloud_fraction)
    if P.do_add_stratocumulus:
        # Lifting condensation level (LCL), exact expression from Romps (2017).
        tlcl = np.empty(n_profile)
        zlcl = np.empty(n_profile)
        plcl = np.empty(n_profile)
        for i in range(n_profile):
            tlcl[i], zlcl[i], plcl[i] = _romps_lcl(
                temperature[0, i], relative_humidity[0, i], q_vapor[0, i], surface_pressure[i], P)

        # ELF proxies: lower-tropospheric stability (lts) and inversion
        # height (zinv), evaluated between the surface and the level
        # nearest 700 hPa in each column.
        theta = temperature * (P.p_ref / air_pressure)**P.kappa            # potential temperature, K
        k700 = np.argmin(np.abs(air_pressure - 0.7 * P.p_ref), axis=0)     # per-column level index nearest 700 hPa
        t700 = np.array([temperature[k700[i], i] for i in range(n_profile)])
        p700 = np.array([air_pressure[k700[i], i] for i in range(n_profile)])
        theta_700 = t700 * (P.p_ref / p700)**P.kappa
        lts = theta_700 - theta[0, :]  # lower-tropospheric stability, K

        z700 = - (P.Rd * 0.5 * (temperature[0, :] + t700) / P.g) * np.log(p700 / surface_pressure)  # hypsometric height of 700 hPa level, m

        g_lcl = np.array([_gamma_moist(tlcl[i], plcl[i], P) for i in range(n_profile)])
        g_700 = np.array([_gamma_moist(t700[i], p700[i], P) for i in range(n_profile)])
        zinv = np.clip(-lts/g_700 + z700 + 2750.0*(g_lcl/g_700), zlcl, zlcl + 2750.0)  # inversion-base height estimate, m
        # Freeze-dry factor for the ELF term uses its own q0 (3 g/kg in the
        # paper, vs. 6 g/kg for the large-scale term above); only needed at
        # the surface, where (p/ps)^freezedry_power = 1 so qv_crit = qv_surface_lowcloud directly.
        f_fd_lowcloud = np.clip(q_vapor[0, :] / P.qv_surface_lowcloud, 0.15, 1.0)
        elf = f_fd_lowcloud * (1.0 - np.sqrt(zinv * np.maximum(zlcl, 0)) / 2750.0)  # ELF proxy (2750 m: fixed scale height)
        low_cld = np.clip(P.park_a * elf + P.park_b, 0.0, 1.0)  # linear regression from ELF to cloud fraction

        ocean = np.ones(n_profile, dtype=bool) if is_ocean is None else np.asarray(is_ocean, dtype=bool)
        dth = np.diff(theta, axis=0)
        dp = np.diff(air_pressure, axis=0)
        dth_dp = dth / dp  # potential-temperature lapse rate between adjacent levels, K/Pa
        omega_arr = None if omega is None else np.asarray(omega)

        for i in range(n_profile):
            if not ocean[i]:
                continue
            p_col = air_pressure[:, i]
            # Sharpest inversion below 800 hPa (premib = 8.0e4 Pa) BEFORE the omega gate,
            # matching Isca's marine_strat_cloud.F90 (kk and kb = max(kk - 1, 0)).
            mask = (p_col[:-1] > 8.0e4) & (dth_dp[:, i] * 100.0 < -0.05)
            if np.any(mask):
                kk = int(np.argmin(np.where(mask, dth_dp[:, i], 1e10)))
                levels = (kk,) if kk == 0 else (kk, kk - 1)
                for k in levels:
                    subsiding_k = True if omega_arr is None else (omega_arr[k, i] > 0.0)
                    if p_col[k] > 8.0e4 and dth_dp[k, i] * 100.0 < -0.05 and subsiding_k:
                        stratocumulus_cloud_fraction[k, i] = low_cld[i]

    # Total cloud fraction: max of the large-scale and stratocumulus schemes
    # (horizontal maximum overlap), zeroed above 100 hPa (no stratospheric cloud).
    total_cloud_fraction = np.maximum(large_scale_cloud_fraction, stratocumulus_cloud_fraction)
    total_cloud_fraction = np.where(air_pressure < 10000.0, 0.0, total_cloud_fraction)

    # In-cloud liquid water mixing ratio: linear in temperature, from near
    # zero at 220 K up to qcl_val at 280 K -- a radiative-diagnostic proxy
    # (matches ISCA's cloud_simple.F90), not real condensation physics.
    qcl_val_kg = P.qcl_val / 1000.0
    in_cloud_water_mixing_ratio = np.minimum(
        qcl_val_kg,
        np.maximum(3e-7, qcl_val_kg * (temperature - 220.0) / 60.0)
    )
    in_cloud_active = np.where(total_cloud_fraction > 0.0, in_cloud_water_mixing_ratio, 0.0)

    return {
        'cloud_fraction': total_cloud_fraction,
        'qcl': in_cloud_active * liquid_fraction,
        'qci': in_cloud_active * (1.0 - liquid_fraction),
        'liquid_fraction': liquid_fraction,
        'q_sat': sat_specific_humidity,
    }


# ---- numba version of simcloud_core, used by SimCloud.array_call -------------
# Same arithmetic as simcloud_core (which stays as the readable reference and
# for SimCloudCondensation), one column per loop iteration, columns in parallel.

@jit_compile(parallel=True, cache=True)
def simcloud_kernel(air_pressure, temperature, q_vapor, surface_pressure, omega, use_omega, is_ocean, P):
    """simcloud_core on (n_layer, n_profile) float64 arrays, level 0 lowest.
    Returns cloud_fraction, in-cloud qcl, in-cloud qci, liquid_fraction, q_sat."""
    n_layer, n_profile = air_pressure.shape
    cloud_fraction = np.zeros((n_layer, n_profile))
    qcl = np.zeros((n_layer, n_profile))
    qci = np.zeros((n_layer, n_profile))
    liquid_fraction = np.zeros((n_layer, n_profile))
    q_sat = np.zeros((n_layer, n_profile))
    qcl_val_kg = P.qcl_val / 1000.0
    for i in prange(n_profile):
        ps = surface_pressure[i]
        rh = np.empty(n_layer)
        theta = np.empty(n_layer)
        for k in range(n_layer):
            T = temperature[k, i]
            p = air_pressure[k, i]
            q = q_vapor[k, i]
            lf = min(max((T - P.T_min) / (P.T_max - P.T_min), 0.0), 1.0)
            es = _huang_es(max(T - 273.15, -100.0), lf)
            qs = P.epsilon * es / max(p - (1.0 - P.epsilon) * es, 1.0)
            rh[k] = min(max(q / qs, 0.0), 1.0)
            liquid_fraction[k, i] = lf
            q_sat[k, i] = qs
            theta[k] = T * (P.p_ref / p) ** P.kappa
            exp_arg = min(max(1.0 - (ps / p) ** P.linear_power, -50.0), 1.0)
            coeff_a = P.linear_a_top + (P.linear_a_surf - P.linear_a_top) * np.exp(exp_arg)
            ls = min(max(coeff_a * (rh[k] - 1.0) + 1.0, 0.0), 1.0)
            qv_crit = (p / ps) ** P.freezedry_power * P.qv_surface
            cloud_fraction[k, i] = ls * min(max(q / qv_crit, 0.15), 1.0)

        if P.do_add_stratocumulus and is_ocean[i]:
            q0 = q_vapor[0, i]
            tlcl, zlcl, plcl = _romps_lcl(temperature[0, i], rh[0], q0, ps, P)

            k700 = 0
            best = abs(air_pressure[0, i] - 0.7 * P.p_ref)
            for k in range(1, n_layer):
                d = abs(air_pressure[k, i] - 0.7 * P.p_ref)
                if d < best:
                    best, k700 = d, k
            t700 = temperature[k700, i]
            p700 = air_pressure[k700, i]
            lts = t700 * (P.p_ref / p700) ** P.kappa - theta[0]
            z700 = -(P.Rd * 0.5 * (temperature[0, i] + t700) / P.g) * np.log(p700 / ps)
            g_lcl = _gamma_moist(tlcl, plcl, P)
            g_700 = _gamma_moist(t700, p700, P)
            zinv = min(max(-lts / g_700 + z700 + 2750.0 * (g_lcl / g_700), zlcl), zlcl + 2750.0)
            f_fd_low = min(max(q0 / P.qv_surface_lowcloud, 0.15), 1.0)
            elf = f_fd_low * (1.0 - np.sqrt(zinv * max(zlcl, 0.0)) / 2750.0)
            low_cld = min(max(P.park_a * elf + P.park_b, 0.0), 1.0)

            # Sharpest inversion below 800 hPa (before omega gate); populate kk and kb = max(kk-1, 0)
            dth_dp = np.empty(max(n_layer - 1, 0))
            kk = -1
            sharpest = 1e10
            for k in range(n_layer - 1):
                val = (theta[k + 1] - theta[k]) / (air_pressure[k + 1, i] - air_pressure[k, i])
                dth_dp[k] = val
                if air_pressure[k, i] > 8.0e4 and val * 100.0 < -0.05 and val < sharpest:
                    sharpest, kk = val, k
            if kk >= 0:
                kb = kk - 1 if kk > 0 else 0
                for k in range(kb, kk + 1):
                    if (air_pressure[k, i] > 8.0e4 and dth_dp[k] * 100.0 < -0.05
                            and (not use_omega or omega[k, i] > 0.0)):
                        cloud_fraction[k, i] = max(cloud_fraction[k, i], low_cld)

        for k in range(n_layer):
            cf = cloud_fraction[k, i] if air_pressure[k, i] >= 10000.0 else 0.0
            cloud_fraction[k, i] = cf
            if cf > 0.0:
                in_cloud = min(qcl_val_kg, max(3e-7, qcl_val_kg * (temperature[k, i] - 220.0) / 60.0))
                qcl[k, i] = in_cloud * liquid_fraction[k, i]
                qci[k, i] = in_cloud * (1.0 - liquid_fraction[k, i])
            else:
                qcl[k, i] = 0.0
                qci[k, i] = 0.0
    return cloud_fraction, qcl, qci, liquid_fraction, q_sat


class SimCloud(DiagnosticComponent):
    """
    SimCloud version 1.0: A simple diagnostic cloud scheme for idealized climate models.
    Based on Liu et al. (2021), GMD 14, 2801, and the Isca reference implementation
    (``cloud_simple.F90``, ``large_scale_cloud.F90``, ``marine_strat_cloud.F90``,
    ``lcl.F90``).
    LCL calculation follows the exact expression from Romps (2017), JAS.
    Saturation vapor pressure follows Huang (2018), JAMC.
    Ported to climt by Giridharan Sankar (CliMT/climt#211).

    Two points checked against the papers on 2026-12-12:

    * The moist heat capacity in the Romps LCL is
      c_pm = (1 - q) c_pd + q c_pv with c_pv = c_vv + R_v = 1879 J/kg/K, as in
      Romps's own code and Isca's ``lcl.F90``.
    * Gamma_700 and Gamma_DL in the inversion-height estimate of Park & Shin
      (2019, Eq. 4) are the moist-adiabatic gradient of potential
      temperature, (g/c_p)(1 - R), which increases with temperature; not the
      moist lapse rate of temperature, (g/c_p) R.

    With ``use_omega=True`` (the default), marine stratocumulus forms only where
    the air is sinking, which needs ``lagrangian_tendency_of_air_pressure``
    (omega) in the state, e.g. from ``LagrangianPressureTendency``. Its default
    value is 0, which never counts as sinking, so without a component that
    computes omega, either add one or pass ``use_omega=False``.

    Cloud water outputs ``mass_content_of_cloud_liquid_water_in_atmosphere_layer``
    and ``mass_content_of_cloud_ice_in_atmosphere_layer`` are **in-cloud** water
    paths (``in_cloud_q * f_liq * dp / g`` and ``in_cloud_q * (1 - f_liq) * dp / g``
    where ``cf > 0``, else ``0.0``), matching RRTMG's in-cloud input convention.

    Complete Isca vs. climt comparison across all four Isca Fortran modules
    (each item tagged ``same``, ``bug fix (cite)``, or ``documented choice``):

    =======================================================  =========================================  ================================================  ===============================================================
    Item / Parameter / Branch                                Isca Fortran                               climt ``SimCloud``                                Status & Rationale
    =======================================================  =========================================  ================================================  ===============================================================
    **cloud_simple.F90**
    ``T_min``, ``T_max`` (liquid-ice ramp endpoints)         ``-40`` C, ``-5`` C (+ ``TFREEZE``)        ``233.15 K``, ``268.15 K`` (``273.15 + (-40/-5)``) ``same`` (0.01 K ``TFREEZE`` offset negligible)
    ``calc_liq_frac`` phase ramp                             Linear in T, clipped ``[0, 1]``            Linear in T, clipped ``[0, 1]``                   ``same``
    ``reff_liq``, ``reff_ice``                               ``14.0``, ``25.0`` um                      ``14.0``, ``25.0`` um                             ``same``
    ``calc_reff`` effective radius output                    Single ``frac_liq``-blended ``reff_rad``   Separate droplet radius (14) & ice size (25)      ``documented choice`` (RRTMG expects separate phases)
    ``qcl_val`` (max in-cloud condensate, g/kg)              Namelist default ``0.2``                   ``0.18``                                          ``documented choice`` (published in Liu et al. 2021, GMD 14)
    ``do_qcl_with_temp = .true.`` branch                     ``clip(qcl_val*(T-220)/60, 3e-4, qcl)/1e3`` ``clip(qcl_val*(T-220)/60, 3e-7, qcl_val/1e3)``  ``same``
    ``do_qcl_with_temp = .false.`` pressure branch           Linear in p (200-1000 hPa)                 Not implemented                                   ``documented choice`` (Isca default is ``.true.``)
    ``calc_qcl_rad`` condensate convention                   Grid-mean ``cf * in_cloud_qcl`` (kg/kg)    In-cloud LWP/IWP (kg/m^2, 0 if ``cf == 0``)       ``documented choice`` (RRTMG takes in-cloud paths; SOCRATES grid-mean)
    ``compute_qs`` saturation vapor pressure                 GFDL ``sat_vapor_pres_mod`` lookup table   Huang (2018) analytic water/ice blend             ``documented choice`` (avoids lookup table dependency)
    ``rh_in_cf = q_hum / qs``                                Unclipped (``cf`` clipped later)           Clipped to ``[0, 1]``                             ``documented choice`` (identical for ``cf``; guards LCL)
    ``do_add_stratocumulus`` default                         ``.false.`` in namelist                    ``True`` (configurable kwarg)                     ``documented choice`` (Liu et al. 2021 activates Sc)
    ``do_cloud_cover_diags``                                 Registers FMS diagnostic fields            Not applicable (returned directly by sympl)       ``documented choice``
    Stratospheric cloud cap                                  None in ``cloud_simple.F90``               Zeroed for ``air_pressure < 10000 Pa``            ``documented choice`` (prevents spurious stratospheric clouds)
    **large_scale_cloud.F90**
    ``cf_diag_formula_name``                                 ``'linear'`` default (+ 5 others)          Linear formula only                               ``same`` for default; ``SPOOKIE/SUNDQVIST/SMITH/SLINGO/XR96`` omitted (``documented choice``)
    ``linear_a_surf``, ``linear_a_top``, ``linear_power``    ``42``, ``12``, ``8.5``                    ``36.0``, ``13.0``, ``12.0``                      ``documented choice`` (Liu et al. 2021 parameters)
    ``calc_cf_linear`` exponential profile                   ``exp(1 - (ps/p)**power)``                 ``exp(clip(1 - (ps/p)**power, -50, 1))``          ``same`` (clamp guards float underflow/overflow, ``documented choice``)
    ``do_{simple,fitted,poly}_rhcrit`` & ``rhc*`` params     Used only by ``SPOOKIE/SUNDQVIST/SMITH``    Not implemented                                   ``documented choice`` (unused under ``'linear'``)
    ``slingo_rhc_{low,mid,high}``                            Used only by ``SLINGO``                    Not implemented                                   ``documented choice`` (unused under ``'linear'``)
    ``do_adjust_cld_by_omega`` (``0.1 Pa/s``, ``7e4 Pa``)    ``.false.`` default (optional gate)        Not implemented (matches ``.false.``)             ``same`` for default; optional branch omitted (``documented choice``)
    ``do_freezedry``                                         ``.false.`` in namelist                    Always active on large-scale cloud                ``documented choice`` (Vavrus & Waliser 2008; Liu et al. 2021)
    ``qv_polar_val`` (large-scale freeze-dry ``q0``)         ``0.003`` kg/kg                            ``qv_surface = 0.006`` kg/kg                      ``documented choice`` (6 g/kg matches Liu et al. 2021)
    ``freezedry_power``, freeze-dry floor                    ``2.5``, ``0.15``                            ``2.5``, ``0.15``                                 ``same``
    **marine_strat_cloud.F90**
    ``sc_diag_method``                                       ``'Park_ELF'`` default (+ 4 others)        ``Park_ELF`` only                                 ``same`` for default; ``LTS/SLINGO/EIS_WOOD/ECTEI`` omitted (``documented choice``)
    ``park_a``, ``park_b``                                   ``1.272``, ``-0.366``                      ``1.3``, ``-0.1``                                 ``documented choice`` (Liu et al. 2021 parameters)
    ``ocean(i,j)`` land/ice mask                             Sc only where ``ocean(i,j)`` is true       Sc only where ``area_type == 'sea'``              ``same`` (excludes ``land``, ``sea_ice``, ``land_ice``)
    ``premib`` / Sc pressure floor                           ``8.0e4`` Pa (800 hPa)                       ``8.0e4`` Pa (800 hPa)                            ``same``
    ``dthdp_min_threshold``                                  ``-0.05`` K/hPa                            ``-0.05`` K/hPa (``dth_dp * 100 < -0.05``)        ``same``
    Inversion search ``kdthdp`` & two-level Sc placement     ``kk`` found before omega; ``kk`` & ``kb``   ``kk`` found before omega; ``kk`` & ``max(kk-1,0)`` ``same`` (bottom-up index equivalent; ``kk==0`` does not wrap)
    ``omega_pos_threshold`` subsidence gate                  ``wg_full > 0.0`` Pa/s                     ``omega > 0.0`` Pa/s (optional ``use_omega=False``) ``same`` (``use_omega=False`` is ``documented choice``)
    ``dthdp`` discretization                                 ``dtheta / dphalf`` + surface ``temp_2m``    ``dtheta / dp_mid`` for ``k=0..nlev-2``           ``documented choice`` (no ``2m`` temp input in climt)
    Mixed-layer / surface proxy inputs                       ``temp_2m``, ``q_2m``, ``rh_2m``, ``klcls`` Lowest model level (``k=0``) fields             ``documented choice`` (climt state lacks ``2m`` / ``klcls``)
    ``z700`` height                                          ``geopotential_to_height(z_full*GRAV)``      Hypsometric ``-(Rd*0.5*(T0+T700)/g)*ln(p700/ps)`` ``documented choice`` (avoids geopotential input)
    ``k700`` selection                                       ``minloc(|p - 7e4|)``                      ``argmin(|p - 0.7 * p_ref|)``                     ``same``
    ``calc_moist_lapse_rate`` (Wood & Bretherton 2006)       ``(g/Cpd)(1 - R)`` via ``lookup_es``       ``(g/Cpd)(1 - R)`` via Huang liquid ``es``        ``same`` formula; ``epsilon`` & Huang ``es`` (``documented choice``)
    ``delta_zs``, ``zinv`` clamp, ``beta2``                  ``2750 m``, ``[zlcl, zlcl+2750]``, sqrt     ``2750 m``, ``[zlcl, zlcl+2750]``, sqrt          ``same``
    ``f_para`` low-cloud freeze-dry (``0.003``, ``0.15``)    Uses ``q_hum(klcls)``                      Uses ``q_vapor[0]`` (``qv_surface_lowcloud``)     ``same`` constant & floor; ``k=0`` vs ``klcls`` (``documented choice``)
    ``kinvs``, ``intermediate_outputs_diags``                Computed / registered for FMS diags        Omitted                                           ``documented choice``
    **lcl.F90**
    Romps (2017) exact LCL formula & ``c_pm``                ``(1-q)c_pa + q c_pv``, ``c_pv = 1879``      ``(1-q)Cpd + q c_pv``, ``c_pv = 1879``            ``bug fix (cite: Romps 2017, JAS 74, Eq. 22)``
    Thermodynamic constants                                  Hardcoded (``287.04, 461, 1006.04, 9.81``)   ``sympl`` constants (``Rd, Rv, Cpd, g``)          ``documented choice`` (consistent with host model)
    Phase / LDL options (``pvstars``, ``return_ldl``)        Liquid ``T>Ttrip``, ice ``T<=Ttrip``         Liquid LCL only (``E0v``, ``c_vl``)               ``documented choice`` (matches ``marine_strat_cloud.F90`` call)
    ``tlcl``, ``plcl`` passed to ``Gamma_DL``                Uses ``temp(klcls)``, ``pfull(klcls)``       Uses Romps ``tlcl``, ``plcl`` (Eq. 22d)           ``documented choice`` (internally consistent LCL)
    Lambert W_{-1} solver                                    TOMS 743 ``wapr``                          Halley's method ``_lambertw_m1`` (no scipy)       ``same`` (machine-precision parity, no scipy)
    Unphysical input guards                                  ``rh==0 -> cpm*T/g``, ``pv>p -> -9999``      ``t_s >= 200 K``, ``rh_s >= 1e-4`` (+ ``1e-10``)  ``documented choice`` (prevents NaNs in column calls)
    =======================================================  =========================================  ================================================  ===============================================================
    """

    input_properties = {
        'air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa'},
        'air_pressure_on_interface_levels': {'dims': ['interface_levels', '*'], 'units': 'Pa'},
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'surface_air_pressure': {'dims': ['*'], 'units': 'Pa'},
        'area_type': {'dims': ['*'], 'units': 'dimensionless'},
        'lagrangian_tendency_of_air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa s^-1'},
    }

    diagnostic_properties = {
        'cloud_area_fraction_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'dimensionless'},
        'mass_content_of_cloud_liquid_water_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'kg m^-2'},
        'mass_content_of_cloud_ice_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'kg m^-2'},
        'cloud_water_droplet_radius': {'dims': ['mid_levels', '*'], 'units': 'micrometer'},
        'cloud_ice_particle_size': {'dims': ['mid_levels', '*'], 'units': 'micrometer'},
    }

    def __init__(
        self,
        linear_a_surf=36.0,
        linear_a_top=13.0,
        linear_power=12.0,
        p_ref=1e5,
        qv_surface=0.006,
        qv_surface_lowcloud=0.003,
        freezedry_power=2.5,
        park_a=1.3,
        park_b=-0.1,
        T_min=233.15,
        T_max=268.15,
        reff_liq=14.0,
        reff_ice=25.0,
        qcl_val=0.18,
        do_add_stratocumulus=True,
        use_omega=True,
        **kwargs
    ):
        self.linear_a_surf = linear_a_surf
        self.linear_a_top = linear_a_top
        self.linear_power = linear_power
        self.p_ref = p_ref
        self.qv_surface = qv_surface
        self.qv_surface_lowcloud = qv_surface_lowcloud
        self.freezedry_power = freezedry_power
        self.park_a = park_a
        self.park_b = park_b
        self.T_min = T_min
        self.T_max = T_max
        self.reff_liq = reff_liq
        self.reff_ice = reff_ice
        self.qcl_val = qcl_val
        self.do_add_stratocumulus = do_add_stratocumulus
        self.use_omega = use_omega

        if not use_omega:
            self.input_properties = {
                name: properties for name, properties in self.input_properties.items()
                if name != 'lagrangian_tendency_of_air_pressure'
            }
        else:
            self.input_properties = self.input_properties.copy()

        self._g = get_constant('gravitational_acceleration', 'm/s^2')
        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._Rv = get_constant('gas_constant_of_water_vapor', 'J kg^-1 K^-1')
        self._Cpd = get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J/kg/K')
        self._L = get_constant('latent_heat_of_condensation', 'J/kg')
        self._epsilon = self._Rd / self._Rv
        self._kappa = self._Rd / self._Cpd

        self.params = SimCloudParams(
            linear_a_surf=linear_a_surf,
            linear_a_top=linear_a_top,
            linear_power=linear_power,
            p_ref=p_ref,
            qv_surface=qv_surface,
            qv_surface_lowcloud=qv_surface_lowcloud,
            freezedry_power=freezedry_power,
            park_a=park_a,
            park_b=park_b,
            T_min=T_min,
            T_max=T_max,
            reff_liq=reff_liq,
            reff_ice=reff_ice,
            qcl_val=qcl_val,
            do_add_stratocumulus=do_add_stratocumulus,
            g=self._g, Rd=self._Rd, Rv=self._Rv,
            Cpd=self._Cpd, L=self._L,
            epsilon=self._epsilon,
            kappa=self._kappa,
            c_vv=1418.0,
            c_vl=4119.0,
            c_pv=1879.0,
            E0v=2.3740e6,
            T_trip=273.16,
        )

        super(SimCloud, self).__init__(**kwargs)

    def array_call(self, state):
        """
        Reads the current column state and returns SimCloud's diagnostics
        (cloud fraction, liquid/ice mass content, particle sizes) for the
        radiation scheme. Never modifies state.

        Args:
            state: model state dict; must contain this class's
                input_properties (air_pressure, air_pressure_on_interface_levels,
                air_temperature, specific_humidity, surface_air_pressure,
                area_type, and lagrangian_tendency_of_air_pressure when
                use_omega is True).

        Returns:
            dict of this class's diagnostic_properties (see class docstring
            / diagnostic_properties for field names and units).
        """
        air_pressure = np.asarray(state['air_pressure'])
        interface_pressure = np.asarray(state['air_pressure_on_interface_levels'])
        temperature = np.asarray(state['air_temperature'])
        q_vapor = np.asarray(state['specific_humidity'])
        surface_pressure = np.asarray(state['surface_air_pressure'])
        is_ocean = np.ascontiguousarray(
            np.asarray(state['area_type']).astype(str) == 'sea', dtype=np.bool_
        )
        if self.use_omega:
            omega = np.asarray(state['lagrangian_tendency_of_air_pressure'])  # vertical velocity, Pa/s
        else:
            omega = None

        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties
        )

        if HAS_NUMBA:
            def f64(x):
                return np.ascontiguousarray(x, dtype=np.float64)
            omega_in = f64(omega) if omega is not None else np.zeros_like(f64(air_pressure))
            cloud_fraction, qcl, qci, _, _ = simcloud_kernel(
                f64(air_pressure), f64(temperature), f64(q_vapor), f64(surface_pressure),
                omega_in, omega is not None, is_ocean, self.params)
        else:
            core = simcloud_core(air_pressure, interface_pressure, temperature, q_vapor,
                                 surface_pressure, self.params, omega=omega, is_ocean=is_ocean)
            cloud_fraction, qcl, qci = core['cloud_fraction'], core['qcl'], core['qci']

        # kg/kg mixing ratio -> kg/m^2 mass content per layer: dp/g is the
        # mass of air per unit area in that layer (hydrostatic balance).
        dp = np.abs(np.diff(interface_pressure, axis=0))
        diagnostics['cloud_area_fraction_in_atmosphere_layer'] = cloud_fraction
        diagnostics['mass_content_of_cloud_liquid_water_in_atmosphere_layer'] = qcl * dp / self._g
        diagnostics['mass_content_of_cloud_ice_in_atmosphere_layer'] = qci * dp / self._g
        diagnostics['cloud_water_droplet_radius'] = self.reff_liq * np.ones_like(air_pressure)  # fixed liquid droplet radius, micrometer
        diagnostics['cloud_ice_particle_size'] = self.reff_ice * np.ones_like(air_pressure)      # fixed ice particle size, micrometer

        return diagnostics


class SimCloudCondensation(Stepper):
    """
    Prognostic-diagnostic version of SimCloud that conserves total water (vapor + liquid + ice)
    and includes latent heating.

    Caution: the condensate SimCloud diagnoses is a radiative proxy (an in-cloud
    mixing ratio set by temperature, times the cloud fraction), not the
    supersaturation excess. Without the prognostic tracers
    ``cloud_liquid_water_mixing_ratio`` and ``cloud_ice_mixing_ratio``, this
    component rains that proxy out on every call, so the column loses
    q_cl * cloud_fraction per step: a water sink that scales with 1/timestep
    and acts on subsaturated cloudy air too. For condensation, use
    HuangCondensation, and SimCloud for the clouds that radiation sees.
    """

    input_properties = {
        name: properties for name, properties in SimCloud.input_properties.items()
        if name not in ('lagrangian_tendency_of_air_pressure', 'area_type')
    }

    output_properties = {
        'air_temperature': {'units': 'degK'},
        'specific_humidity': {'units': 'kg/kg'}
    }

    diagnostic_properties = {
        **SimCloud.diagnostic_properties,
        'simcloud_precipitation_amount': {'dims': ['*'], 'units': 'kg m^-2'},
    }

    def __init__(self, simcloud_instance=None, **kwargs):
        self._simcloud = simcloud_instance or SimCloud(**kwargs)

        self.params = self._simcloud.params
        self._g = self.params.g
        self._Cpd = self.params.Cpd
        self._L = self.params.L

        try:
            self._Lf = get_constant('latent_heat_of_fusion', 'J/kg')
        except Exception:
            self._Lf = 333550.0

        try:
            self._rhow = get_constant('density_of_liquid_phase', 'kg/m^3')
        except Exception:
            self._rhow = 1000.0

        self.input_properties = self.input_properties.copy()
        self.output_properties = self.output_properties.copy()

        tracer_names = get_tracer_names()
        self.use_prognostic_tracers = False
        if 'cloud_liquid_water_mixing_ratio' in tracer_names and 'cloud_ice_mixing_ratio' in tracer_names:
            self.use_prognostic_tracers = True
            self.input_properties['cloud_liquid_water_mixing_ratio'] = {'dims': ['mid_levels', '*'], 'units': 'kg/kg'}
            self.input_properties['cloud_ice_mixing_ratio'] = {'dims': ['mid_levels', '*'], 'units': 'kg/kg'}
            self.output_properties['cloud_liquid_water_mixing_ratio'] = {'units': 'kg/kg'}
            self.output_properties['cloud_ice_mixing_ratio'] = {'units': 'kg/kg'}

        super(SimCloudCondensation, self).__init__()

    def array_call(self, state, timestep):
        """
        One condensation step: re-diagnoses cloud liquid/ice against the
        current total water (vapor + existing condensate), converts any
        net change into a latent-heating tendency, and -- when not using
        prognostic cloud tracers -- rains out the diagnosed condensate
        immediately as precipitation.

        Args:
            state: model state dict (air_temperature, specific_humidity,
                air_pressure, air_pressure_on_interface_levels,
                surface_air_pressure, and the cloud tracers if present).
            timestep: model timestep (unused directly -- this is a
                diagnostic-relaxation step, not an explicit-rate one).

        Returns:
            (diagnostics, outputs): diagnostics matches SimCloud's fields
            plus 'simcloud_precipitation_amount' (kg/m^2, this step); outputs
            is the updated air_temperature/specific_humidity (and cloud
            tracers, if prognostic).
        """
        T = state['air_temperature']
        q_vapor = state['specific_humidity']
        p = np.asarray(state['air_pressure'])
        p_interface = np.asarray(state['air_pressure_on_interface_levels'])
        surface_pressure = state['surface_air_pressure']

        dp = np.abs(np.diff(p_interface, axis=0))  # layer thickness in pressure, Pa
        g = self._g

        if self.use_prognostic_tracers:
            q_water = state['cloud_liquid_water_mixing_ratio']
            q_ice = state['cloud_ice_mixing_ratio']
        else:
            q_water = np.zeros_like(q_vapor)
            q_ice = np.zeros_like(q_vapor)

        q_total = q_vapor + q_water + q_ice  # conserved quantity: vapor + liquid + ice

        # Diagnose clouds against total water, not just vapor, so existing
        # condensate is properly accounted for in the RH/cloud-fraction calc.
        core = simcloud_core(p, p_interface, T, q_total, surface_pressure, self.params)

        q_water_diag = core['qcl']  # re-diagnosed grid-mean liquid, kg/kg
        q_ice_diag = core['qci']    # re-diagnosed grid-mean ice, kg/kg

        # Column-integrated water paths, kg/m^2 (reported before the
        # negative-humidity clipping below, i.e. the "intended" amount).
        liq_path = q_water_diag * dp / g
        ice_path = q_ice_diag * dp / g

        # If the diagnosed condensate would exceed the available total
        # water, scale both liquid and ice down proportionally so vapor
        # can't go negative.
        q_condensed = q_water_diag + q_ice_diag
        insufficient_water = q_total < q_condensed

        scale = np.where(insufficient_water, q_total / (q_condensed + 1e-20), 1.0)
        q_water_diag = q_water_diag * scale
        q_ice_diag = q_ice_diag * scale
        q_vapor_new = np.maximum(0.0, q_total - q_water_diag - q_ice_diag)

        dq_water = q_water_diag - q_water  # change in liquid this step, kg/kg
        dq_ice = q_ice_diag - q_ice        # change in ice this step, kg/kg

        # Latent heating: condensation (dq > 0) warms, evaporation cools;
        # ice formation releases the extra heat of fusion on top of Lv.
        dT = (dq_water * self._L + dq_ice * (self._L + self._Lf)) / self._Cpd
        T_new = T + dT

        # Without prognostic tracers there's nowhere to hold the condensate
        # between steps, so it's assumed to rain out immediately.
        if not self.use_prognostic_tracers:
            precipitation = np.sum((q_water_diag + q_ice_diag) * dp / g, axis=0)
        else:
            precipitation = np.zeros(q_vapor.shape[1:])

        diagnostics = {
            'cloud_area_fraction_in_atmosphere_layer': core['cloud_fraction'],
            'mass_content_of_cloud_liquid_water_in_atmosphere_layer': liq_path,
            'mass_content_of_cloud_ice_in_atmosphere_layer': ice_path,
            'cloud_water_droplet_radius': self.params.reff_liq * np.ones_like(p),
            'cloud_ice_particle_size': self.params.reff_ice * np.ones_like(p),
            'simcloud_precipitation_amount': precipitation,
        }

        outputs = {
            'air_temperature': T_new,
            'specific_humidity': q_vapor_new
        }

        if self.use_prognostic_tracers:
            outputs['cloud_liquid_water_mixing_ratio'] = q_water_diag
            outputs['cloud_ice_mixing_ratio'] = q_ice_diag

        return diagnostics, outputs
