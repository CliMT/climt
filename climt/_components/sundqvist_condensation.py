"""Sundqvist, Berge & Kristjansson (1989) prognostic condensation and cloud microphysics."""
from typing import NamedTuple

import numpy as np

from .._core.backend import jit_compile, prange
from .simcloud.condensation import _huang_q_sat_and_slope

_huang_q_sat_and_slope_py = getattr(_huang_q_sat_and_slope, "py_func", _huang_q_sat_and_slope)


class SundqvistParams(NamedTuple):
    Cpd: float
    Lv: float
    Lf: float
    g: float
    rho_w: float
    T_min: float
    T_max: float
    epsilon: float
    c0: float
    mr: float
    C1: float
    C2: float
    kE: float
    use_autoconversion: bool
    use_coalescence: bool
    use_cold_microphysics: bool
    use_rain_evaporation: bool
    use_fill_term: bool
    use_phase_split: bool


@jit_compile(cache=True)
def _cover_sbk89(U, u00):
    """Cloud cover b from SBK89 eq. (3.13)."""
    if U <= u00:
        return 0.0
    if U >= 1.0:
        return 1.0
    return 1.0 - np.sqrt((1.0 - U) / (1.0 - u00))


@jit_compile(cache=True)
def _liquid_fraction_and_slope(T, params):
    """Linear liquid-phase ramp f_liq(T) and df_liq/dT."""
    if not params.use_phase_split:
        return 1.0, 0.0
    span = params.T_max - params.T_min
    f = (T - params.T_min) / span
    if f <= 0.0:
        return 0.0, 0.0
    if f >= 1.0:
        return 1.0, 0.0
    return f, 1.0 / span


@jit_compile(cache=True)
def _supersat_guard_layer(T0, qv0, qc0, qi0, p_k, params):
    """Adjust a supersaturated layer (qv0 > q_s(T0)) to saturation via safeguarded Newton,
    preserving total water and frozen moist enthalpy Cpd*T + Lv*qv - Lf*qi identically."""
    qs0, _ = _huang_q_sat_and_slope(T0, p_k, params)
    if qv0 <= qs0:
        return T0, qv0, qc0, qi0, 0.0

    t_lo = T0
    t_hi = T0 + ((params.Lv + params.Lf) / params.Cpd) * (qv0 - qs0) + 1.0
    T = 0.5 * (t_lo + t_hi)

    # Expand upper bracket if needed (extremely rare)
    for _ in range(10):
        qs_hi, _ = _huang_q_sat_and_slope(t_hi, p_k, params)
        f_hi_liq, _ = _liquid_fraction_and_slope(t_hi, params)
        L_hi = params.Lv + (1.0 - f_hi_liq) * params.Lf
        if params.Cpd * (t_hi - T0) - L_hi * (qv0 - qs_hi) >= 0.0:
            break
        t_hi += 10.0

    T = T0 + ((params.Lv + (1.0 - _liquid_fraction_and_slope(T0, params)[0]) * params.Lf)
              / params.Cpd) * (qv0 - qs0) / 2.0
    if T <= t_lo or T >= t_hi:
        T = 0.5 * (t_lo + t_hi)

    for _ in range(40):
        qs, dqs_dT = _huang_q_sat_and_slope(T, p_k, params)
        f_liq, df_dT = _liquid_fraction_and_slope(T, params)
        L_eff = params.Lv + (1.0 - f_liq) * params.Lf
        dq = qv0 - qs
        F = params.Cpd * (T - T0) - L_eff * dq
        if abs(F) <= 1e-13 * params.Cpd * max(abs(T), 1.0) or (t_hi - t_lo) <= 1e-12:
            break
        if F < 0.0:
            t_lo = T
        else:
            t_hi = T
        dF = params.Cpd + L_eff * dqs_dT + params.Lf * df_dT * dq
        if dF > 0.0:
            T_new = T - F / dF
        else:
            T_new = 0.5 * (t_lo + t_hi)
        if T_new <= t_lo or T_new >= t_hi:
            T_new = 0.5 * (t_lo + t_hi)
        T = T_new

    qs_star, _ = _huang_q_sat_and_slope(T, p_k, params)
    dq = qv0 - qs_star
    if dq < 0.0:
        dq = 0.0
    f_liq, _ = _liquid_fraction_and_slope(T, params)
    dqc = f_liq * dq
    dqi = dq - dqc
    qv_new = qv0 - dq
    qc_new = qc0 + dqc
    qi_new = qi0 + dqi
    T_new = T0 + (params.Lv * dq + params.Lf * dqi) / params.Cpd
    return T_new, qv_new, qc_new, qi_new, dq


@jit_compile(cache=True)
def _step5_and_6_column(T_col, qv_col, qc_col, qi_col, p_col, p_int_col, u00, dt, params):
    """Top-down SBK89 microphysics (Step 5) + supersaturation guard (Step 6) + final cover."""
    nlev = T_col.shape[0]
    b_col = np.zeros(nlev)
    rain_flux = 0.0
    snow_flux = 0.0

    # Step 5: top-down sweep (k = nlev - 1 down to 0)
    for k in range(nlev - 1, -1, -1):
        dp = abs(p_int_col[k] - p_int_col[k + 1])
        rain_above = rain_flux
        snow_above = snow_flux
        p_above = rain_above + snow_above

        T_k = T_col[k]
        qv_k = qv_col[k]
        qc_k = qc_col[k]
        qi_k = qi_col[k]
        p_k = p_col[k]

        qs, _ = _huang_q_sat_and_slope(T_k, p_k, params)
        U = (qv_k / qs) if qs > 0.0 else 0.0
        b = _cover_sbk89(U, u00)
        m = qc_k + qi_k

        # 5.1 & 5.2: autoconversion
        if params.use_autoconversion and m > 0.0 and b > 0.0 and dt > 0.0:
            if params.use_coalescence and p_above > 0.0:
                F_co = 1.0 + params.C1 * np.sqrt(p_above)
            else:
                F_co = 1.0

            if params.use_cold_microphysics:
                if T_k >= 250.0:
                    F_BF = 1.0 + params.C2 * np.sqrt(max(268.0 - T_k, 0.0))
                    F_T_c0 = F_BF
                    F_T_mr = F_BF
                else:
                    x = abs(T_k - 233.0) / 17.0
                    y = x * (1.0 + x + (4.0 / 3.0) * x * x)
                    sign = -1.0 if T_k < 233.0 else 1.0
                    F_Ci = 1.0 / (0.15 * (1.07 + sign * y / (1.0 + y)))
                    c0_ramp = (250.0 - T_k) / 18.0
                    if c0_ramp > 1.0:
                        c0_ramp = 1.0
                    F_T_c0 = 1.0 + 4.0 * c0_ramp
                    F_T_mr = F_Ci
            else:
                F_T_c0 = 1.0
                F_T_mr = 1.0

            c0F = params.c0 * F_co * F_T_c0
            mrF = params.mr / (F_co * F_T_mr)
            ratio = (m / b) / mrF
            k_auto = c0F * (1.0 - np.exp(-ratio * ratio))
            m_new = m * np.exp(-k_auto * dt)
            dm = m - m_new
            frac_liq = qc_k / m
            dqc = dm * frac_liq
            dqi = dm - dqc
            qc_k -= dqc
            qi_k -= dqi
            rain_flux += dqc * dp / (params.g * dt)
            snow_flux += dqi * dp / (params.g * dt)

        # 5.3: rain/snow evaporation in clear air
        if params.use_rain_evaporation and p_above > 0.0 and U < 1.0 and b < 1.0 and dt > 0.0:
            E_r_q = params.kE * (1.0 - U) * (1.0 - b) * np.sqrt(p_above) * dt
            max_evap_flux = p_above * params.g * dt / dp
            sat_def = qs - qv_k
            if sat_def < 0.0:
                sat_def = 0.0
            evap_q = E_r_q
            if max_evap_flux < evap_q:
                evap_q = max_evap_flux
            if sat_def < evap_q:
                evap_q = sat_def
            if evap_q > 0.0:
                if evap_q >= max_evap_flux:
                    evap_rain_q = rain_above * params.g * dt / dp
                    evap_snow_q = snow_above * params.g * dt / dp
                    rain_flux -= rain_above
                    snow_flux -= snow_above
                else:
                    rain_share = rain_above / p_above
                    evap_rain_q = evap_q * rain_share
                    evap_snow_q = evap_q - evap_rain_q
                    rain_flux -= evap_rain_q * dp / (params.g * dt)
                    snow_flux -= evap_snow_q * dp / (params.g * dt)
                qv_k += evap_rain_q + evap_snow_q
                T_k -= (
                    params.Lv * evap_rain_q + (params.Lv + params.Lf) * evap_snow_q
                ) / params.Cpd

        T_col[k] = T_k
        qv_col[k] = qv_k
        qc_col[k] = qc_k
        qi_col[k] = qi_k

    # Step 6: supersaturation guard + post-Step-6 cover
    guard_col = 0.0
    for k in range(nlev):
        dp = abs(p_int_col[k] - p_int_col[k + 1])
        T_k, qv_k, qc_k, qi_k, dq = _supersat_guard_layer(
            T_col[k], qv_col[k], qc_col[k], qi_col[k], p_col[k], params
        )
        T_col[k] = T_k
        qv_col[k] = qv_k
        qc_col[k] = qc_k
        qi_col[k] = qi_k
        guard_col += dq * dp / params.g
        qs_f, _ = _huang_q_sat_and_slope(T_k, p_col[k], params)
        U_f = (qv_k / qs_f) if qs_f > 0.0 else 0.0
        b_col[k] = _cover_sbk89(U_f, u00)

    precip_amt = (rain_flux + snow_flux) * dt
    precip_rate = (rain_flux + snow_flux) / params.rho_w
    snowfall_amt = snow_flux * dt
    return b_col, precip_amt, precip_rate, snowfall_amt, guard_col


@jit_compile(parallel=True, cache=True)
def _sundqvist_step_kernel(T, qv, qc, qi, p, p_int, M, u00_col, dt, params):
    """SBK89 §3 (Steps 2-6) compiled microphysics kernel."""
    nlev, ncol = T.shape
    T_new = T.copy()
    qv_new = qv.copy()
    qc_new = qc.copy()
    qi_new = qi.copy()
    b_out = np.zeros((nlev, ncol))
    precip_amt = np.zeros(ncol)
    precip_rate = np.zeros(ncol)
    snowfall_amt = np.zeros(ncol)
    guard_amt = np.zeros(ncol)
    shortfall_amt = np.zeros(ncol)

    for i in prange(ncol):
        u00 = u00_col[i]
        shortfall_col = 0.0

        # Steps 2-4: tidy condensate, SBK89 condensation, phase split
        for k in range(nlev):
            dp = abs(p_int[k, i] - p_int[k + 1, i])
            T_k = T_new[k, i]
            qv_k = qv_new[k, i]
            qc_k = qc_new[k, i]
            qi_k = qi_new[k, i]
            p_k = p[k, i]
            M_k = M[k, i]

            # Step 2a: borrow negative condensate from vapour
            if qc_k < 0.0:
                borrow = -qc_k
                qc_k = 0.0
                qv_k -= borrow
                T_k += (params.Lv / params.Cpd) * borrow
            if qi_k < 0.0:
                borrow = -qi_k
                qi_k = 0.0
                qv_k -= borrow
                T_k += ((params.Lv + params.Lf) / params.Cpd) * borrow
            if qv_k < 0.0:
                shortfall_col += (-qv_k) * dp / params.g
                qv_k = 0.0

            qs, dqs_dT = _huang_q_sat_and_slope(T_k, p_k, params)
            m = qc_k + qi_k
            U = (qv_k / qs) if qs > 0.0 else 0.0

            # Step 2b: E_c where U <= u00
            if U <= u00:
                if m > 0.0:
                    qv_k += m
                    T_k -= (params.Lv * qc_k + (params.Lv + params.Lf) * qi_k) / params.Cpd
                    qc_k = 0.0
                    qi_k = 0.0
            else:
                # Step 3: SBK89 condensation (3.13, 3.20, 3.17) with E_0 = 0
                qi_old = qi_k
                U_eff = U if U < 1.0 else 1.0
                b = _cover_sbk89(U_eff, u00)
                if b > 0.0:
                    if b >= 1.0:
                        dU = 0.0
                    else:
                        two_term = 2.0 * (1.0 - b) * (1.0 - u00)
                        fill = (m / b) if params.use_fill_term else 0.0
                        denom_dU = qs * two_term + fill
                        if denom_dU > 0.0:
                            dU = dt * two_term * (1.0 - b) * M_k / denom_dU
                        else:
                            dU = 0.0
                    f_liq_3, _ = _liquid_fraction_and_slope(T_k, params)
                    L_eff = params.Lv + (1.0 - f_liq_3) * params.Lf
                    C = (M_k * dt - qs * dU) / (1.0 + U_eff * (L_eff / params.Cpd) * dqs_dT)
                    if C < -m:
                        C = -m
                    if C > qv_k:
                        C = qv_k
                    qv_k -= C
                    m += C
                    T_k += (params.Lv / params.Cpd) * C

                # Step 4: phase split
                f_liq_4, _ = _liquid_fraction_and_slope(T_k, params)
                qc_k = f_liq_4 * m
                qi_k = (1.0 - f_liq_4) * m
                T_k += (params.Lf / params.Cpd) * (qi_k - qi_old)

            T_new[k, i] = T_k
            qv_new[k, i] = qv_k
            qc_new[k, i] = qc_k
            qi_new[k, i] = qi_k

        b_col, p_amt, p_rate, s_amt, g_amt = _step5_and_6_column(
            T_new[:, i], qv_new[:, i], qc_new[:, i], qi_new[:, i],
            p[:, i], p_int[:, i], u00, dt, params
        )
        b_out[:, i] = b_col
        precip_amt[i] = p_amt
        precip_rate[i] = p_rate
        snowfall_amt[i] = s_amt
        guard_amt[i] = g_amt
        shortfall_amt[i] = shortfall_col

    return (
        T_new, qv_new, qc_new, qi_new, b_out,
        precip_amt, precip_rate, snowfall_amt, guard_amt, shortfall_amt,
    )


@jit_compile(cache=True)
def _equilibrium_eval_layer(T, qt, p_k, u00, s, params):
    """Evaluate equilibrium residual G(T) = Cpd*T - L_eff(T)*m(T) - s and dG/dT."""
    qs, dqs_dT = _huang_q_sat_and_slope(T, p_k, params)
    f_liq, df_dT = _liquid_fraction_and_slope(T, params)
    L_eff = params.Lv + (1.0 - f_liq) * params.Lf
    w_fac = 1.0 - u00

    if qs <= 0.0:
        b = 1.0
        m = qt
        dm_dT = 0.0
    else:
        b_raw = (qt - qs + w_fac * qs) / (2.0 * w_fac * qs)
        if b_raw <= 0.0:
            b = 0.0
            m = 0.0
            dm_dT = 0.0
        elif b_raw >= 1.0:
            b = 1.0
            m = qt - qs
            dm_dT = -dqs_dT
        else:
            b = b_raw
            m = w_fac * qs * b * b
            # dm/dqs = w_fac * b^2 - b * (qt / qs)
            dm_dqs = w_fac * b * b - b * (qt / qs)
            dm_dT = dm_dqs * dqs_dT

    G = params.Cpd * T - L_eff * m - s
    dG = params.Cpd - L_eff * dm_dT + params.Lf * df_dT * m
    return G, dG, m, b


@jit_compile(parallel=True, cache=True)
def _equilibrium_step_kernel(T, qv, qc, qi, p, p_int, u00_col, dt, params):
    """Top-hat equilibrium closure (§4) + Steps 4-6 microphysics kernel."""
    nlev, ncol = T.shape
    T_new = T.copy()
    qv_new = qv.copy()
    qc_new = qc.copy()
    qi_new = qi.copy()
    b_out = np.zeros((nlev, ncol))
    precip_amt = np.zeros(ncol)
    precip_rate = np.zeros(ncol)
    snowfall_amt = np.zeros(ncol)
    guard_amt = np.zeros(ncol)
    shortfall_amt = np.zeros(ncol)

    for i in prange(ncol):
        u00 = u00_col[i]
        shortfall_col = 0.0

        for k in range(nlev):
            dp = abs(p_int[k, i] - p_int[k + 1, i])
            T_k = T_new[k, i]
            qv_k = qv_new[k, i]
            qc_k = qc_new[k, i]
            qi_k = qi_new[k, i]
            p_k = p[k, i]

            # Borrow negative condensate first to keep water & enthalpy exact
            if qc_k < 0.0:
                borrow = -qc_k
                qc_k = 0.0
                qv_k -= borrow
                T_k += (params.Lv / params.Cpd) * borrow
            if qi_k < 0.0:
                borrow = -qi_k
                qi_k = 0.0
                qv_k -= borrow
                T_k += ((params.Lv + params.Lf) / params.Cpd) * borrow
            if qv_k < 0.0:
                shortfall_col += (-qv_k) * dp / params.g
                qv_k = 0.0

            qt = qv_k + qc_k + qi_k
            s = params.Cpd * T_k - params.Lv * (qc_k + qi_k) - params.Lf * qi_k

            t_lo = s / params.Cpd - 1.0
            if t_lo < 50.0:
                t_lo = 50.0
            t_hi = (s + (params.Lv + params.Lf) * qt) / params.Cpd + 1.0

            # Safeguarded Newton-bisection on strictly increasing G(T)
            for _ in range(10):
                G_lo, _, _, _ = _equilibrium_eval_layer(t_lo, qt, p_k, u00, s, params)
                if G_lo <= 0.0 or t_lo <= 1.0:
                    break
                t_lo = max(1.0, t_lo - 10.0)
            for _ in range(10):
                G_hi, _, _, _ = _equilibrium_eval_layer(t_hi, qt, p_k, u00, s, params)
                if G_hi >= 0.0:
                    break
                t_hi += 10.0

            T_cur = T_k
            if T_cur <= t_lo or T_cur >= t_hi:
                T_cur = 0.5 * (t_lo + t_hi)

            m_star = 0.0
            for _ in range(50):
                G, dG, m_star, _ = _equilibrium_eval_layer(T_cur, qt, p_k, u00, s, params)
                if abs(G) <= 1e-13 * params.Cpd * max(abs(T_cur), 1.0) or (t_hi - t_lo) <= 1e-12:
                    break
                if G < 0.0:
                    t_lo = T_cur
                else:
                    t_hi = T_cur
                if dG > 0.0:
                    T_next = T_cur - G / dG
                else:
                    T_next = 0.5 * (t_lo + t_hi)
                if T_next <= t_lo or T_next >= t_hi:
                    T_next = 0.5 * (t_lo + t_hi)
                T_cur = T_next

            _, _, m_star, _ = _equilibrium_eval_layer(T_cur, qt, p_k, u00, s, params)
            if m_star < 0.0:
                m_star = 0.0
            if m_star > qt:
                m_star = qt
            f_liq, _ = _liquid_fraction_and_slope(T_cur, params)
            qc_k = f_liq * m_star
            qi_k = (1.0 - f_liq) * m_star
            qv_k = qt - m_star
            T_k = (s + params.Lv * m_star + params.Lf * qi_k) / params.Cpd

            T_new[k, i] = T_k
            qv_new[k, i] = qv_k
            qc_new[k, i] = qc_k
            qi_new[k, i] = qi_k

        b_col, p_amt, p_rate, s_amt, g_amt = _step5_and_6_column(
            T_new[:, i], qv_new[:, i], qc_new[:, i], qi_new[:, i],
            p[:, i], p_int[:, i], u00, dt, params
        )
        b_out[:, i] = b_col
        precip_amt[i] = p_amt
        precip_rate[i] = p_rate
        snowfall_amt[i] = s_amt
        guard_amt[i] = g_amt
        shortfall_amt[i] = shortfall_col

    return (
        T_new, qv_new, qc_new, qi_new, b_out,
        precip_amt, precip_rate, snowfall_amt, guard_amt, shortfall_amt,
    )


def _cover_sbk89_py(U, u00):
    if U <= u00:
        return 0.0
    if U >= 1.0:
        return 1.0
    return 1.0 - float(np.sqrt((1.0 - U) / (1.0 - u00)))


def _liquid_fraction_and_slope_py(T, params):
    if not params.use_phase_split:
        return 1.0, 0.0
    span = params.T_max - params.T_min
    f = (T - params.T_min) / span
    if f <= 0.0:
        return 0.0, 0.0
    if f >= 1.0:
        return 1.0, 0.0
    return f, 1.0 / span


def _supersat_guard_layer_py(T0, qv0, qc0, qi0, p_k, params):
    qs0, _ = _huang_q_sat_and_slope_py(T0, p_k, params)
    if qv0 <= qs0:
        return T0, qv0, qc0, qi0, 0.0

    t_lo = T0
    t_hi = T0 + ((params.Lv + params.Lf) / params.Cpd) * (qv0 - qs0) + 1.0
    for _ in range(10):
        qs_hi, _ = _huang_q_sat_and_slope_py(t_hi, p_k, params)
        f_hi_liq, _ = _liquid_fraction_and_slope_py(t_hi, params)
        L_hi = params.Lv + (1.0 - f_hi_liq) * params.Lf
        if params.Cpd * (t_hi - T0) - L_hi * (qv0 - qs_hi) >= 0.0:
            break
        t_hi += 10.0

    T = T0 + ((params.Lv + (1.0 - _liquid_fraction_and_slope_py(T0, params)[0]) * params.Lf)
              / params.Cpd) * (qv0 - qs0) / 2.0
    if T <= t_lo or T >= t_hi:
        T = 0.5 * (t_lo + t_hi)

    for _ in range(40):
        qs, dqs_dT = _huang_q_sat_and_slope_py(T, p_k, params)
        f_liq, df_dT = _liquid_fraction_and_slope_py(T, params)
        L_eff = params.Lv + (1.0 - f_liq) * params.Lf
        dq = qv0 - qs
        F = params.Cpd * (T - T0) - L_eff * dq
        if abs(F) <= 1e-13 * params.Cpd * max(abs(T), 1.0) or (t_hi - t_lo) <= 1e-12:
            break
        if F < 0.0:
            t_lo = T
        else:
            t_hi = T
        dF = params.Cpd + L_eff * dqs_dT + params.Lf * df_dT * dq
        T_new = (T - F / dF) if dF > 0.0 else 0.5 * (t_lo + t_hi)
        if T_new <= t_lo or T_new >= t_hi:
            T_new = 0.5 * (t_lo + t_hi)
        T = T_new

    qs_star, _ = _huang_q_sat_and_slope_py(T, p_k, params)
    dq = max(qv0 - qs_star, 0.0)
    f_liq, _ = _liquid_fraction_and_slope_py(T, params)
    dqc = f_liq * dq
    dqi = dq - dqc
    qv_new = qv0 - dq
    qc_new = qc0 + dqc
    qi_new = qi0 + dqi
    T_new = T0 + (params.Lv * dq + params.Lf * dqi) / params.Cpd
    return T_new, qv_new, qc_new, qi_new, dq


def _sundqvist_step_numpy(T, qv, qc, qi, p, p_int, M, u00_col, dt, params):
    """Pure-Python/NumPy reference implementation of SBK89 §3 (Steps 2-6)."""
    nlev, ncol = T.shape
    T_new = np.array(T, dtype=np.float64, copy=True)
    qv_new = np.array(qv, dtype=np.float64, copy=True)
    qc_new = np.array(qc, dtype=np.float64, copy=True)
    qi_new = np.array(qi, dtype=np.float64, copy=True)
    b_out = np.zeros((nlev, ncol), dtype=np.float64)
    precip_amt = np.zeros(ncol, dtype=np.float64)
    precip_rate = np.zeros(ncol, dtype=np.float64)
    snowfall_amt = np.zeros(ncol, dtype=np.float64)
    guard_amt = np.zeros(ncol, dtype=np.float64)
    shortfall_amt = np.zeros(ncol, dtype=np.float64)

    for i in range(ncol):
        u00 = float(u00_col[i])
        shortfall_col = 0.0

        for k in range(nlev):
            dp = abs(float(p_int[k, i] - p_int[k + 1, i]))
            T_k = float(T_new[k, i])
            qv_k = float(qv_new[k, i])
            qc_k = float(qc_new[k, i])
            qi_k = float(qi_new[k, i])
            p_k = float(p[k, i])
            M_k = float(M[k, i])

            if qc_k < 0.0:
                borrow = -qc_k
                qc_k = 0.0
                qv_k -= borrow
                T_k += (params.Lv / params.Cpd) * borrow
            if qi_k < 0.0:
                borrow = -qi_k
                qi_k = 0.0
                qv_k -= borrow
                T_k += ((params.Lv + params.Lf) / params.Cpd) * borrow
            if qv_k < 0.0:
                shortfall_col += (-qv_k) * dp / params.g
                qv_k = 0.0

            qs, dqs_dT = _huang_q_sat_and_slope_py(T_k, p_k, params)
            m = qc_k + qi_k
            U = (qv_k / qs) if qs > 0.0 else 0.0

            if U <= u00:
                if m > 0.0:
                    qv_k += m
                    T_k -= (params.Lv * qc_k + (params.Lv + params.Lf) * qi_k) / params.Cpd
                    qc_k = 0.0
                    qi_k = 0.0
            else:
                qi_old = qi_k
                U_eff = U if U < 1.0 else 1.0
                b = _cover_sbk89_py(U_eff, u00)
                if b > 0.0:
                    if b >= 1.0:
                        dU = 0.0
                    else:
                        two_term = 2.0 * (1.0 - b) * (1.0 - u00)
                        fill = (m / b) if params.use_fill_term else 0.0
                        denom_dU = qs * two_term + fill
                        dU = (dt * two_term * (1.0 - b) * M_k / denom_dU) if denom_dU > 0.0 else 0.0
                    f_liq_3, _ = _liquid_fraction_and_slope_py(T_k, params)
                    L_eff = params.Lv + (1.0 - f_liq_3) * params.Lf
                    C = (M_k * dt - qs * dU) / (1.0 + U_eff * (L_eff / params.Cpd) * dqs_dT)
                    C = max(C, -m)
                    C = min(C, qv_k)
                    qv_k -= C
                    m += C
                    T_k += (params.Lv / params.Cpd) * C

                f_liq_4, _ = _liquid_fraction_and_slope_py(T_k, params)
                qc_k = f_liq_4 * m
                qi_k = (1.0 - f_liq_4) * m
                T_k += (params.Lf / params.Cpd) * (qi_k - qi_old)

            T_new[k, i] = T_k
            qv_new[k, i] = qv_k
            qc_new[k, i] = qc_k
            qi_new[k, i] = qi_k

        rain_flux = 0.0
        snow_flux = 0.0
        for k in range(nlev - 1, -1, -1):
            dp = abs(float(p_int[k, i] - p_int[k + 1, i]))
            rain_above = rain_flux
            snow_above = snow_flux
            p_above = rain_above + snow_above

            T_k = float(T_new[k, i])
            qv_k = float(qv_new[k, i])
            qc_k = float(qc_new[k, i])
            qi_k = float(qi_new[k, i])
            p_k = float(p[k, i])

            qs, _ = _huang_q_sat_and_slope_py(T_k, p_k, params)
            U = (qv_k / qs) if qs > 0.0 else 0.0
            b = _cover_sbk89_py(U, u00)
            m = qc_k + qi_k

            if params.use_autoconversion and m > 0.0 and b > 0.0 and dt > 0.0:
                F_co = (1.0 + params.C1 * float(np.sqrt(p_above))) if (params.use_coalescence and p_above > 0.0) else 1.0
                if params.use_cold_microphysics:
                    if T_k >= 250.0:
                        F_BF = 1.0 + params.C2 * float(np.sqrt(max(268.0 - T_k, 0.0)))
                        F_T_c0 = F_BF
                        F_T_mr = F_BF
                    else:
                        x = abs(T_k - 233.0) / 17.0
                        y = x * (1.0 + x + (4.0 / 3.0) * x * x)
                        sign = -1.0 if T_k < 233.0 else 1.0
                        F_Ci = 1.0 / (0.15 * (1.07 + sign * y / (1.0 + y)))
                        c0_ramp = min((250.0 - T_k) / 18.0, 1.0)
                        F_T_c0 = 1.0 + 4.0 * c0_ramp
                        F_T_mr = F_Ci
                else:
                    F_T_c0 = 1.0
                    F_T_mr = 1.0

                c0F = params.c0 * F_co * F_T_c0
                mrF = params.mr / (F_co * F_T_mr)
                ratio = (m / b) / mrF
                k_auto = c0F * (1.0 - float(np.exp(-ratio * ratio)))
                m_new = m * float(np.exp(-k_auto * dt))
                dm = m - m_new
                frac_liq = qc_k / m
                dqc = dm * frac_liq
                dqi = dm - dqc
                qc_k -= dqc
                qi_k -= dqi
                rain_flux += dqc * dp / (params.g * dt)
                snow_flux += dqi * dp / (params.g * dt)

            if params.use_rain_evaporation and p_above > 0.0 and U < 1.0 and b < 1.0 and dt > 0.0:
                E_r_q = params.kE * (1.0 - U) * (1.0 - b) * float(np.sqrt(p_above)) * dt
                max_evap_flux = p_above * params.g * dt / dp
                sat_def = max(qs - qv_k, 0.0)
                evap_q = min(E_r_q, max_evap_flux, sat_def)
                if evap_q > 0.0:
                    if evap_q >= max_evap_flux:
                        evap_rain_q = rain_above * params.g * dt / dp
                        evap_snow_q = snow_above * params.g * dt / dp
                        rain_flux -= rain_above
                        snow_flux -= snow_above
                    else:
                        rain_share = rain_above / p_above
                        evap_rain_q = evap_q * rain_share
                        evap_snow_q = evap_q - evap_rain_q
                        rain_flux -= evap_rain_q * dp / (params.g * dt)
                        snow_flux -= evap_snow_q * dp / (params.g * dt)
                    qv_k += evap_rain_q + evap_snow_q
                    T_k -= (
                        params.Lv * evap_rain_q + (params.Lv + params.Lf) * evap_snow_q
                    ) / params.Cpd

            T_new[k, i] = T_k
            qv_new[k, i] = qv_k
            qc_new[k, i] = qc_k
            qi_new[k, i] = qi_k

        guard_col = 0.0
        for k in range(nlev):
            dp = abs(float(p_int[k, i] - p_int[k + 1, i]))
            T_k, qv_k, qc_k, qi_k, dq = _supersat_guard_layer_py(
                float(T_new[k, i]), float(qv_new[k, i]), float(qc_new[k, i]),
                float(qi_new[k, i]), float(p[k, i]), params
            )
            T_new[k, i] = T_k
            qv_new[k, i] = qv_k
            qc_new[k, i] = qc_k
            qi_new[k, i] = qi_k
            guard_col += dq * dp / params.g
            qs_f, _ = _huang_q_sat_and_slope_py(T_k, float(p[k, i]), params)
            U_f = (qv_k / qs_f) if qs_f > 0.0 else 0.0
            b_out[k, i] = _cover_sbk89_py(U_f, u00)

        precip_amt[i] = (rain_flux + snow_flux) * dt
        precip_rate[i] = (rain_flux + snow_flux) / params.rho_w
        snowfall_amt[i] = snow_flux * dt
        guard_amt[i] = guard_col
        shortfall_amt[i] = shortfall_col

    return (
        T_new, qv_new, qc_new, qi_new, b_out,
        precip_amt, precip_rate, snowfall_amt, guard_amt, shortfall_amt,
    )
