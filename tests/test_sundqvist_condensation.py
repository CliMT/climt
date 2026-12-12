import numpy as np
import pytest
from sympl import get_constant

from climt._core.backend import HAS_NUMBA
from climt._components.simcloud.condensation import _huang_q_sat_and_slope
from climt._components.sundqvist_condensation import (
    SundqvistParams,
    _equilibrium_step_kernel,
    _sundqvist_step_kernel,
    _sundqvist_step_numpy,
)


def _default_params(**overrides):
    Rd = float(get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1"))
    Rv = float(get_constant("gas_constant_of_water_vapor", "J kg^-1 K^-1"))
    base = dict(
        Cpd=float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")),
        Lv=float(get_constant("latent_heat_of_condensation", "J/kg")),
        Lf=float(get_constant("latent_heat_of_fusion", "J/kg")),
        g=float(get_constant("gravitational_acceleration", "m/s^2")),
        rho_w=float(get_constant("density_of_liquid_water", "kg m^-3")),
        T_min=233.15,
        T_max=268.15,
        epsilon=Rd / Rv,
        c0=1e-4,
        mr=3e-4,
        C1=300.0,
        C2=0.5,
        kE=1e-5,
        use_autoconversion=True,
        use_coalescence=True,
        use_cold_microphysics=True,
        use_rain_evaporation=True,
        use_fill_term=True,
        use_phase_split=True,
    )
    base.update(overrides)
    return SundqvistParams(**base)


def _q_sat_array(T, p, params):
    out = np.empty_like(T)
    for k in range(T.shape[0]):
        for i in range(T.shape[1]):
            qs, _ = _huang_q_sat_and_slope(float(T[k, i]), float(p[k, i]), params)
            out[k, i] = qs
    return out


def _make_multi_regime_columns(params):
    """5 columns spanning warm/moist, mixed-phase, cold cirrus, dry with condensate,
    and supersaturated + negative-tracer edge cases."""
    nlev, ncol = 8, 5
    p_int_1d = np.linspace(100000.0, 12000.0, nlev + 1)
    p_mid_1d = 0.5 * (p_int_1d[:-1] + p_int_1d[1:])
    p = np.broadcast_to(p_mid_1d[:, None], (nlev, ncol)).copy()
    p_int = np.broadcast_to(p_int_1d[:, None], (nlev + 1, ncol)).copy()

    T = np.zeros((nlev, ncol))
    # Col 0: warm tropical profile (295 -> 240 K)
    T[:, 0] = np.linspace(295.0, 240.0, nlev)
    # Col 1: mixed-phase midlatitude (278 -> 225 K)
    T[:, 1] = np.linspace(278.0, 225.0, nlev)
    # Col 2: cold polar/cirrus (255 -> 205 K)
    T[:, 2] = np.linspace(255.0, 205.0, nlev)
    # Col 3: dry profile with advected condensate
    T[:, 3] = np.linspace(290.0, 230.0, nlev)
    # Col 4: supersaturated + negative condensate ringing
    T[:, 4] = np.linspace(288.0, 220.0, nlev)

    qs = _q_sat_array(T, p, params)
    rh = np.array(
        [
            [0.92, 0.96, 0.90, 0.50, 1.05],
            [0.88, 0.94, 0.93, 0.60, 1.03],
            [0.95, 0.91, 0.96, 0.70, 0.97],
            [0.97, 0.89, 0.98, 0.75, 0.92],
            [0.90, 0.93, 0.95, 0.65, 1.04],
            [0.86, 0.97, 0.92, 0.55, 0.99],
            [0.80, 0.95, 0.94, 0.40, 1.02],
            [0.60, 0.88, 0.91, 0.30, 0.80],
        ]
    )
    qv = rh * qs
    qc = np.zeros((nlev, ncol))
    qi = np.zeros((nlev, ncol))
    qc[:, 0] = 4.0e-4
    qc[:, 1] = 2.0e-4
    qi[:, 1] = 1.5e-4
    qi[:, 2] = 3.0e-4
    qc[:, 3] = 1.0e-4
    qi[:, 3] = 5.0e-5
    qc[0:3, 4] = -2.0e-5
    qi[3:6, 4] = -1.0e-5
    qc[6:, 4] = 2.5e-4

    M = np.zeros((nlev, ncol))
    M[:, 0] = 2.0e-7
    M[:, 1] = 1.5e-7
    M[:, 2] = 5.0e-8
    M[:, 3] = -1.0e-7
    M[:, 4] = 3.0e-7

    u00_col = np.array([0.85, 0.85, 0.85, 0.85, 0.75])
    return T, qv, qc, qi, p, p_int, M, u00_col


def test_cover_identity_matches_sbk89_eq_3_13():
    """§5 test 1: output b equals 1 - sqrt((1 - U) / (1 - u00)) for U > u00 else 0, to round-off."""
    params = _default_params()
    T, qv, qc, qi, p, p_int, M, u00_col = _make_multi_regime_columns(params)
    T_n, qv_n, qc_n, qi_n, b_out, *_ = _sundqvist_step_kernel(
        T, qv, qc, qi, p, p_int, M, u00_col, 1200.0, params
    )
    qs_n = _q_sat_array(T_n, p, params)
    U_n = qv_n / qs_n
    expected_b = np.where(
        U_n <= u00_col[None, :],
        0.0,
        np.where(
            U_n >= 1.0,
            1.0,
            1.0 - np.sqrt(np.maximum(1.0 - U_n, 0.0) / (1.0 - u00_col[None, :])),
        ),
    )
    np.testing.assert_allclose(b_out, expected_b, rtol=1e-13, atol=1e-13)


def test_conservation_water_and_frozen_moist_enthalpy_all_switches_on():
    """§5 test 6: at dt = 1200 s with all switches on (including negative initial tracers,
    warm rain, cold snow, evaporation, and supersaturation guard):
    - sum((qv + qc + qi) * dp / g) + precip_amount is conserved to < 1e-12
    - sum((Cpd * T + Lv * qv - Lf * qi) * dp / g) - Lf * snowfall_amount is conserved to < 1e-10 relative."""
    params = _default_params()
    T, qv, qc, qi, p, p_int, M, u00_col = _make_multi_regime_columns(params)
    dp = np.abs(np.diff(p_int, axis=0))

    water_before = np.sum((qv + qc + qi) * dp / params.g, axis=0)
    enthalpy_before = np.sum(
        (params.Cpd * T + params.Lv * qv - params.Lf * qi) * dp / params.g, axis=0
    )

    (
        T_n,
        qv_n,
        qc_n,
        qi_n,
        b_out,
        precip_amt,
        precip_rate,
        snowfall_amt,
        guard_amt,
        shortfall_amt,
    ) = _sundqvist_step_kernel(T, qv, qc, qi, p, p_int, M, u00_col, 1200.0, params)

    assert np.all(shortfall_amt == 0.0)
    assert np.any(precip_amt > 0.0)
    assert np.any(snowfall_amt > 0.0)
    assert np.any(guard_amt > 0.0)
    np.testing.assert_allclose(precip_rate, precip_amt / (params.rho_w * 1200.0), rtol=1e-13)

    water_after = np.sum((qv_n + qc_n + qi_n) * dp / params.g, axis=0) + precip_amt
    enthalpy_after = (
        np.sum((params.Cpd * T_n + params.Lv * qv_n - params.Lf * qi_n) * dp / params.g, axis=0)
        - params.Lf * snowfall_amt
    )

    np.testing.assert_allclose(water_after, water_before, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(enthalpy_after, enthalpy_before, rtol=1e-10, atol=1e-6)


def test_physical_limits_sbk89():
    """§5 test 7:
    - U <= u00 with m > 0 gives b == 0, m == 0 (E_c evaporates condensate) and exact enthalpy conservation
    - b -> 1 as U -> 1
    - m / b << m_rF gives negligible autoconversion (< 1e-6 of m)
    - rain evaporation is identically 0 at U == 1 or b == 1
    - m >= 0 at dt = 1200 s even for large m and strong F_co * F_BF / F_Ci
    - cold microphysics (T = 225 K < 233 K) accelerates ice fallout via F_Ci and 5x c0."""
    params = _default_params()
    p_int = np.array([[100000.0], [80000.0], [60000.0], [40000.0]])
    p = 0.5 * (p_int[:-1] + p_int[1:])
    dp = np.abs(np.diff(p_int, axis=0))
    u00 = np.array([0.85])
    M0 = np.zeros((3, 1))

    # 1. U <= u00 with m > 0 -> b == 0, m == 0, exact enthalpy conservation
    T1 = np.array([[285.0], [260.0], [240.0]])
    qs1 = _q_sat_array(T1, p, params)
    qv1 = 0.6 * qs1
    qc1 = np.array([[2e-4], [1e-4], [0.0]])
    qi1 = np.array([[0.0], [1e-4], [5e-5]])
    h1_before = np.sum((params.Cpd * T1 + params.Lv * qv1 - params.Lf * qi1) * dp / params.g)
    T1_n, qv1_n, qc1_n, qi1_n, b1, prec1, _, snow1, _, _ = _sundqvist_step_kernel(
        T1, qv1, qc1, qi1, p, p_int, M0, u00, 1200.0, params
    )
    assert np.all(b1 == 0.0)
    assert np.all(qc1_n == 0.0) and np.all(qi1_n == 0.0)
    assert prec1[0] == 0.0 and snow1[0] == 0.0
    h1_after = np.sum((params.Cpd * T1_n + params.Lv * qv1_n - params.Lf * qi1_n) * dp / params.g)
    np.testing.assert_allclose(h1_after, h1_before, rtol=1e-13)

    # 2. b -> 1 as U -> 1
    T2 = np.array([[285.0], [280.0], [275.0]])
    qs2 = _q_sat_array(T2, p, params)
    qv2 = (1.0 - 1e-8) * qs2
    _, _, _, _, b2, *_ = _sundqvist_step_kernel(
        T2, qv2, np.zeros((3, 1)), np.zeros((3, 1)), p, p_int, M0, u00, 600.0, params
    )
    assert np.all(b2 > 0.999)

    # 3. m / b << m_rF gives negligible autoconversion (< 1e-6 of m)
    T3 = np.array([[285.0], [280.0], [275.0]])
    qs3 = _q_sat_array(T3, p, params)
    qv3 = 0.96 * qs3
    qc3 = np.full((3, 1), 1e-7)  # m / b ~ 2e-7 << mr = 3e-4 -> (m/(b*mr))^2 ~ 4e-7
    qi3 = np.zeros((3, 1))
    _, _, qc3_n, qi3_n, _, prec3, *_ = _sundqvist_step_kernel(
        T3, qv3, qc3, qi3, p, p_int, M0, u00, 600.0, params
    )
    m_before = np.sum(qc3 * dp / params.g)
    assert prec3[0] < 1e-6 * m_before

    # 4. Rain evaporation is identically 0 at U == 1 (b == 1)
    T4 = np.array([[285.0], [280.0], [275.0]])
    qs4 = _q_sat_array(T4, p, params)
    qv4 = qs4.copy()
    qc4 = np.array([[0.0], [0.0], [2e-3]])  # heavy rain generated at top level
    qi4 = np.zeros((3, 1))
    p_evap_on = _default_params(use_rain_evaporation=True)
    p_evap_off = _default_params(use_rain_evaporation=False)
    out_on = _sundqvist_step_kernel(T4, qv4, qc4, qi4, p, p_int, M0, u00, 600.0, p_evap_on)
    out_off = _sundqvist_step_kernel(T4, qv4, qc4, qi4, p, p_int, M0, u00, 600.0, p_evap_off)
    np.testing.assert_allclose(out_on[5], out_off[5], rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(out_on[1], out_off[1], rtol=1e-14, atol=1e-14)

    # 5. m >= 0 at dt = 1200 s even for large m and strong F_co * F_BF / F_Ci
    T5 = np.array([[260.0], [240.0], [220.0]])
    qs5 = _q_sat_array(T5, p, params)
    qv5 = 0.98 * qs5
    qc5 = np.full((3, 1), 5e-3)
    qi5 = np.full((3, 1), 5e-3)
    _, _, qc5_n, qi5_n, *_ = _sundqvist_step_kernel(
        T5, qv5, qc5, qi5, p, p_int, M0, u00, 1200.0, params
    )
    assert np.all(qc5_n >= 0.0) and np.all(qi5_n >= 0.0)

    # 6. Cold microphysics (T = 225 K < 233 K) accelerates ice fallout via F_Ci and 5x c0
    T6 = np.array([[225.0], [225.0], [225.0]])
    qs6 = _q_sat_array(T6, p, params)
    qv6 = 0.95 * qs6
    qc6 = np.zeros((3, 1))
    qi6 = np.full((3, 1), 2e-5)
    p_cold_on = _default_params(use_cold_microphysics=True, use_rain_evaporation=False)
    p_cold_off = _default_params(use_cold_microphysics=False, use_rain_evaporation=False)
    res_on = _sundqvist_step_kernel(T6, qv6, qc6, qi6, p, p_int, M0, u00, 1200.0, p_cold_on)
    res_off = _sundqvist_step_kernel(T6, qv6, qc6, qi6, p, p_int, M0, u00, 1200.0, p_cold_off)
    assert res_on[5][0] > 5.0 * res_off[5][0]
    assert np.all(res_on[3] < res_off[3])


@pytest.mark.skipif(not HAS_NUMBA, reason="needs numba")
def test_sundqvist_numba_vs_numpy_parity():
    """§5 test 9 (kernel): numba and numpy kernels agree to atol=1e-12 across warm, mixed, cold, dry,
    and supersaturated columns."""
    params = _default_params()
    T, qv, qc, qi, p, p_int, M, u00_col = _make_multi_regime_columns(params)
    out_nb = _sundqvist_step_kernel(T, qv, qc, qi, p, p_int, M, u00_col, 1200.0, params)
    out_np = _sundqvist_step_numpy(T, qv, qc, qi, p, p_int, M, u00_col, 1200.0, params)
    for a, b in zip(out_nb, out_np):
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-12)


def test_equilibrium_kernel_conservation_and_cover_identity():
    """§4 equilibrium closure conserves water & frozen moist enthalpy and satisfies cover (3.13)."""
    params = _default_params()
    T, qv, qc, qi, p, p_int, _, u00_col = _make_multi_regime_columns(params)
    dp = np.abs(np.diff(p_int, axis=0))

    water_before = np.sum((qv + qc + qi) * dp / params.g, axis=0)
    enthalpy_before = np.sum(
        (params.Cpd * T + params.Lv * qv - params.Lf * qi) * dp / params.g, axis=0
    )

    (
        T_n,
        qv_n,
        qc_n,
        qi_n,
        b_out,
        precip_amt,
        precip_rate,
        snowfall_amt,
        guard_amt,
        shortfall_amt,
    ) = _equilibrium_step_kernel(T, qv, qc, qi, p, p_int, u00_col, 1200.0, params)

    assert np.all(shortfall_amt == 0.0)
    water_after = np.sum((qv_n + qc_n + qi_n) * dp / params.g, axis=0) + precip_amt
    enthalpy_after = (
        np.sum((params.Cpd * T_n + params.Lv * qv_n - params.Lf * qi_n) * dp / params.g, axis=0)
        - params.Lf * snowfall_amt
    )
    np.testing.assert_allclose(water_after, water_before, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(enthalpy_after, enthalpy_before, rtol=1e-10, atol=1e-6)

    qs_n = _q_sat_array(T_n, p, params)
    U_n = qv_n / qs_n
    expected_b = np.where(
        U_n <= u00_col[None, :],
        0.0,
        np.where(
            U_n >= 1.0,
            1.0,
            1.0 - np.sqrt(np.maximum(1.0 - U_n, 0.0) / (1.0 - u00_col[None, :])),
        ),
    )
    np.testing.assert_allclose(b_out, expected_b, rtol=1e-13, atol=1e-13)
