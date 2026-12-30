import numpy as np
import pytest
from sympl import get_constant

from climt._core.backend import HAS_NUMBA
from climt._core.saturation import huang_q_sat_and_slope as _huang_q_sat_and_slope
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


# ---- Task 9: SundqvistCondensation Stepper, memory, §5 tests, and GFS smoke ----

from datetime import timedelta
import sympl
from sympl._core.tracers import reset_packers, reset_tracers
import climt


def _make_column_state(T_1d, qv_1d, qc_1d, qi_1d, p_int_1d, area_type=None, comp=None):
    nlev = len(T_1d)
    grid = climt.get_grid(nx=1, ny=1, nz=nlev)
    comps = [comp] if comp is not None else [climt.SundqvistCondensation()]
    state = climt.get_default_state(comps, grid_state=grid)
    p_mid_1d = 0.5 * (p_int_1d[:-1] + p_int_1d[1:])
    state["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int_1d
    state["air_pressure"].values[:, 0, 0] = p_mid_1d
    state["air_temperature"].values[:, 0, 0] = T_1d
    state["specific_humidity"].values[:, 0, 0] = qv_1d
    if "cloud_liquid_water_mixing_ratio" in state:
        state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] = qc_1d
    if "cloud_ice_mixing_ratio" in state:
        state["cloud_ice_mixing_ratio"].values[:, 0, 0] = qi_1d
    if area_type is not None and "area_type" in state:
        state["area_type"].values[:] = area_type
    return state


def _null_limit_pair(T_1d, p_int):
    """Sundqvist at u00 = 1 - 1e-9 without autoconversion, and HuangCondensation,
    one 600 s step each from the same column 0.05 % supersaturated everywhere."""
    params = _default_params()
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    qs_1d = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0]
                      for t, p in zip(T_1d, p_mid)])
    qv_1d = 1.0005 * qs_1d
    sund = climt.SundqvistCondensation(
        u00=1.0 - 1e-9,
        use_autoconversion=False,
        use_rain_evaporation=False,
    )
    huang = climt.HuangCondensation()
    state_s = _make_column_state(T_1d, qv_1d, np.zeros(3), np.zeros(3), p_int, comp=sund)
    state_h = _make_column_state(T_1d, qv_1d, np.zeros(3), np.zeros(3), p_int, comp=huang)
    _, out_s = sund(state_s, timedelta(seconds=600))
    _, out_h = huang(state_h, timedelta(seconds=600))
    return out_s, out_h


def test_null_limit_u00_to_one_matches_huang_condensation():
    """§5 test 2: u00 = 1 - 1e-9, use_autoconversion=False, supersaturated start ->
    output T and q_v match HuangCondensation to rtol=1e-6, in a column too warm to
    make ice."""
    p_int = np.array([100000.0, 85000.0, 65000.0, 40000.0])
    out_s, out_h = _null_limit_pair(np.array([300.0, 292.0, 285.0]), p_int)
    for name in ("air_temperature", "specific_humidity"):
        np.testing.assert_allclose(out_s[name].values, out_h[name].values, rtol=1e-6)


def test_null_limit_differs_from_huang_only_where_huangs_ice_melts():
    """With ice aloft the two part ways in the lowest layer only. Sundqvist keeps
    its condensate in the layer as cloud; HuangCondensation rains it out at once,
    and the 288 K layer melts the ice falling from the 260 K and 230 K layers, so
    it ends colder. The layers that make the ice still match to rtol=1e-6."""
    p_int = np.array([100000.0, 85000.0, 65000.0, 40000.0])
    out_s, out_h = _null_limit_pair(np.array([288.0, 260.0, 230.0]), p_int)
    s = {name: out_s[name].values.ravel() for name in ("air_temperature", "specific_humidity")}
    h = {name: out_h[name].values.ravel() for name in ("air_temperature", "specific_humidity")}
    for name in s:
        np.testing.assert_allclose(s[name][1:], h[name][1:], rtol=1e-6)
    cooling = float(s["air_temperature"][0] - h["air_temperature"][0])
    assert 0.0 < cooling < 1e-3, cooling


def test_memory_measures_known_forcing_and_tracks_sbk89_reference():
    """§5 test 3: drive a single column with constant A_q (then constant A_T) between calls.
    Measured M from call 2 onward matches SBK89 (3.18) to rtol=1e-12, and condensate history
    tracks a test-local reference integrator of (3.17)-(3.20) to O(dt)."""
    params = _default_params(use_autoconversion=False, use_rain_evaporation=False)
    p_int = np.array([100000.0, 85000.0, 70000.0, 55000.0])
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    T0 = np.array([286.0, 282.0, 278.0])
    qs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T0, p_mid)])
    qv0 = 0.90 * qs0
    qc0 = np.full(3, 1.0e-4)
    qi0 = np.zeros(3)

    # Part A: constant moisture forcing A_q
    A_q = 2.0e-7  # kg/kg/s
    dt_sec = 60.0
    dt = timedelta(seconds=dt_sec)
    nsteps = 15

    comp = climt.SundqvistCondensation(
        u00=0.85,
        use_autoconversion=False,
        use_rain_evaporation=False,
    )
    state = _make_column_state(T0, qv0, qc0, qi0, p_int, comp=comp)

    # Call 1: initializes memory (M == 0)
    _, new_state = comp(state, dt)
    state.update(new_state)
    np.testing.assert_allclose(comp.last_moisture_supply, 0.0, atol=1e-15)

    # Reference integrator of SBK89 (3.17)-(3.20) with explicit Euler at fine substep
    T_ref = state["air_temperature"].values[:, 0, 0].copy()
    qv_ref = state["specific_humidity"].values[:, 0, 0].copy()
    m_ref = state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0].copy()
    sub = 20
    dt_sub = dt_sec / sub

    for _ in range(nsteps):
        state["specific_humidity"].values[:, 0, 0] += A_q * dt_sec
        state["time"] += dt
        _, new_state = comp(state, dt)
        state.update(new_state)

        # Measured M must equal A_q to round-off
        np.testing.assert_allclose(
            comp.last_moisture_supply[:, 0], np.full(3, A_q), rtol=1e-12, atol=1e-18
        )

        # Advance fine reference integrator of SBK89 (3.17)-(3.20)
        for _s in range(sub):
            for k in range(3):
                qs_k, dqs_k = _huang_q_sat_and_slope(float(T_ref[k]), float(p_mid[k]), params)
                U_k = qv_ref[k] / qs_k
                b_k = 1.0 - np.sqrt((1.0 - U_k) / (1.0 - 0.85))
                two_term = 2.0 * (1.0 - b_k) * (1.0 - 0.85)
                dU_dt = two_term * (1.0 - b_k) * A_q / (qs_k * two_term + m_ref[k] / b_k)
                Q_k = (A_q - qs_k * dU_dt) / (1.0 + U_k * (params.Lv / params.Cpd) * dqs_k)
                qv_ref[k] += (A_q - Q_k) * dt_sub
                m_ref[k] += Q_k * dt_sub
                T_ref[k] += (params.Lv / params.Cpd) * Q_k * dt_sub

    m_model = state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0]
    np.testing.assert_allclose(m_model, m_ref, rtol=3e-2)

    # Part B: constant cooling forcing A_T
    A_T = -2.0e-4  # K/s
    comp_T = climt.SundqvistCondensation(
        u00=0.85,
        use_autoconversion=False,
        use_rain_evaporation=False,
    )
    state_T = _make_column_state(T0, qv0, qc0, qi0, p_int, comp=comp_T)
    _, new_state = comp_T(state_T, dt)
    state_T.update(new_state)

    for _ in range(5):
        state_T["air_temperature"].values[:, 0, 0] += A_T * dt_sec
        state_T["time"] += dt
        T_in = state_T["air_temperature"].values[:, 0, 0].copy()
        qv_in = state_T["specific_humidity"].values[:, 0, 0].copy()
        expected_M = np.empty(3)
        for k in range(3):
            qs_k, dqs_k = _huang_q_sat_and_slope(float(T_in[k]), float(p_mid[k]), params)
            expected_M[k] = -(qv_in[k] / qs_k) * dqs_k * A_T
        _, new_state = comp_T(state_T, dt)
        state_T.update(new_state)
        np.testing.assert_allclose(
            comp_T.last_moisture_supply[:, 0], expected_M, rtol=1e-12, atol=1e-18
        )


def test_equilibrium_crosscheck_and_fill_term_ratio():
    """§5 test 4: starting on §2 equilibrium:
    - use_fill_term=False tracks equilibrium to O(dt) under moistening and within
      (1 - u00) * b * (1 - b) / U under cooling.
    - use_fill_term=True condenses at ratio (3 - 2*b) / (2 - b) relative to fill-off
      while on equilibrium."""
    params = _default_params(use_autoconversion=False, use_rain_evaporation=False)
    p_int = np.array([100000.0, 85000.0, 70000.0, 55000.0])
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    T0 = np.array([288.0, 284.0, 280.0])
    u00 = 0.85
    b0 = np.array([0.3, 0.5, 0.7])
    U0 = 1.0 - (1.0 - u00) * (1.0 - b0) ** 2
    qs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T0, p_mid)])
    qv0 = U0 * qs0
    m0 = (1.0 - u00) * qs0 * b0 ** 2

    dt = timedelta(seconds=30.0)
    dt_sec = 30.0

    # 1. Pure moistening: fill-off vs equilibrium, and fill-on / fill-off ratio == (3-2b)/(2-b)
    A_q = 1.0e-7
    comp_off = climt.SundqvistCondensation(
        u00=u00, use_autoconversion=False, use_rain_evaporation=False, use_fill_term=False
    )
    comp_on = climt.SundqvistCondensation(
        u00=u00, use_autoconversion=False, use_rain_evaporation=False, use_fill_term=True
    )
    comp_eq = climt.SundqvistCondensation(
        u00=u00, closure="equilibrium", use_autoconversion=False, use_rain_evaporation=False
    )

    st_off = _make_column_state(T0, qv0, m0, np.zeros(3), p_int, comp=comp_off)
    st_on = _make_column_state(T0, qv0, m0, np.zeros(3), p_int, comp=comp_on)
    st_eq = _make_column_state(T0, qv0, m0, np.zeros(3), p_int, comp=comp_eq)

    # Prime memory on exact equilibrium (M = 0 -> state unchanged)
    for c, st in [(comp_off, st_off), (comp_on, st_on), (comp_eq, st_eq)]:
        _, ns = c(st, dt)
        st.update(ns)

    # Single small forcing step: check exact fill-term ratio (3 - 2*b) / (2 - b)
    m_before = st_off["cloud_liquid_water_mixing_ratio"].values[:, 0, 0].copy()
    for c, st in [(comp_off, st_off), (comp_on, st_on), (comp_eq, st_eq)]:
        st["specific_humidity"].values[:, 0, 0] += A_q * dt_sec
        st["time"] += dt
        _, ns = c(st, dt)
        st.update(ns)

    dm_off = st_off["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] - m_before
    dm_on = st_on["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] - m_before
    dm_eq = st_eq["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] - m_before

    expected_ratio = (3.0 - 2.0 * b0) / (2.0 - b0)
    np.testing.assert_allclose(dm_on / dm_off, expected_ratio, rtol=1e-2)

    # Literal SBK89 (3.17)+(3.20) has latent-heating denominator (1 + gamma), whereas
    # the top-hat equilibrium has (1 + b * gamma), where gamma = U * (Lv / Cpd) * dqs/dT.
    dqs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[1] for t, p in zip(T0, p_mid)])
    gamma0 = U0 * (params.Lv / params.Cpd) * dqs0
    lh_ratio = (1.0 + b0 * gamma0) / (1.0 + gamma0)
    np.testing.assert_allclose(dm_off, dm_eq * lh_ratio, rtol=2e-2)

    # At cold T (small gamma ~ 0.015), literal SBK89 with fill-off tracks equilibrium directly to O(dt)
    T_cold = np.array([235.0, 232.0, 228.0])
    qs_c = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T_cold, p_mid)])
    qv_c = U0 * qs_c
    m_c = (1.0 - u00) * qs_c * b0 ** 2
    A_q_cold = 1.0e-9
    comp_off_cold = climt.SundqvistCondensation(
        u00=u00, use_autoconversion=False, use_rain_evaporation=False,
        use_fill_term=False, use_phase_split=False,
    )
    comp_eq_cold = climt.SundqvistCondensation(
        u00=u00, closure="equilibrium", use_autoconversion=False,
        use_rain_evaporation=False, use_phase_split=False,
    )
    st_off_cold = _make_column_state(T_cold, qv_c, m_c, np.zeros(3), p_int, comp=comp_off_cold)
    st_eq_cold = _make_column_state(T_cold, qv_c, m_c, np.zeros(3), p_int, comp=comp_eq_cold)
    for c, st in [(comp_off_cold, st_off_cold), (comp_eq_cold, st_eq_cold)]:
        _, ns = c(st, dt)
        st.update(ns)
    for _ in range(10):
        for c, st in [(comp_off_cold, st_off_cold), (comp_eq_cold, st_eq_cold)]:
            st["specific_humidity"].values[:, 0, 0] += A_q_cold * dt_sec
            st["time"] += dt
            _, ns = c(st, dt)
            st.update(ns)
    np.testing.assert_allclose(
        st_off_cold["cloud_liquid_water_mixing_ratio"].values[:, 0, 0],
        st_eq_cold["cloud_liquid_water_mixing_ratio"].values[:, 0, 0],
        rtol=2e-2,
    )

    # 2. Pure cooling: fill-off (scaled by lh_ratio) stays within (1 - u00) * b * (1 - b) / U bound
    A_T = -1.0e-4
    comp_off_c = climt.SundqvistCondensation(
        u00=u00, use_autoconversion=False, use_rain_evaporation=False, use_fill_term=False
    )
    comp_eq_c = climt.SundqvistCondensation(
        u00=u00, closure="equilibrium", use_autoconversion=False, use_rain_evaporation=False
    )
    st_off_c = _make_column_state(T0, qv0, m0, np.zeros(3), p_int, comp=comp_off_c)
    st_eq_c = _make_column_state(T0, qv0, m0, np.zeros(3), p_int, comp=comp_eq_c)
    for c, st in [(comp_off_c, st_off_c), (comp_eq_c, st_eq_c)]:
        _, ns = c(st, dt)
        st.update(ns)

    m_before_c = st_off_c["cloud_liquid_water_mixing_ratio"].values[:, 0, 0].copy()
    for c, st in [(comp_off_c, st_off_c), (comp_eq_c, st_eq_c)]:
        st["air_temperature"].values[:, 0, 0] += A_T * dt_sec
        st["time"] += dt
        _, ns = c(st, dt)
        st.update(ns)

    dm_off_c = st_off_c["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] - m_before_c
    dm_eq_c = st_eq_c["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] - m_before_c
    rel_diff = np.abs(dm_off_c - dm_eq_c * lh_ratio) / np.abs(dm_eq_c * lh_ratio)
    bound = (1.0 - u00) * b0 * (1.0 - b0) / U0 + 1e-2
    assert np.all(rel_diff < bound)


def test_memory_hygiene_same_time_first_call_shape_change_and_non_monotonic():
    """§5 test 5 + Review Focus:
    - first call has M == 0
    - repeated call at same state['time'] returns bit-identical outputs and leaves memory untouched
    - grid shape change resets memory (M == 0)
    - missing time or t_now < t_prev resets memory safely without ZeroDivisionError or NaN
    - UnytTimeDelta works without unit errors."""
    params = _default_params()
    p_int = np.array([100000.0, 85000.0, 70000.0, 55000.0])
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    T0 = np.array([286.0, 280.0, 274.0])
    qs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T0, p_mid)])
    qv0 = 0.92 * qs0
    qc0 = np.full(3, 1.5e-4)

    comp = climt.SundqvistCondensation()
    state = _make_column_state(T0, qv0, qc0, np.zeros(3), p_int, comp=comp)
    dt = timedelta(seconds=600)

    # 1. First call has M == 0
    diag1, out1 = comp(state, dt)
    np.testing.assert_array_equal(comp.last_moisture_supply, np.zeros((3, 1)))

    # Advance state with forcing -> call 2 has nonzero M
    state.update(out1)
    state["specific_humidity"].values[:, 0, 0] += 1.0e-4
    state["time"] += dt
    diag2a, out2a = comp(state, dt)
    M_after_2a = comp.last_moisture_supply.copy()
    assert np.all(M_after_2a > 0.0)

    # 2. Repeated call at the same state['time'] returns bit-identical output & leaves memory untouched
    qv_prev_snap = comp._qv_prev.copy()
    diag2b, out2b = comp(state, dt)
    for k in out2a:
        np.testing.assert_array_equal(out2a[k].values, out2b[k].values)
    for k in diag2a:
        np.testing.assert_array_equal(diag2a[k].values, diag2b[k].values)
    np.testing.assert_array_equal(comp.last_moisture_supply, M_after_2a)
    np.testing.assert_array_equal(comp._qv_prev, qv_prev_snap)

    # 3. Grid shape change resets memory (M == 0)
    grid2 = climt.get_grid(nx=2, ny=1, nz=3)
    state2 = climt.get_default_state([comp], grid_state=grid2)
    state2["time"] = state["time"] + dt
    _, out_shape = comp(state2, dt)
    np.testing.assert_array_equal(comp.last_moisture_supply, np.zeros((3, 2)))
    assert np.all(np.isfinite(out_shape["air_temperature"].values))

    # 4. Non-monotonic time (t_now < t_prev) resets memory safely without ZeroDivisionError/NaN
    state2_back = climt.get_default_state([comp], grid_state=grid2)
    state2_back["time"] = state["time"]  # earlier than state2['time']
    _, out_back = comp(state2_back, dt)
    np.testing.assert_array_equal(comp.last_moisture_supply, np.zeros((3, 2)))
    assert np.all(np.isfinite(out_back["air_temperature"].values))

    # 5. Missing time in array_call (and time=None) resets memory safely
    raw = {
        "air_temperature": T0[:, None].copy(),
        "specific_humidity": qv0[:, None].copy(),
        "cloud_liquid_water_mixing_ratio": qc0[:, None].copy(),
        "cloud_ice_mixing_ratio": np.zeros((3, 1)),
        "air_pressure": p_mid[:, None].copy(),
        "air_pressure_on_interface_levels": p_int[:, None].copy(),
    }
    _, out_notime = comp.array_call(raw, dt)
    assert np.all(np.isfinite(out_notime["air_temperature"]))
    assert comp.last_moisture_supply is None

    # 6. UnytTimeDelta works without unit errors
    comp.reset_memory()
    utd = climt.UnytTimeDelta(seconds=600)
    state_u = _make_column_state(T0, qv0, qc0, np.zeros(3), p_int, comp=comp)
    diag_u, out_u = comp(state_u, utd)
    assert np.all(np.isfinite(out_u["air_temperature"].values))
    assert np.all(np.isfinite(diag_u["stratiform_precipitation_rate"].values))


def test_timestep_convergence_one_day_single_column():
    """§5 test 8: halving dt (1200 s -> 600 s -> 300 s) over 1 day under steady forcing
    converges monotonically with |result(600) - result(300)| < 0.05 * |result(300)|."""
    params = _default_params()
    p_int = np.array([100000.0, 85000.0, 70000.0, 55000.0, 40000.0])
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    T0 = np.array([288.0, 280.0, 270.0, 255.0])
    qs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T0, p_mid)])
    qv0 = 0.90 * qs0
    qc0 = np.full(4, 1.0e-4)
    qi0 = np.zeros(4)
    A_q = 5.0e-8  # gentle moistening over 1 day
    total_sec = 86400

    precip_totals = []
    for dt_sec in (1200, 600, 300):
        comp = climt.SundqvistCondensation()
        state = _make_column_state(T0, qv0, qc0, qi0, p_int, comp=comp)
        dt = timedelta(seconds=dt_sec)
        total_precip = 0.0
        for _ in range(total_sec // dt_sec):
            state["specific_humidity"].values[:, 0, 0] += A_q * dt_sec
            state["time"] += dt
            diag, new_state = comp(state, dt)
            state.update(new_state)
            total_precip += float(diag["precipitation_amount"].values[0, 0])
        precip_totals.append(total_precip)

    p1200, p600, p300 = precip_totals
    assert p300 > 0.0
    diff_coarse = abs(p1200 - p300)
    diff_fine = abs(p600 - p300)
    assert diff_fine < diff_coarse
    assert diff_fine < 0.05 * abs(p300)


def test_output_cloud_fraction_false_and_class_dict_isolation():
    """output_cloud_fraction=False omits cloud_area_fraction_in_atmosphere_layer without
    mutating SundqvistCondensation.diagnostic_properties; use_land_u00=True applies 0.75 on land
    and 0.85 on sea without mutating class input_properties."""
    cls_in_keys = set(climt.SundqvistCondensation.input_properties.keys())
    cls_diag_keys = set(climt.SundqvistCondensation.diagnostic_properties.keys())

    c_nocf = climt.SundqvistCondensation(output_cloud_fraction=False)
    c_land = climt.SundqvistCondensation(use_land_u00=True)
    c_def = climt.SundqvistCondensation()

    assert "cloud_area_fraction_in_atmosphere_layer" not in c_nocf.diagnostic_properties
    assert "cloud_area_fraction_in_atmosphere_layer" in c_def.diagnostic_properties
    assert "area_type" in c_land.input_properties
    assert "area_type" not in c_def.input_properties
    assert set(climt.SundqvistCondensation.input_properties.keys()) == cls_in_keys
    assert set(climt.SundqvistCondensation.diagnostic_properties.keys()) == cls_diag_keys

    # Verify land gets u00=0.75 (cloudy at RH=0.80) while sea gets u00=0.85 (clear at RH=0.80)
    params = _default_params()
    grid = climt.get_grid(nx=2, ny=1, nz=3)
    state = climt.get_default_state([c_land], grid_state=grid)
    p_int = np.array([100000.0, 85000.0, 70000.0, 55000.0])
    p_mid = 0.5 * (p_int[:-1] + p_int[1:])
    T0 = np.array([285.0, 280.0, 275.0])
    qs0 = np.array([_huang_q_sat_and_slope(float(t), float(p), params)[0] for t, p in zip(T0, p_mid)])
    for j in range(2):
        state["air_pressure_on_interface_levels"].values[:, 0, j] = p_int
        state["air_pressure"].values[:, 0, j] = p_mid
        state["air_temperature"].values[:, 0, j] = T0
        state["specific_humidity"].values[:, 0, j] = 0.80 * qs0
    state["area_type"].values[0, 0] = "land"
    state["area_type"].values[0, 1] = "sea"

    diag, _ = c_land(state, timedelta(seconds=600))
    cf = diag["cloud_area_fraction_in_atmosphere_layer"].values
    assert np.all(cf[:, 0, 0] > 0.0)
    assert np.all(cf[:, 0, 1] == 0.0)

    # Also check output_cloud_fraction=False truly omits cloud_area_fraction_in_atmosphere_layer
    state_nocf = _make_column_state(T0, 0.90 * qs0, np.zeros(3), np.zeros(3), p_int, comp=c_nocf)
    diag_nocf, _ = c_nocf(state_nocf, timedelta(seconds=600))
    assert "cloud_area_fraction_in_atmosphere_layer" not in diag_nocf


def test_sundqvist_gfs_smoke_with_tracers_and_error_without():
    """§5 test 9: in try/finally resetting sympl tracers/packers:
    - Without registered tracers, pairing with GFS raises a clear error mentioning register_tracer.
    - With cloud_liquid_water_mixing_ratio and cloud_ice_mixing_ratio registered,
      GFSDynamicalCore([TimeDifferencingWrapper(SundqvistCondensation())]) runs 4 steps cleanly,
      stays finite, and produces nonzero cloud condensate."""
    gfs_mod = pytest.importorskip("gfs_dynamical_core")
    GFSDynamicalCore = gfs_mod.GFSDynamicalCore

    prev_backend = sympl.get_backend()
    reset_tracers()
    reset_packers()
    try:
        sympl.set_backend(sympl.DataArrayBackend())
        # 1. Without tracers registered -> clear error mentioning register_tracer
        sund_unreg = climt.SundqvistCondensation()
        dycore_bad = GFSDynamicalCore([sympl.TimeDifferencingWrapper(sund_unreg)])
        grid = climt.get_grid(nx=16, ny=16, nz=6)
        state_bad = climt.get_default_state([dycore_bad], grid_state=grid)
        with pytest.raises(RuntimeError, match="register_tracer"):
            dycore_bad(state_bad, timedelta(seconds=600))

        # Clear dycore_bad's TracerPacker before registering tracers
        reset_tracers()
        reset_packers()

        # 2. With tracers registered -> runs 4 steps cleanly, finite, nonzero condensate
        sympl.register_tracer("cloud_liquid_water_mixing_ratio", "kg/kg")
        sympl.register_tracer("cloud_ice_mixing_ratio", "kg/kg")
        sund = climt.SundqvistCondensation()
        dycore = GFSDynamicalCore([sympl.TimeDifferencingWrapper(sund)])
        state = climt.get_default_state([dycore], grid_state=grid)
        # Initialize moist lower/mid troposphere so clouds form immediately
        params = _default_params()
        T_arr = state["air_temperature"].values
        p_arr = state["air_pressure"].values
        q_arr = state["specific_humidity"].values
        for k in range(T_arr.shape[0]):
            for j in range(T_arr.shape[1]):
                for i in range(T_arr.shape[2]):
                    qs, _ = _huang_q_sat_and_slope(float(T_arr[k, j, i]), float(p_arr[k, j, i]), params)
                    q_arr[k, j, i] = 0.96 * qs
        # Add a small baroclinic/moist perturbation so dynamics creates supply M
        state["eastward_wind"].values[:] = 10.0

        dt = timedelta(seconds=600)
        for _ in range(4):
            diag, new_state = dycore(state, dt)
            state.update(new_state)
            state.update(diag)
            state["time"] += dt

        qc = state["cloud_liquid_water_mixing_ratio"].values
        qi = state["cloud_ice_mixing_ratio"].values
        assert np.all(np.isfinite(state["air_temperature"].values))
        assert np.all(np.isfinite(qc)) and np.all(np.isfinite(qi))
        assert np.max(qc + qi) > 0.0
    finally:
        reset_tracers()
        reset_packers()
        sympl.set_backend(prev_backend)


def test_sundqvist_and_in_cloud_water_path_under_unyt_backend():
    """SundqvistCondensation and InCloudWaterPath work end-to-end under UnytBackend
    with UnytTimeDelta and restore the original Sympl backend afterward."""
    from sympl import get_backend, set_backend

    prev_backend = get_backend()
    try:
        set_backend(climt.UnytBackend())
        sund = climt.SundqvistCondensation()
        icwp = climt.InCloudWaterPath()
        grid = climt.get_grid(nx=2, ny=1, nz=10)
        state = climt.get_default_state([sund, icwp], grid_state=grid)
        params = _default_params()
        T_arr = np.asarray(state["air_temperature"].values)
        p_arr = np.asarray(state["air_pressure"].values)
        q_init = np.empty_like(T_arr)
        for idx in np.ndindex(T_arr.shape):
            qs, _ = _huang_q_sat_and_slope(float(T_arr[idx]), float(p_arr[idx]), params)
            q_init[idx] = 1.05 * qs
        state["specific_humidity"].values[:] = q_init

        dt = climt.UnytTimeDelta(seconds=600)
        diag_s, new_s = sund(state, dt)
        state.update(new_s)
        state.update(diag_s)
        diag_i = icwp(state)

        lwp = np.asarray(
            diag_i["mass_content_of_cloud_liquid_water_in_atmosphere_layer"]
            .to_units("kg m^-2")
            .values
        )
        iwp = np.asarray(
            diag_i["mass_content_of_cloud_ice_in_atmosphere_layer"]
            .to_units("kg m^-2")
            .values
        )
        precip = np.asarray(
            diag_s["stratiform_precipitation_rate"].to_units("m s^-1").values
        )
        assert np.all(np.isfinite(lwp)) and np.all(np.isfinite(iwp))
        assert np.all(np.isfinite(precip))
        assert np.max(lwp + iwp) > 0.0
    finally:
        set_backend(prev_backend)

