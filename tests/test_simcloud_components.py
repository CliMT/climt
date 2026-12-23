"""SimCloud and the components that go with it: the numba kernel against the
numpy reference, the omega gate, HuangCondensation's water and energy budget,
SurfaceSpecificHumidity, LagrangianPressureTendency, DiagnosticAsTendency, and
RRTMG giving identical output on any number of OpenMP threads."""
import os
import subprocess
import sys
import textwrap
from datetime import timedelta

import numpy as np
import pytest

import climt
from climt import (
    DiagnosticAsTendency,
    HuangCondensation,
    LagrangianPressureTendency,
    SimCloud,
    SurfaceSpecificHumidity,
    get_default_state,
    get_grid,
)
from climt._components.simcloud.component import simcloud_core, simcloud_kernel
from climt._core.backend import HAS_NUMBA


def moist_state(components, nx=8, ny=6, nz=20, seed=0):
    """A default state with varied temperature, humidity and omega, and a
    temperature inversion above the lowest layer (for stratocumulus)."""
    rng = np.random.default_rng(seed)
    state = get_default_state(components, grid_state=get_grid(nx=nx, ny=ny, nz=nz))
    temperature = state['air_temperature'].values
    temperature[:] = temperature + rng.normal(0, 3, temperature.shape)
    temperature[1] += 6.0
    profile = 0.015 * np.exp(-np.arange(nz) / 4.0)[:, None, None]
    state['specific_humidity'].values[:] = profile * rng.uniform(0.6, 1.3, temperature.shape)
    if 'lagrangian_tendency_of_air_pressure' in state:
        state['lagrangian_tendency_of_air_pressure'].values[:] = rng.normal(0, 0.05, temperature.shape)
    return state


def columns(state, name):
    """(level, column) float64 view of a 3-D field, or (column,) of a 2-D one."""
    values = np.asarray(state[name].values, dtype=np.float64)
    return values.reshape(values.shape[0], -1) if values.ndim == 3 else values.ravel()


@pytest.mark.skipif(not HAS_NUMBA, reason="needs numba")
def test_kernel_matches_numpy_reference():
    simcloud = SimCloud()
    state = moist_state([simcloud])
    p, p_int, T, q, ps, omega = (columns(state, name) for name in (
        'air_pressure', 'air_pressure_on_interface_levels', 'air_temperature',
        'specific_humidity', 'surface_air_pressure', 'lagrangian_tendency_of_air_pressure'))
    is_ocean = np.arange(ps.shape[0]) % 2 == 0
    for gate in (omega, None):
        reference = simcloud_core(p, p_int, T, q, ps, simcloud.params, omega=gate, is_ocean=is_ocean)
        kernel = simcloud_kernel(p, T, q, ps, omega, gate is not None, is_ocean, simcloud.params)
        for name, fast in zip(('cloud_fraction', 'qcl', 'qci'), kernel[:3]):
            np.testing.assert_allclose(fast, reference[name], rtol=0, atol=1e-12)
    cf = reference['cloud_fraction']
    assert cf.max() > 0
    clear = cf == 0
    assert np.any(clear)
    assert np.all(reference['qcl'][clear] == 0.0)
    assert np.all(reference['qci'][clear] == 0.0)
    qcl_val_kg = simcloud.params.qcl_val / 1000.0
    expected_in_cloud = np.clip(qcl_val_kg * (T - 220.0) / 60.0, 3e-7, qcl_val_kg)
    np.testing.assert_allclose(
        (reference['qcl'] + reference['qci'])[~clear], expected_in_cloud[~clear], rtol=0, atol=1e-15
    )


def test_cloud_fraction_in_range_and_none_above_100hpa():
    simcloud = SimCloud()
    state = moist_state([simcloud])
    cloud = simcloud(state)['cloud_area_fraction_in_atmosphere_layer'].values
    assert cloud.min() >= 0 and cloud.max() <= 1
    assert np.all(cloud[state['air_pressure'].values < 10000.0] == 0)


def test_use_omega_false_needs_no_omega():
    simcloud = SimCloud(use_omega=False)
    assert 'lagrangian_tendency_of_air_pressure' not in simcloud.input_properties
    assert 'lagrangian_tendency_of_air_pressure' in SimCloud.input_properties
    assert 'area_type' in SimCloud.input_properties
    state = moist_state([simcloud])
    assert 'lagrangian_tendency_of_air_pressure' not in state
    simcloud(state)


@pytest.mark.parametrize('warming', [-15.0, -40.0], ids=['melts_in_air', 'melts_at_ground'])
def test_huang_condensation_conserves_water_and_energy(warming):
    """The column keeps exactly Lv times the precipitation: fusion heat
    released where ice forms is paid back where the ice melts, in warm air on
    the way down or, for a column below freezing, by the lowest layer."""
    condensation = HuangCondensation()
    state = moist_state([condensation])
    state['air_temperature'].values[:] += warming
    state['specific_humidity'].values[:] *= 3.0          # well above saturation
    diagnostics, new = condensation(state, timedelta(minutes=10))

    dp = -np.diff(state['air_pressure_on_interface_levels'].values, axis=0)
    params = condensation._params
    water_lost = np.sum((state['specific_humidity'].values - new['specific_humidity'].values) * dp / params.g,
                        axis=0)
    precipitation = diagnostics['precipitation_amount'].values
    assert precipitation.max() > 0
    np.testing.assert_allclose(precipitation, water_lost, rtol=1e-10, atol=1e-12)

    T = state['air_temperature'].values
    ice_share = 1.0 - np.clip((T - params.T_min) / (params.T_max - params.T_min), 0.0, 1.0)
    condensed = state['specific_humidity'].values - new['specific_humidity'].values
    assert np.sum(ice_share * condensed) > 0             # some of it formed as ice
    column_heating = np.sum(params.Cpd * (new['air_temperature'].values - T) * dp / params.g, axis=0)
    np.testing.assert_allclose(column_heating, params.Lv * precipitation, rtol=1e-10, atol=1e-9)


def _column(T, q_over_q_sat, p, p_int, params):
    from climt._components.simcloud.condensation import _condensation_kernel
    from climt._core.saturation import huang_q_sat
    T = np.array(T, dtype=float)[:, None]
    p = np.array(p, dtype=float)[:, None]
    q = np.array(q_over_q_sat, dtype=float)[:, None] * huang_q_sat(T, p, params)
    return T, q, _condensation_kernel(T, q, p, np.array(p_int, dtype=float)[:, None], params)


def test_huang_condensation_melts_ice_in_warm_air_below():
    """Ice formed at 250 K melts in the 290 K layer under it, which pays
    Lf per kilogram; the ice-forming layer keeps its fusion heat."""
    params = HuangCondensation()._params
    p_int = [1.0e5, 8.0e4, 3.0e4]
    T, q, (T_new, q_new, precip) = _column([290.0, 250.0], [0.5, 3.0], [9.0e4, 5.0e4], p_int, params)
    g, cp = params.g, params.Cpd
    f_liq = (250.0 - params.T_min) / (params.T_max - params.T_min)
    condensed = q[1, 0] - q_new[1, 0]
    ice = (1.0 - f_liq) * condensed * 5.0e4 / g
    assert q_new[0, 0] == q[0, 0]                         # the warm layer is subsaturated
    assert T_new[1, 0] - 250.0 == pytest.approx((params.Lv + (1.0 - f_liq) * params.Lf) * condensed / cp,
                                                rel=1e-12)
    assert 290.0 - T_new[0, 0] == pytest.approx(params.Lf * g * ice / (cp * 2.0e4), rel=1e-12)
    assert precip[0] == pytest.approx(condensed * 5.0e4 / g, rel=1e-12)


def test_huang_condensation_melting_layer_is_left_saturated():
    """A saturated warm layer melts the ice falling into it before it
    condenses, so the melting's cooling cannot leave it supersaturated."""
    from climt._core.saturation import huang_q_sat
    params = HuangCondensation()._params
    p_int = [1.0e5, 8.0e4, 3.0e4]
    T, q, (T_new, q_new, precip) = _column([290.0, 250.0], [1.0, 3.0], [9.0e4, 5.0e4], p_int, params)
    assert T_new[0, 0] < 290.0                            # it melted ice
    assert q_new[0, 0] < q[0, 0]                          # and condensed what the cooling released
    relative_humidity = q_new[0, 0] / huang_q_sat(T_new[0, 0], 9.0e4, params)
    assert relative_humidity < 1.0 + 1e-4


def test_huang_condensation_melting_stops_at_freezing():
    """A layer just above freezing melts what it can and stops at the
    freezing temperature; the warm layer below melts the rest."""
    params = HuangCondensation()._params
    p_int = [1.0e5, 9.0e4, 8.9e4, 2.0e4]
    T_cold, T_marginal = 240.0, params.T_freeze + 0.01
    T, q, (T_new, q_new, precip) = _column(
        [290.0, T_marginal, T_cold], [0.5, 0.5, 3.0], [9.5e4, 8.95e4, 5.0e4], p_int, params)
    g, cp = params.g, params.Cpd
    f_liq = (T_cold - params.T_min) / (params.T_max - params.T_min)
    ice = (1.0 - f_liq) * (q[2, 0] - q_new[2, 0]) * 6.9e4 / g
    melted_marginal = cp * 0.01 * 1.0e3 / (g * params.Lf)
    assert ice > melted_marginal
    assert T_new[1, 0] == pytest.approx(params.T_freeze, abs=1e-9)
    assert 290.0 - T_new[0, 0] == pytest.approx(params.Lf * g * (ice - melted_marginal) / (cp * 1.0e4),
                                                rel=1e-9)


def test_huang_condensation_leaves_air_at_saturation():
    condensation = HuangCondensation()
    state = moist_state([condensation])
    state['specific_humidity'].values[:] *= 3.0
    _, new = condensation(state, timedelta(minutes=10))
    from climt._core.saturation import huang_q_sat
    q_sat = huang_q_sat(new['air_temperature'].values, state['air_pressure'].values, SimCloud().params)
    relative_humidity = new['specific_humidity'].values / q_sat
    assert relative_humidity.max() < 1.01     # one Newton step: close to, not exactly, saturation


def test_surface_specific_humidity_is_saturation():
    component = SurfaceSpecificHumidity()
    state = get_default_state([component], grid_state=get_grid(nx=2, ny=2))
    state['surface_temperature'].values[:] = 300.0
    state['surface_air_pressure'].values[:] = 1e5
    q = component(state)['surface_specific_humidity'].values
    # e_s(27 C) is about 3.57 kPa, so q_sat = 0.622 e / (p - 0.378 e) is about 0.0225
    np.testing.assert_allclose(q, 0.0225, rtol=0.02)


def test_omega_is_zero_for_air_at_rest():
    component = LagrangianPressureTendency(ny=6, nx=8)
    state = get_default_state([component], grid_state=get_grid(nx=8, ny=6, nz=10))
    omega = component(state)['lagrangian_tendency_of_air_pressure'].values
    np.testing.assert_allclose(omega, 0.0, atol=1e-12)


def test_diagnostic_as_tendency_wraps_without_tendencies():
    wrapped = DiagnosticAsTendency(SimCloud())
    state = moist_state([wrapped])
    tendencies, diagnostics = wrapped(state)
    assert set(tendencies) == set()
    assert 'cloud_area_fraction_in_atmosphere_layer' in diagnostics


RRTMG_SCRIPT = textwrap.dedent("""
    import sys
    import numpy as np
    np.random.seed(12345)              # McICA's permutation seeds come from np.random
    from climt import RRTMGLongwave, RRTMGShortwave, SimCloud, get_default_state, get_grid
    lw = RRTMGLongwave(mcica=True, random_number_generator='kissvec')
    sw = RRTMGShortwave(mcica=True, random_number_generator='kissvec')
    clouds = SimCloud(use_omega=False)
    state = get_default_state([lw, sw, clouds], grid_state=get_grid(nx=16, ny=8, nz=28))
    rng = np.random.default_rng(3)
    state['air_temperature'].values[:] += rng.normal(0, 4, state['air_temperature'].shape)
    state['specific_humidity'].values[:] = (0.015 * np.exp(-np.arange(28) / 5.0)[:, None, None]
                                            * rng.uniform(0.7, 1.2, state['specific_humidity'].shape))
    state['solar_zenith_angle'].values[:] = rng.uniform(0, 1.4, state['solar_zenith_angle'].shape)
    state.update(clouds(state))
    out = {}
    for name, component in (('lw', lw), ('sw', sw)):
        tendencies, diagnostics = component(state)
        out[name + '_tendency'] = np.asarray(tendencies['air_temperature'].values)
        for key, value in diagnostics.items():
            out[name + '_' + key] = np.asarray(value.values)
    np.savez(sys.argv[1], **out)
""")


def test_rrtmg_identical_on_any_number_of_threads(tmp_path):
    """RRTMG's column loop runs under OpenMP: each column is independent, so the
    output must be bit-for-bit the same on 1 thread and on several."""
    if not climt.has_fortran_extensions():
        pytest.skip("needs climt-fortran")
    script = tmp_path / "rrtmg_run.py"
    script.write_text(RRTMG_SCRIPT)
    results = {}
    for threads in (1, 4):
        output = tmp_path / f"out_{threads}.npz"
        # run the subprocess on the climt under test, not whatever copy is installed
        climt_root = os.path.dirname(os.path.dirname(climt.__file__))
        pythonpath = os.pathsep.join(filter(None, [climt_root, os.environ.get('PYTHONPATH')]))
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), PYTHONPATH=pythonpath)
        subprocess.run([sys.executable, str(script), str(output)], env=env, check=True)
        results[threads] = np.load(output)
    for key in results[1].files:
        np.testing.assert_array_equal(results[1][key], results[4][key], err_msg=key)


# ---- checks of the two points fixed or confirmed on import (2026-12-12) -----

def romps_lcl_reference(T, rh, q):
    """Romps (2017) LCL with Romps's own constants and c_pm = (1-q) c_pa + q c_pv."""
    from scipy.special import lambertw
    ttrip, E0v, rgasa, rgasv = 273.16, 2.3740e6, 287.04, 461.0
    cva, cvv, cvl = 719.0, 1418.0, 4119.0
    cpa, cpv = cva + rgasa, cvv + rgasv
    rgasm = (1 - q) * rgasa + q * rgasv
    cpm = (1 - q) * cpa + q * cpv
    a = cpm / rgasm + (cvl - cpv) / rgasv
    b = -(E0v - (cvv - cvl) * ttrip) / (rgasv * T)
    c = b / a
    tlcl = c * np.real(lambertw(rh ** (1 / a) * c * np.exp(c), k=-1)) ** -1 * T
    return tlcl, cpm * (T - tlcl) / 9.81


@pytest.mark.parametrize('T, rh', [(300.0, 0.8), (295.0, 0.6), (285.0, 0.9), (303.0, 0.5)])
def test_romps_lcl_matches_romps_formula(T, rh):
    from climt._components.simcloud.component import _romps_lcl
    q = 0.015 * rh
    P = SimCloud().params._replace(Rd=287.04, Rv=461.0, Cpd=1006.04, g=9.81, c_pv=1879.0)
    tlcl, zlcl, _ = _romps_lcl(T, rh, q, 1e5, P)
    tlcl_ref, zlcl_ref = romps_lcl_reference(T, rh, q)
    np.testing.assert_allclose(tlcl, tlcl_ref, rtol=1e-10)
    np.testing.assert_allclose(zlcl, zlcl_ref, rtol=1e-8)


def test_romps_lcl_is_at_the_surface_for_saturated_air():
    from climt._components.simcloud.component import _romps_lcl
    _, zlcl, _ = _romps_lcl(295.0, 1.0, 0.017, 1e5, SimCloud().params)
    assert abs(zlcl) < 1.0


def test_park_shin_gamma_is_theta_gradient_increasing_with_temperature():
    """Park & Shin (2019, Eq. 4) need d(theta)/dz along a moist adiabat, which
    increases with T: about 3.6, 4.8, 5.8 K/km at 700 hPa and 270, 280, 290 K.
    The moist lapse rate of T would instead fall from about 6.2 to 3.9 K/km."""
    from climt._components.simcloud.component import _gamma_moist
    P = SimCloud().params
    gammas = np.array([_gamma_moist(T, 7e4, P) for T in (270.0, 280.0, 290.0)]) * 1000.0
    assert np.all(np.diff(gammas) > 0)
    np.testing.assert_allclose(gammas, [3.6, 4.8, 5.8], atol=0.25)


def test_omega_at_mid_levels_for_a_divergent_flow():
    """u = A sin(lon), v = 0 and horizontally uniform p: the divergence is
    A cos(lon) / (a cos(lat)) at every height, so omega(p) = -(p - p_top) times
    that, evaluated at the layer mid-point (the mean of its two interfaces).
    The centred difference in longitude carries a sin(dlon)/dlon factor."""
    ny, nx, nz = 6, 16, 10
    component = LagrangianPressureTendency(ny=ny, nx=nx)
    state = get_default_state([component], grid_state=get_grid(nx=nx, ny=ny, nz=nz))
    p_int = state['air_pressure_on_interface_levels'].values
    p_int[:] = p_int[:, :1, :1]
    p = state['air_pressure'].values
    p[:] = p[:, :1, :1]
    lon = np.deg2rad(state['longitude'].values)
    lat = np.deg2rad(state['latitude'].values)
    A = 10.0
    state['eastward_wind'].values[:] = A * np.sin(lon)[None]
    state['northward_wind'].values[:] = 0.0
    omega = component(state)['lagrangian_tendency_of_air_pressure'].values

    dlon = lon[0, 1] - lon[0, 0]
    radius = component._radius
    divergence = A * np.cos(lon) * np.sin(dlon) / dlon / (radius * np.cos(lat))
    p_mid = 0.5 * (p_int[:-1] + p_int[1:]) - p_int[-1]
    np.testing.assert_allclose(omega, -p_mid * divergence[None], rtol=1e-10, atol=1e-14)


def test_omega_meridional_divergence_and_pressure_advection_on_gaussian_grid():
    """Analytic divergent meridional flow v = A * sin(2 * lat), u = 0 on a non-uniform
    Gaussian latitude grid (ny=32, nx=16) plus meridional p(lat) gradient.
    Uniform-dlat finite differences fail near the poles; np.gradient(..., lat[:, 0], axis=1)
    matches the analytic divergence and v * dp/dy to high accuracy."""
    ny, nx, nz = 32, 16, 10
    component = LagrangianPressureTendency(ny=ny, nx=nx)
    state = get_default_state([component], grid_state=get_grid(nx=nx, ny=ny, nz=nz))
    p_int = state['air_pressure_on_interface_levels'].values
    p_int[:] = p_int[:, :1, :1]
    p = state['air_pressure'].values
    p[:] = p[:, :1, :1]
    lat = np.deg2rad(state['latitude'].values)
    radius = component._radius
    p_mid = 0.5 * (p_int[:-1] + p_int[1:]) - p_int[-1]

    # Case 1 (uniform p): v = 10 * sin(2 * lat), u = 0
    A = 10.0
    state['eastward_wind'].values[:] = 0.0
    state['northward_wind'].values[:] = A * np.sin(2.0 * lat)[None]
    omega_div = component(state)['lagrangian_tendency_of_air_pressure'].values
    div_analytic = (A / (radius * np.cos(lat))) * (
        2.0 * np.cos(2.0 * lat) * np.cos(lat) - np.sin(2.0 * lat) * np.sin(lat)
    )
    # atol=3e-3 accommodates the O(dlat^2) finite-difference residual where div_analytic
    # crosses zero near +/-35.3 deg (peak omega ~ 0.6 Pa/s).
    np.testing.assert_allclose(
        omega_div[:, 1:-1, :],
        (-p_mid * div_analytic[None])[:, 1:-1, :],
        rtol=2e-2,
        atol=3e-3,
    )

    # Case 2 (v = 10, p = p0 * (1 + 0.01 * sin(lat)), uniform dp)
    v_const = 10.0
    state['northward_wind'].values[:] = v_const
    p0 = p[:, :1, :1].copy()
    omega_flat = component(state)['lagrangian_tendency_of_air_pressure'].values.copy()
    state['air_pressure'].values[:] = p0 * (1.0 + 0.01 * np.sin(lat))[None]
    omega_pgrad = component(state)['lagrangian_tendency_of_air_pressure'].values
    v_dpdy_analytic = v_const * p0 * 0.01 * np.cos(lat)[None] / radius
    np.testing.assert_allclose(
        (omega_pgrad - omega_flat)[:, 1:-1, :],
        v_dpdy_analytic[:, 1:-1, :],
        rtol=2e-2,
        atol=1e-14,
    )
    div_const_v = -v_const * np.tan(lat)[None] / radius
    np.testing.assert_allclose(
        omega_pgrad[:, 1:-1, :],
        (-p_mid * div_const_v + v_dpdy_analytic)[:, 1:-1, :],
        rtol=2e-2,
        atol=1e-14,
    )


def test_omega_meridional_derivatives_on_strongly_nonuniform_latitude_grid():
    """On a strongly non-uniform latitude grid (equal-area sin(lat) spacing, where
    polar dlat is >2x equatorial dlat), np.gradient(..., lat[:, 0], axis=1) matches
    analytic divergence and v * dp/dy where constant dlat would have >50% error."""
    ny, nx, nz = 64, 8, 10
    component = LagrangianPressureTendency(ny=ny, nx=nx)
    state = get_default_state([component], grid_state=get_grid(nx=nx, ny=ny, nz=nz))
    lat_1d_deg = np.rad2deg(np.arcsin(np.linspace(-0.95, 0.95, ny)))
    state['latitude'].values[:] = lat_1d_deg[:, None]
    p_int = state['air_pressure_on_interface_levels'].values
    p_int[:] = p_int[:, :1, :1]
    p = state['air_pressure'].values
    p[:] = p[:, :1, :1]
    lat = np.deg2rad(state['latitude'].values)
    radius = component._radius
    p_mid = 0.5 * (p_int[:-1] + p_int[1:]) - p_int[-1]

    A = 10.0
    state['eastward_wind'].values[:] = 0.0
    state['northward_wind'].values[:] = A * np.sin(2.0 * lat)[None]
    omega_div = component(state)['lagrangian_tendency_of_air_pressure'].values
    div_analytic = (A / (radius * np.cos(lat))) * (
        2.0 * np.cos(2.0 * lat) * np.cos(lat) - np.sin(2.0 * lat) * np.sin(lat)
    )
    np.testing.assert_allclose(
        omega_div[:, 1:-1, :],
        (-p_mid * div_analytic[None])[:, 1:-1, :],
        rtol=2e-2,
        atol=3e-3,
    )

    p0 = p[:, :1, :1].copy()
    omega_flat = omega_div.copy()
    state['air_pressure'].values[:] = p0 * (1.0 + 0.01 * np.sin(lat))[None]
    omega_pgrad = component(state)['lagrangian_tendency_of_air_pressure'].values
    v_dpdy_analytic = A * np.sin(2.0 * lat)[None] * p0 * 0.01 * np.cos(lat)[None] / radius
    np.testing.assert_allclose(
        (omega_pgrad - omega_flat)[:, 1:-1, :],
        v_dpdy_analytic[:, 1:-1, :],
        rtol=2e-2,
        atol=1e-4,
    )


def test_omega_handles_single_latitude_grid():
    """ny == 1 (zonal slice) and nx == 1 do not crash np.gradient and yield finite omega."""
    for ny, nx in ((1, 8), (6, 1), (1, 1)):
        component = LagrangianPressureTendency(ny=ny, nx=nx)
        state = get_default_state([component], grid_state=get_grid(nx=nx, ny=ny, nz=10))
        state['eastward_wind'].values[:] = 5.0
        state['northward_wind'].values[:] = 3.0
        omega = component(state)['lagrangian_tendency_of_air_pressure'].values
        assert omega.shape == (10, ny, nx)
        assert np.all(np.isfinite(omega))


def _hand_huang_qsat(T, p, P):
    tc = np.maximum(T - 273.15, -100.0)
    f_liq = np.clip((T - P.T_min) / (P.T_max - P.T_min), 0.0, 1.0)
    es_w = np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57
    es_i = np.exp(43.4942 - 6545.8 / (tc + 278.0)) / (tc + 868.0) ** 2.0
    es = f_liq * es_w + (1.0 - f_liq) * es_i
    return P.epsilon * es / np.maximum(p - (1.0 - P.epsilon) * es, 1.0)


def _hand_park_elf_low_cld(T0, p0, q0, ps, T700, p700, P):
    from scipy.special import lambertw

    rh0 = np.clip(q0 / _hand_huang_qsat(T0, p0, P), 0.0, 1.0)
    rm_s = (1.0 - q0) * P.Rd + q0 * P.Rv
    cpm_s = (1.0 - q0) * P.Cpd + q0 * P.c_pv
    a_r = (cpm_s / rm_s) + (P.c_vl - P.c_pv) / P.Rv
    b_r = -(P.E0v - (P.c_vv - P.c_vl) * P.T_trip) / (P.Rv * T0)
    c_r = b_r / a_r
    arg_w = (rh0 + 1e-10) ** (1.0 / a_r) * c_r * np.exp(c_r)
    tlcl = (c_r / np.real(lambertw(arg_w, k=-1))) * T0
    zlcl = cpm_s * (T0 - tlcl) / P.g
    plcl = ps * (tlcl / T0) ** (cpm_s / rm_s)

    def gamma_moist(T, pres):
        tc = max(T - 273.15, -100.0)
        es = np.exp(34.4942 - 4924.99 / (tc + 237.1)) / (tc + 105.0) ** 1.57
        qs = P.epsilon * es / (pres - (1.0 - P.epsilon) * es)
        r = (1.0 + P.L * qs / (P.Rd * T)) / (1.0 + P.L ** 2 * qs / (P.Cpd * P.Rv * T ** 2))
        return (P.g / P.Cpd) * (1.0 - r)

    g_dl = gamma_moist(tlcl, plcl)
    g_700 = gamma_moist(T700, p700)
    lts = T700 * (P.p_ref / p700) ** P.kappa - T0 * (P.p_ref / p0) ** P.kappa
    z700 = -(P.Rd * 0.5 * (T0 + T700) / P.g) * np.log(p700 / ps)
    zinv = np.clip(-lts / g_700 + z700 + 2750.0 * (g_dl / g_700), zlcl, zlcl + 2750.0)
    f_fd = np.clip(q0 / P.qv_surface_lowcloud, 0.15, 1.0)
    elf = f_fd * (1.0 - np.sqrt(zinv * max(zlcl, 0.0)) / 2750.0)
    return float(np.clip(P.park_a * elf + P.park_b, 0.0, 1.0))


def _make_sc_column_state(simcloud, p_mid, p_int, theta_cols, q_cols, omega_cols):
    nz, nx = theta_cols.shape
    state = get_default_state([simcloud], grid_state=get_grid(nx=nx, ny=1, nz=nz))
    p_mid = np.asarray(p_mid, dtype=np.float64)
    p_int = np.asarray(p_int, dtype=np.float64)
    state['surface_air_pressure'].values[:] = 1.0e5
    state['air_pressure'].values[:] = p_mid[:, None, None]
    state['air_pressure_on_interface_levels'].values[:] = p_int[:, None, None]
    T_cols = theta_cols * (p_mid[:, None] / 1.0e5) ** simcloud.params.kappa
    state['air_temperature'].values[:, 0, :] = T_cols
    state['specific_humidity'].values[:, 0, :] = q_cols
    if 'lagrangian_tendency_of_air_pressure' in state:
        state['lagrangian_tendency_of_air_pressure'].values[:, 0, :] = omega_cols
    return state


def test_simcloud_area_type_mask_restricts_sc_to_sea_only():
    """Marine stratocumulus forms only on area_type == 'sea' (not land, land_ice, sea_ice);
    works for both S100 bytes and Unicode arrays."""
    simcloud = SimCloud()
    assert 'area_type' in simcloud.input_properties
    # The 291.5 -> 305 K jump belongs to level 3 (its upper level), which must
    # lie below 800 hPa (p > 8e4 Pa) for Sc to form there.
    p_mid = np.array([97000.0, 91000.0, 86000.0, 81000.0, 70000.0, 50000.0, 30000.0, 15000.0])
    p_int = np.array([100000.0, 94000.0, 88500.0, 83000.0, 75000.0, 60000.0, 40000.0, 22500.0, 10000.0])
    theta_col = np.array([290.0, 290.5, 291.5, 305.0, 307.0, 310.0, 315.0, 325.0])
    theta_cols = np.repeat(theta_col[:, None], 4, axis=1)
    q_col = np.array([0.008, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    q_cols = np.repeat(q_col[:, None], 4, axis=1)
    omega_cols = np.full((8, 4), 0.05)

    state = _make_sc_column_state(simcloud, p_mid, p_int, theta_cols, q_cols, omega_cols)
    assert 'area_type' in state
    labels = ['sea', 'land', 'sea_ice', 'land_ice']
    state['area_type'].values[:] = np.array(labels, dtype='S100')[None, :]
    cf_bytes = simcloud(state)['cloud_area_fraction_in_atmosphere_layer'].values[:, 0, :]

    assert cf_bytes[3, 0] > 0.0
    assert np.all(cf_bytes[:, 1:] == 0.0)

    state_unicode = dict(state)
    state_unicode['area_type'] = type(state['area_type'])(
        np.array([labels], dtype='U10'),
        dims=state['area_type'].dims,
        attrs=state['area_type'].attrs,
    )
    cf_unicode = simcloud(state_unicode)['cloud_area_fraction_in_atmosphere_layer'].values[:, 0, :]
    np.testing.assert_array_equal(cf_unicode, cf_bytes)


def test_simcloud_sc_pressure_floor_is_800hpa_and_populates_kk_and_kb():
    """Matching marine_strat_cloud.F90: premib = 8e4 Pa. Isca stores dthdp(k), the
    jump from level k down to the level below, on the upper level k, and puts Sc
    on kk and on the level below it (Isca's kk + 1 counted from the top), each
    gated by its own dthdp < -0.05 K/hPa, p > 8e4 and omega > 0. In climt's
    bottom-up order the jump between levels j and j + 1 belongs to level j + 1,
    and Sc goes on kk and kk - 1. Inversion at 750 hPa gets no Sc. Level 0 has
    no surface jump (no 2 m temperature), so it never gets Sc, and nothing wraps
    to TOA."""
    simcloud = SimCloud()
    assert 'area_type' in simcloud.input_properties
    p_mid = np.array([97000.0, 91000.0, 86000.0, 81000.0, 75000.0, 70000.0, 50000.0, 20000.0])
    p_int = np.array([100000.0, 94000.0, 88500.0, 83500.0, 78000.0, 72500.0, 60000.0, 35000.0, 10000.0])

    # Column A: sharpest inversion at k=4 (750 hPa < 800 hPa) -> Sc == 0 everywhere
    theta_A = np.array([290.0, 290.5, 291.0, 291.5, 292.0, 308.0, 311.0, 315.0])
    # Column B: sharpest jump between k=2 and k=3 -> kk=3 (810 hPa), kb=2 (860 hPa), omega > 0
    theta_B = np.array([290.0, 290.5, 295.0, 305.0, 306.0, 308.0, 311.0, 315.0])
    # Column C: sharpest jump between k=0 and k=1 -> kk=1 has low_cld; kb=0 has no
    # surface jump so gets none, and TOA (k=-1) is 0
    theta_C = np.array([290.0, 302.0, 303.0, 304.0, 306.0, 308.0, 311.0, 315.0])
    # Column D: identical to B, but omega <= 0 at kb (k=2) while omega > 0 at kk (k=3)
    theta_D = theta_B.copy()
    # Column E: jumps owned by k=3 (kk, sharpest), k=2 (kb) and k=1, with omega[kk] <= 0
    # and omega[kb] > 0 -> verifies kk is found BEFORE the omega gate, so only k=2
    # gets Sc (not k=1, although its jump also passes the threshold)
    theta_E = np.array([290.0, 294.2, 298.7, 308.7, 309.0, 308.0, 311.0, 315.0])

    theta_cols = np.column_stack([theta_A, theta_B, theta_C, theta_D, theta_E])
    q_cols = np.zeros((8, 5))
    q_cols[0, :] = 0.008
    omega_cols = np.full((8, 5), 0.05)
    omega_cols[2, 3] = -0.05  # Column D: omega <= 0 at kb
    omega_cols[3, 4] = -0.05  # Column E: omega <= 0 at kk

    state = _make_sc_column_state(simcloud, p_mid, p_int, theta_cols, q_cols, omega_cols)
    state['area_type'].values[:] = np.array(['sea'] * 5, dtype='S100')[None, :]
    cf = simcloud(state)['cloud_area_fraction_in_atmosphere_layer'].values[:, 0, :]

    T0 = 290.0 * (p_mid[0] / 1.0e5) ** simcloud.params.kappa
    T700 = 308.0 * (p_mid[5] / 1.0e5) ** simcloud.params.kappa
    expected_low_cld = _hand_park_elf_low_cld(
        T0, p_mid[0], 0.008, 1.0e5, T700, p_mid[5], simcloud.params
    )
    assert expected_low_cld > 0.1

    # Column A: 750 hPa inversion gets no Sc
    np.testing.assert_array_equal(cf[:, 0], 0.0)
    # Column B: both kk=3 and kb=2 match Park ELF low_cld; others 0
    np.testing.assert_allclose(cf[[2, 3], 1], expected_low_cld, rtol=1e-12)
    np.testing.assert_array_equal(np.delete(cf[:, 1], [2, 3]), 0.0)
    # Column C: kk=1 has low_cld; kb=0, TOA (k=-1) and all others 0
    np.testing.assert_allclose(cf[1, 2], expected_low_cld, rtol=1e-12)
    np.testing.assert_array_equal(np.delete(cf[:, 2], [1]), 0.0)
    # Column D: kk=3 gets Sc, kb=2 gets 0 because omega <= 0 there
    np.testing.assert_allclose(cf[3, 3], expected_low_cld, rtol=1e-12)
    assert cf[2, 3] == 0.0
    # Column E: kk=3 picked before omega gate -> kk=3 gets 0, kb=2 gets Sc, k=1 stays 0
    assert cf[3, 4] == 0.0
    np.testing.assert_allclose(cf[2, 4], expected_low_cld, rtol=1e-12)
    assert cf[1, 4] == 0.0


def test_simcloud_outputs_in_cloud_water_paths_and_zero_when_clear():
    """SimCloud hands RRTMG in-cloud LWP/IWP (in_cloud_q * f_liq * dp / g), not cf * in_cloud_q,
    and 0 where cf == 0."""
    simcloud = SimCloud(use_omega=False, do_add_stratocumulus=False)
    P = simcloud.params
    p_mid = np.array([90000.0, 70000.0, 45000.0, 25000.0])
    p_int = np.array([100000.0, 80000.0, 57500.0, 35000.0, 15000.0])
    T_col = np.array([285.0, 275.0, 250.0, 215.0])  # warm, clear, mixed, cold ice

    state = get_default_state([simcloud], grid_state=get_grid(nx=1, ny=1, nz=4))
    state['surface_air_pressure'].values[:] = 1.0e5
    state['air_pressure'].values[:] = p_mid[:, None, None]
    state['air_pressure_on_interface_levels'].values[:] = p_int[:, None, None]
    state['air_temperature'].values[:] = T_col[:, None, None]

    exp_arg = np.clip(1.0 - (1.0e5 / p_mid) ** P.linear_power, -50.0, 1.0)
    coeff_a = P.linear_a_top + (P.linear_a_surf - P.linear_a_top) * np.exp(exp_arg)
    q_sat = _hand_huang_qsat(T_col, p_mid, P)
    rh_target = 1.0 - 0.15 / coeff_a
    q_col = q_sat * rh_target
    q_col[1] = 1e-6  # layer 1 is clear (cf == 0)
    state['specific_humidity'].values[:] = q_col[:, None, None]

    diags = simcloud(state)
    cf = diags['cloud_area_fraction_in_atmosphere_layer'].values[:, 0, 0]
    lwp = diags['mass_content_of_cloud_liquid_water_in_atmosphere_layer'].values[:, 0, 0]
    iwp = diags['mass_content_of_cloud_ice_in_atmosphere_layer'].values[:, 0, 0]

    assert np.all((cf[[0, 2, 3]] > 0.1) & (cf[[0, 2, 3]] < 0.9))
    assert cf[1] == 0.0

    in_cloud_q = np.clip((P.qcl_val / 1000.0) * (T_col - 220.0) / 60.0, 3e-7, P.qcl_val / 1000.0)
    f_liq = np.clip((T_col - 233.15) / 35.0, 0.0, 1.0)
    dp = np.abs(np.diff(p_int))
    expected_lwp = np.where(cf > 0.0, in_cloud_q * f_liq * dp / P.g, 0.0)
    expected_iwp = np.where(cf > 0.0, in_cloud_q * (1.0 - f_liq) * dp / P.g, 0.0)

    np.testing.assert_allclose(lwp, expected_lwp, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(iwp, expected_iwp, rtol=1e-12, atol=0.0)
    assert lwp[1] == 0.0 and iwp[1] == 0.0


def test_simcloud_numpy_fallback_matches_numba_path(monkeypatch):
    import climt._components.simcloud.component as sc_mod

    simcloud = SimCloud()
    state = moist_state([simcloud], nx=4, ny=2, nz=10)
    state['area_type'].values[:, :2] = b'land'
    diags_fast = simcloud(state)

    monkeypatch.setattr(sc_mod, 'HAS_NUMBA', False)
    diags_slow = simcloud(state)

    for key in simcloud.diagnostic_properties:
        np.testing.assert_allclose(diags_slow[key].values, diags_fast[key].values, rtol=0, atol=1e-12)


@pytest.mark.parametrize("mcica", [False, True])
def test_rrtmg_cre_scales_linearly_with_cloud_fraction_at_fixed_in_cloud_lwp(mcica):
    """Anti-goal check: at fixed in-cloud LWP, a single cloud layer's LW and SW CRE
    scale ~linearly with cf (ratio CRE(0.5)/CRE(1.0) close to 0.5, not 0.25).
    RRTMG SW non-McICA (rrtmg_sw_rad.nomcica.f90) forbids partial cloud fraction
    ('STOP PARTIAL CLOUD NOT ALLOWED'), so SW CRE scaling is tested with mcica=True."""
    if not climt.has_fortran_extensions():
        pytest.skip("needs climt-fortran")
    from climt import RRTMGLongwave, RRTMGShortwave

    lw = RRTMGLongwave(mcica=mcica, random_number_generator='kissvec')
    components = [lw]
    sw = RRTMGShortwave(mcica=True, random_number_generator='kissvec') if mcica else None
    if sw is not None:
        components.append(sw)

    state = get_default_state(components, grid_state=get_grid(nx=1, ny=1, nz=28))
    p = state['air_pressure'].values
    ps = state['surface_air_pressure'].values
    state['surface_temperature'].values[:] = 300.0
    state['air_temperature'].values[:] = np.maximum(200.0, 300.0 * (p / ps[None, ...]) ** 0.19)
    if 'solar_zenith_angle' in state:
        state['solar_zenith_angle'].values[:] = 0.0

    k_cloud = int(np.argmin(np.abs(p[:, 0, 0] - 8.0e4)))
    state['mass_content_of_cloud_liquid_water_in_atmosphere_layer'].values[:] = 0.0
    state['mass_content_of_cloud_ice_in_atmosphere_layer'].values[:] = 0.0
    state['mass_content_of_cloud_liquid_water_in_atmosphere_layer'].values[k_cloud, :, :] = 0.08
    state['cloud_water_droplet_radius'].values[:] = 14.0

    n_samples = 8 if mcica else 1
    cre_lw = {}
    cre_sw = {}
    for cf_val in (0.5, 1.0):
        state['cloud_area_fraction_in_atmosphere_layer'].values[:] = 0.0
        state['cloud_area_fraction_in_atmosphere_layer'].values[k_cloud, :, :] = cf_val
        lw_vals = []
        sw_vals = []
        for seed in range(n_samples):
            np.random.seed(100 + seed)
            _, lw_diag = lw(state)
            lw_up_clr = lw_diag['upwelling_longwave_flux_in_air_assuming_clear_sky'].values[-1, 0, 0]
            lw_up_all = lw_diag['upwelling_longwave_flux_in_air'].values[-1, 0, 0]
            lw_vals.append(lw_up_clr - lw_up_all)
            if sw is not None:
                np.random.seed(100 + seed)
                _, sw_diag = sw(state)
                sw_up_clr = sw_diag['upwelling_shortwave_flux_in_air_assuming_clear_sky'].values[-1, 0, 0]
                sw_up_all = sw_diag['upwelling_shortwave_flux_in_air'].values[-1, 0, 0]
                sw_vals.append(sw_up_clr - sw_up_all)
        cre_lw[cf_val] = float(np.mean(lw_vals))
        if sw is not None:
            cre_sw[cf_val] = float(np.mean(sw_vals))

    assert cre_lw[1.0] > 5.0
    assert 0.42 < cre_lw[0.5] / cre_lw[1.0] < 0.58
    if sw is not None:
        assert abs(cre_sw[1.0]) > 50.0
        assert 0.42 < cre_sw[0.5] / cre_sw[1.0] < 0.58


def test_simcloud_condensation_is_removed_and_huang_remains():
    assert not hasattr(climt, "SimCloudCondensation")
    assert hasattr(climt, "HuangCondensation")


def test_emanuel_autoconversion_docstring_refers_to_cloud_water_not_vapour():
    doc = climt.EmanuelConvection.__init__.__doc__
    section = doc.split("autoconversion_water_content_threshold")[1].split("entrainment_mixing_coefficient")[0]
    assert "vapour" not in section.lower() and "vapor" not in section.lower()
    assert "cloud water" in section.lower() or "condensate" in section.lower()


def test_max_random_total_cover_and_tau_filter():
    """Maximum-random overlap total cloud cover:
    - all-clear -> 0.0
    - single overcast layer -> 1.0
    - two adjacent cloudy layers (0.4, 0.7) -> max = 0.7
    - two layers separated by a clear layer (0.4, 0.0, 0.7) -> 1 - (1 - 0.4)*(1 - 0.7) = 0.82
    - optical-depth threshold filter zeroes layers with tau <= 0.3."""
    from climt._components.simcloud.component import compute_max_random_total_cover

    # Shape (nlev, ncol): 4 test columns
    cf = np.array([
        [0.0, 0.0, 0.4, 0.4],
        [0.0, 1.0, 0.7, 0.0],
        [0.0, 0.0, 0.0, 0.7],
    ])
    tot = compute_max_random_total_cover(cf)
    np.testing.assert_allclose(tot, [0.0, 1.0, 0.7, 0.82], rtol=1e-12, atol=1e-12)

    # Also test 3D (nlev, ny, nx) and optical-depth threshold tau > 0.3
    cf3 = cf.reshape(3, 2, 2)
    tau3 = np.array([
        [0.5, 0.5, 0.2, 0.5],  # col 2 level 0 (0.4) has tau=0.2 <= 0.3 -> zeroed
        [0.5, 0.2, 0.5, 0.0],  # col 1 level 1 (1.0) has tau=0.2 <= 0.3 -> zeroed
        [0.5, 0.5, 0.5, 0.3],  # col 3 level 2 (0.7) has tau=0.3 <= 0.3 -> zeroed
    ]).reshape(3, 2, 2)
    tot_filt = compute_max_random_total_cover(cf3, optical_depth=tau3, tau_threshold=0.3)
    np.testing.assert_allclose(
        tot_filt.ravel(), [0.0, 0.0, 0.7, 0.4], rtol=1e-12, atol=1e-12
    )
