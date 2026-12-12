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
    for gate in (omega, None):
        reference = simcloud_core(p, p_int, T, q, ps, simcloud.params, omega=gate)
        kernel = simcloud_kernel(p, T, q, ps, omega, gate is not None, simcloud.params)
        for name, fast in zip(('cloud_fraction', 'qcl', 'qci'), kernel[:3]):
            np.testing.assert_allclose(fast, reference[name], rtol=0, atol=1e-12)
    assert reference['cloud_fraction'].max() > 0


def test_cloud_fraction_in_range_and_none_above_100hpa():
    simcloud = SimCloud()
    state = moist_state([simcloud])
    cloud = simcloud(state)['cloud_area_fraction_in_atmosphere_layer'].values
    assert cloud.min() >= 0 and cloud.max() <= 1
    assert np.all(cloud[state['air_pressure'].values < 10000.0] == 0)


def test_use_omega_false_needs_no_omega():
    simcloud = SimCloud(use_omega=False)
    assert 'lagrangian_tendency_of_air_pressure' not in simcloud.input_properties
    state = moist_state([simcloud])
    assert 'lagrangian_tendency_of_air_pressure' not in state
    simcloud(state)


def test_huang_condensation_conserves_water_and_energy():
    condensation = HuangCondensation()
    state = moist_state([condensation])
    state['specific_humidity'].values[:] *= 3.0          # well above saturation
    diagnostics, new = condensation(state, timedelta(minutes=10))

    dp = -np.diff(state['air_pressure_on_interface_levels'].values, axis=0)
    g = condensation._params.g
    water_lost = np.sum((state['specific_humidity'].values - new['specific_humidity'].values) * dp / g, axis=0)
    precipitation = diagnostics['precipitation_amount'].values
    assert precipitation.max() > 0
    np.testing.assert_allclose(precipitation, water_lost, rtol=1e-10, atol=1e-12)

    # warming = latent heat released / cp, with fusion added for the ice share
    params = condensation._params
    T = state['air_temperature'].values
    ice_share = 1.0 - np.clip((T - params.T_min) / (params.T_max - params.T_min), 0.0, 1.0)
    latent_heat = params.Lv + ice_share * params.Lf
    condensed = state['specific_humidity'].values - new['specific_humidity'].values
    np.testing.assert_allclose(new['air_temperature'].values - T, latent_heat * condensed / params.Cpd,
                               rtol=1e-10, atol=1e-12)


def test_huang_condensation_leaves_air_at_saturation():
    condensation = HuangCondensation()
    state = moist_state([condensation])
    state['specific_humidity'].values[:] *= 3.0
    _, new = condensation(state, timedelta(minutes=10))
    from climt._components.simcloud import huang_q_sat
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
    state['zenith_angle'].values[:] = rng.uniform(0, 1.4, state['zenith_angle'].shape)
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
