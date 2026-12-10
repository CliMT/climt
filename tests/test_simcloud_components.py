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
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        subprocess.run([sys.executable, str(script), str(output)], env=env, check=True)
        results[threads] = np.load(output)
    for key in results[1].files:
        np.testing.assert_array_equal(results[1][key], results[4][key], err_msg=key)
