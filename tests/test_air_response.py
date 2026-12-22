"""The boundary layer's reported response R to a surface flux (external mode).

R = gamma g dt / dp0 with gamma = (M^-1)_00 of the matrix that applied the
flux, so a flux change dH (dE) moves the lowest-layer temperature (humidity)
by R dH / c_p (R dE).
"""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from climt._components.simple_boundary_layer.component import _diffuse_profile

NAME = 'air_response_resistance_to_surface_flux'
DT = timedelta(seconds=1200)

CASES = {
    'simple': climt.SimpleBoundaryLayer,
    'stable': climt.StableBoundaryLayer,
}


def _state(component, nz=20):
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=None, ny=None, nz=nz)
    )
    np.asarray(state['air_temperature'])[:] = 280.0
    np.asarray(state['eastward_wind'])[:] = 6.0
    np.asarray(state['surface_temperature'])[:] = 290.0
    np.asarray(state['surface_upward_sensible_heat_flux'])[:] = 30.0
    np.asarray(state['surface_upward_latent_heat_flux'])[:] = 80.0
    return state


def _scalar(x):
    return float(np.asarray(x).ravel()[0])


def test_gamma_is_the_inverse_corner():
    rng = np.random.default_rng(0)
    n = 8
    p_int = np.linspace(1e5, 2e4, n + 1)
    p = 0.5 * (p_int[1:] + p_int[:-1])
    rho = rng.uniform(0.5, 1.2, n - 1)
    g, dt = 9.8, 1200.0

    def gamma(diff):
        return _diffuse_profile(np.zeros(n), p, p_int, rho, diff, dt, g, 0.0, 1.0)[0]

    diff = rng.uniform(0.1, 20.0, n - 1)
    dp = p_int[:-1] - p_int[1:]
    M = np.zeros((n, n))
    for i in range(n):
        if i:
            M[i, i - 1] = -(g * g * rho[i - 1] ** 2 * diff[i - 1] * dt
                            / (p[i - 1] - p[i]) / dp[i])
        if i != n - 1:
            M[i, i + 1] = -(g * g * rho[i] ** 2 * diff[i] * dt
                            / (p[i] - p[i + 1]) / dp[i])
        M[i, i] = 1.0 - M[i].sum()
    g0 = gamma(diff)
    assert np.isclose(g0, np.linalg.inv(M)[0, 0], rtol=1e-12)
    assert 0.0 < g0 <= 1.0
    assert gamma(np.zeros(n - 1)) == 1.0


@pytest.mark.parametrize('kind', CASES)
@pytest.mark.parametrize('diffuse', ['dry_static_energy', 'temperature'])
def test_response_matches_perturbed_solve(kind, diffuse):
    c = CASES[kind](surface_fluxes='external', diffuse=diffuse,
                    report_air_response=True)
    cp = get_constant('heat_capacity_of_dry_air_at_constant_pressure',
                      'J kg^-1 K^-1')
    state = _state(c)
    diag, base = c(state, DT)
    R = _scalar(diag[NAME])
    assert R > 0.0
    dH, dE = 7.0, 11.0
    state['surface_upward_sensible_heat_flux'].values[:] += dH
    state['surface_upward_latent_heat_flux'].values[:] += dE
    _, pert = c(state, DT)
    dT = _scalar(pert['air_temperature'][0]) - _scalar(base['air_temperature'][0])
    dq = (_scalar(pert['specific_humidity'][0])
          - _scalar(base['specific_humidity'][0]))
    # q is moved by R dE / L_v in specific-humidity units.
    lv = c._params.Lv if kind == 'stable' else c._Lv
    assert np.isclose(dT, R * dH / cp, rtol=1e-12)
    assert np.isclose(dq, R * dE / lv, rtol=1e-12)


@pytest.mark.parametrize('kind', CASES)
def test_reporting_changes_nothing_else(kind):
    off = CASES[kind](surface_fluxes='external')
    on = CASES[kind](surface_fluxes='external', report_air_response=True)
    assert NAME not in off.diagnostic_properties
    assert set(on.diagnostic_properties) - set(off.diagnostic_properties) == {NAME}
    assert on.input_properties == off.input_properties
    state = _state(off)
    d0, o0 = off(state, DT)
    d1, o1 = on(state, DT)
    for k in o0:
        np.testing.assert_array_equal(o0[k].values, o1[k].values)
    for k in d0:
        np.testing.assert_array_equal(d0[k].values, d1[k].values)


@pytest.mark.parametrize('kind', CASES)
@pytest.mark.parametrize('mode', ['bulk', None])
def test_report_needs_external_mode(kind, mode):
    with pytest.raises(ValueError, match='external'):
        CASES[kind](surface_fluxes=mode, report_air_response=True)


def test_stable_numba_and_jax_agree():
    jax = pytest.importorskip('jax')
    jax.config.update('jax_enable_x64', True)
    import jax.numpy as jnp

    from tests.jax_cases import PLANETS, planet, planet_column

    for name in PLANETS:
        with planet(name):
            c = climt.StableBoundaryLayer(surface_fluxes='external',
                                          report_air_response=True)
            col = planet_column(name)
            ncol = col['air_temperature'].shape[1]
            raw = {
                k: np.asarray(col[k]) for k in (
                    'air_temperature', 'specific_humidity', 'air_pressure',
                    'air_pressure_on_interface_levels', 'northward_wind',
                    'eastward_wind', 'surface_air_pressure',
                    'surface_temperature', 'surface_specific_humidity')
            }
            raw['surface_roughness_length'] = np.full(ncol, 3.21e-5)
            raw['surface_upward_sensible_heat_flux'] = np.full(ncol, 20.0)
            raw['surface_upward_latent_heat_flux'] = np.full(ncol, 50.0)
            d_np, _ = c.array_call(raw, DT)
            d_jx, _ = c.array_call(
                {k: jnp.asarray(v) for k, v in raw.items()}, DT)
            assert np.all(d_np[NAME] > 0.0)
            np.testing.assert_allclose(
                np.asarray(d_jx[NAME]), d_np[NAME], rtol=1e-10, err_msg=name)
