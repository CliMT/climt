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
DT_NAME = 'air_temperature_response_to_surface_flux'
DQ_NAME = 'specific_humidity_response_to_surface_flux'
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
    assert DT_NAME not in off.diagnostic_properties
    assert set(on.diagnostic_properties) - set(off.diagnostic_properties) == {NAME, DT_NAME, DQ_NAME}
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


@pytest.mark.parametrize('kind', CASES)
@pytest.mark.parametrize('diffuse', ['dry_static_energy', 'temperature'])
def test_increments_are_what_the_applied_flux_added(kind, diffuse):
    """dT1 = R H / cp and dq1 = R LE / Lv, with the flux the layer applied in this call; and the
    lowest layer minus them is what the same call gives with no surface flux (T1*, q1*)."""
    c = CASES[kind](surface_fluxes='external', diffuse=diffuse, report_air_response=True)
    cp = c._Cp if kind == 'simple' else c._params.Cp
    lv = c._Lv if kind == 'simple' else c._params.Lv
    state = _state(c)
    diag, new = c(state, DT)
    R, dT, dq = _scalar(diag[NAME]), _scalar(diag[DT_NAME]), _scalar(diag[DQ_NAME])
    assert dT == R * 30.0 / cp and dq == R * 80.0 / lv
    assert dT > 0.0 and dq > 0.0
    state['surface_upward_sensible_heat_flux'].values[:] = 0.0
    state['surface_upward_latent_heat_flux'].values[:] = 0.0
    diag0, no_flux = c(state, DT)
    assert _scalar(diag0[DT_NAME]) == 0.0 and _scalar(diag0[DQ_NAME]) == 0.0
    np.testing.assert_allclose(_scalar(new['air_temperature'][0]) - dT,
                               _scalar(no_flux['air_temperature'][0]), rtol=1e-12)
    np.testing.assert_allclose(_scalar(new['specific_humidity'][0]) - dq,
                               _scalar(no_flux['specific_humidity'][0]), rtol=1e-10, atol=1e-18)
