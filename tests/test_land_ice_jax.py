"""JAX path of the land ice (LandIce, LandIceSurface) against NumPy."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

from climt import LandIce, LandIceSurface
from climt._core.surface_fluxes import (
    LATENT_FLUX_CORRECTION, LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION, SENSIBLE_FLUX_DERIVATIVE)

jax = pytest.importorskip("jax")
import jax.numpy as jnp  # noqa: E402

jax.config.update("jax_enable_x64", True)

DT = timedelta(seconds=1800)
NLEV = 40
FLUXES = ('downwelling_shortwave_flux_in_air', 'upwelling_shortwave_flux_in_air',
          'downwelling_longwave_flux_in_air', 'upwelling_longwave_flux_in_air')
TURBULENT = ('surface_upward_sensible_heat_flux', 'surface_upward_latent_heat_flux')
CASES = ["cold", "melting", "refreezing_guess", "snow_covered"]
# Flux diagnostics are differences of ~250 K temperatures over 0.1 m layers, so they carry
# an absolute round-off of ~1e-11 W m^-2.
ATOL = 1e-9


def assert_close(actual, expected, name):
    np.testing.assert_allclose(np.asarray(actual), np.asarray(expected), rtol=1e-10,
                               atol=ATOL, err_msg=name)


def melt_point():
    return get_constant("freezing_temperature_of_liquid_phase", "degK")


def ice_state(case, implicit=True):
    """Raw LandIce arrays: two land-ice columns of the case and one sea column."""
    tm = melt_point()
    n = 3
    temperature = np.linspace(250.0, 262.0, NLEV)[:, None] * np.ones((1, n))
    sw_down, lw_down, lw_up = 100.0, 200.0, 260.0
    snow = np.zeros(n)
    if case == "melting":
        temperature = np.linspace(255.0, tm, NLEV)[:, None] * np.ones((1, n))
        sw_down, lw_down = 600.0, 300.0
    elif case == "refreezing_guess":
        temperature = np.linspace(255.0, tm, NLEV)[:, None] * np.ones((1, n))
        sw_down, lw_down, lw_up = 0.0, 150.0, 315.0
    elif case == "snow_covered":
        temperature[:, 1] = np.linspace(255.0, tm, NLEV)
        snow = np.array([0.5, 0.004, 0.0])   # cold under deep snow; melt past thin snow
    state = {
        'downwelling_shortwave_flux_in_air': np.full((n, 2), sw_down),
        'upwelling_shortwave_flux_in_air': np.full((n, 2), 0.3 * sw_down),
        'downwelling_longwave_flux_in_air': np.full((n, 2), lw_down),
        'upwelling_longwave_flux_in_air': np.full((n, 2), lw_up),
        'surface_upward_sensible_heat_flux': np.array([5.0, -4.0, 1.0]),
        'surface_upward_latent_heat_flux': np.array([2.0, 3.0, 1.0]),
        'land_ice_thickness': np.full(n, 3.0),
        'surface_snow_thickness': snow,
        'area_type': np.array(['land_ice', 'land', 'sea']),
        'snow_and_ice_temperature': temperature,
        'soil_surface_temperature': np.full(n, 255.0),
        'height_on_ice_interface_levels': np.linspace(0, 1, NLEV)[:, None] * np.ones((1, n)),
    }
    if case == "snow_covered":
        state['downwelling_shortwave_flux_in_air'][1] = 900.0
        state['downwelling_longwave_flux_in_air'][1] = 320.0
    if implicit:
        state[SENSIBLE_FLUX_DERIVATIVE] = np.array([12.0, 8.0, 10.0])
        state[LATENT_FLUX_DERIVATIVE] = np.array([6.0, 9.0, 10.0])
    return state


def jitted(component, state):
    area = state['area_type']
    traced = {k: jnp.asarray(v) for k, v in state.items() if k != 'area_type'}
    return jax.jit(lambda s: component.array_call({**s, 'area_type': area}, DT))(traced)


def assert_same(expected, actual):
    for exp, act in zip(expected, actual):
        assert set(exp) == set(act)
        for name in exp:
            assert isinstance(act[name], jax.Array), name
            assert_close(act[name], exp[name], name)
            assert np.all(np.isfinite(np.asarray(act[name]))), name


@pytest.mark.parametrize("implicit", [True, False])
@pytest.mark.parametrize("case", CASES)
def test_land_ice_jax_matches_numpy(case, implicit):
    component = LandIce(implicit_surface_flux=implicit)
    state = ice_state(case, implicit)
    expected = component.array_call(state, DT)
    if case == "refreezing_guess" and implicit:
        assert expected[1]['snow_and_ice_temperature'][-1, 0] < melt_point() - 0.1
    if case == "melting":
        assert expected[1]['land_ice_thickness'][0] < 3.0
    if case == "snow_covered":
        assert expected[1]['surface_snow_thickness'][1] == 0.0
        assert expected[1]['land_ice_thickness'][1] < 3.0
    assert_same(expected, jitted(component, state))


@pytest.mark.parametrize("case", CASES)
def test_land_ice_jax_gradient_is_finite(case):
    component = LandIce(implicit_surface_flux=True)
    state = ice_state(case)
    area = state.pop('area_type')
    state = {k: jnp.asarray(v) for k, v in state.items()}

    def total(s):
        _, out = component.array_call({**s, 'area_type': area}, DT)
        return jnp.sum(out['surface_temperature']) + jnp.sum(out['land_ice_thickness'])

    gradient = jax.jit(jax.grad(total))(state)
    for name, value in gradient.items():
        assert np.all(np.isfinite(np.asarray(value))), name
    assert np.any(np.asarray(gradient['snow_and_ice_temperature']) != 0.0)


AREA = np.array(['land_ice', 'sea', 'land_ice', 'land', 'land_ice'])


def surface_state(case, surface, area=AREA, seed=1):
    rng = np.random.default_rng(seed)
    n, tm = len(area), melt_point()
    top = {"cold": 250.0, "melting": tm, "refreezing_guess": tm}[case]
    sw, lw_down, lw_up = {"cold": (100.0, 200.0, 250.0), "melting": (700.0, 320.0, 310.0),
                          "refreezing_guess": (0.0, 150.0, 315.0)}[case]
    state = {
        'downwelling_shortwave_flux_in_air': np.full((3, n), sw),
        'upwelling_shortwave_flux_in_air': np.full((3, n), 0.4 * sw),
        'downwelling_longwave_flux_in_air': np.full((3, n), lw_down),
        'upwelling_longwave_flux_in_air': np.full((3, n), lw_up),
        'surface_upward_sensible_heat_flux': rng.uniform(-5, 5, n),
        'surface_upward_latent_heat_flux': rng.uniform(0, 5, n),
        'air_temperature': rng.uniform(245, 272, (2, n)),
        'specific_humidity': rng.uniform(1e-4, 2e-3, (2, n)),
        'northward_wind': rng.uniform(-8, 8, (2, n)),
        'eastward_wind': rng.uniform(-8, 8, (2, n)),
        'air_pressure': rng.uniform(7e4, 9e4, (2, n)),
        'surface_air_pressure': rng.uniform(9e4, 9.5e4, n),
        'surface_drag_coefficient_for_heat_in_air': rng.uniform(1e-3, 3e-3, n),
        'air_response_resistance_to_surface_flux': rng.uniform(1.0, 40.0, n),
        'air_temperature_response_to_surface_flux': rng.uniform(-1, 1, n),
        'specific_humidity_response_to_surface_flux': rng.uniform(-1e-5, 1e-5, n),
        'area_type': area.copy(),
        'surface_temperature': rng.uniform(250, 290, n),
    }
    for name in surface._albedo_names:
        state[name] = rng.uniform(0.1, 0.8, n)
    m = area == 'land_ice'
    column = np.linspace(250.0, top, NLEV)[:, None] * np.ones((1, m.sum()))
    state['land_ice_column_temperature'] = column
    state['land_ice_thickness'] = np.full(m.sum(), surface._thickness)
    state['surface_temperature'][m] = top
    return {k: v for k, v in state.items() if k in surface.input_properties}


def small_surface(**options):
    return LandIceSurface(thickness=4.0, levels=NLEV, **options)


@pytest.mark.parametrize("options", [
    dict(), dict(air_response=True), dict(diagnostics=[]), dict(albedo_names=()),
])
@pytest.mark.parametrize("case", ["cold", "melting", "refreezing_guess"])
def test_land_ice_surface_jax_matches_numpy(case, options):
    surface = small_surface(implicit_fluxes=True, **options)
    state = surface_state(case, surface)
    assert_same(surface.array_call(state, DT), jitted(surface, state))


@pytest.mark.parametrize("implicit", [True, False])
def test_no_land_ice_cells(implicit):
    area = np.array(['sea', 'land', 'sea'])
    if implicit:
        surface = small_surface(implicit_fluxes=True)
        state = surface_state("cold", surface, area=area)
        expected = surface.array_call(state, DT)
        diagnostics, new_state = jitted(surface, state)
        assert_same(expected, (diagnostics, new_state))
        np.testing.assert_array_equal(new_state['surface_temperature'],
                                      state['surface_temperature'])
        assert new_state['land_ice_column_temperature'].shape == (NLEV, 0)
    else:
        component = LandIce()
        state = ice_state("cold", False)
        state['area_type'] = area = np.array(['sea'] * 3)
        diagnostics, new_state = jitted(component, state)
        np.testing.assert_array_equal(new_state['land_ice_thickness'],
                                      state['land_ice_thickness'])
        np.testing.assert_array_equal(new_state['snow_and_ice_temperature'],
                                      state['snow_and_ice_temperature'])


@pytest.mark.parametrize("case", ["cold", "melting", "refreezing_guess"])
def test_reported_flux_is_the_solve_flux(case):
    """The flux is linear in the skin temperature of the solve, about the old one."""
    from climt._components.simcloud.component import huang_q_sat
    surface = small_surface(implicit_fluxes=True)
    state = surface_state(case, surface)
    diagnostics, new_state = jitted(surface, state)
    m = AREA == 'land_ice'
    old = state['land_ice_column_temperature'][-1]
    new = np.asarray(new_state['surface_temperature'])[m]
    # a melting skin is held at the melting point; the others move
    assert np.all((new == old) == (case == "melting"))
    wind = np.hypot(state['northward_wind'][0], state['eastward_wind'][0])[m]
    density = (state['air_pressure'][0] / (get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
               * state['air_temperature'][0]))[m]
    exchange = density * 0.0011 * wind
    cp = get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1')
    latent_heat = get_constant('latent_heat_of_condensation', 'J kg^-1')
    ps, P = state['surface_air_pressure'][m], surface._saturation_params
    q_old = huang_q_sat(old, ps, P)
    slope = (huang_q_sat(old + 0.01, ps, P) - huang_q_sat(old - 0.01, ps, P)) / 0.02
    sensible = exchange * cp * (new - state['air_temperature'][0][m])
    latent = latent_heat * exchange * (q_old + slope * (new - old)
                                       - state['specific_humidity'][0][m])
    total = sum(np.asarray(diagnostics[name])[m] for name in TURBULENT)
    np.testing.assert_allclose(total, sensible + latent, rtol=1e-10)


@pytest.mark.parametrize("case", ["cold", "melting", "refreezing_guess"])
def test_column_heat_budget_closes(case):
    """The heat of the ice changes by the applied surface flux, the flux from the ground and the melt."""
    component = LandIce(implicit_surface_flux=True)
    state = ice_state(case)
    diagnostics, new = jitted(component, state)
    given = sum(sign * state[name][0, 0] for name, sign in zip(FLUXES, (1, -1, 1, -1)))
    given -= sum(state[name][0] for name in TURBULENT)
    applied = given - sum(np.asarray(diagnostics[name])[0] for name in
                          (SENSIBLE_FLUX_CORRECTION, LATENT_FLUX_CORRECTION))
    rho = get_constant("density_of_solid_phase_as_ice", "kg/m^3")
    c = get_constant("heat_capacity_of_solid_phase_as_ice", "J/kg/degK")
    change = np.asarray(new['snow_and_ice_temperature'])[:, 0] - state['snow_and_ice_temperature'][:, 0]
    stored = rho * c * 3.0 / (NLEV - 1) * (change.sum() - 0.5 * (change[0] + change[-1]))
    melted = 3.0 - np.asarray(new['land_ice_thickness'])[0]
    assert (melted > 0) == (case == "melting")
    from_ground = np.asarray(diagnostics['upward_heat_flux_at_ground_level_in_soil'])[0]
    np.testing.assert_allclose(
        stored + melted * rho * get_constant("latent_heat_of_fusion", "J/kg"),
        (applied + from_ground) * DT.total_seconds(), rtol=0, atol=1e-3)


def test_height_check_runs_on_concrete_state():
    component = LandIce(maximum_snow_ice_height=1.0)
    state = ice_state("cold", False)
    state = {k: v if k == 'area_type' else jnp.asarray(v) for k, v in state.items()}
    with pytest.raises(ValueError, match="exceeds maximum"):
        component.array_call(state, DT)


def test_explicit_fluxes_have_no_jax_path():
    surface = small_surface()
    assert not surface.has_jax_kernel
    state = surface_state("cold", surface)
    state = {k: v if k == 'area_type' else jnp.asarray(v) for k, v in state.items()}
    with pytest.raises(NotImplementedError, match="implicit_fluxes=False"):
        surface.array_call(state, DT)
    assert small_surface(implicit_fluxes=True).has_jax_kernel


def test_diagnostics_without_jax_path_are_refused():
    class Drag:
        input_properties = {}
        diagnostic_properties = {'surface_drag_coefficient_for_heat_in_air': {
            'dims': ['*'], 'units': 'dimensionless'}}

    surface = small_surface(implicit_fluxes=True, diagnostics=[Drag()])
    state = surface_state("cold", surface)
    state = {k: v if k == 'area_type' else jnp.asarray(v) for k, v in state.items()}
    with pytest.raises(NotImplementedError, match="diagnostics"):
        surface.array_call(state, DT)


def test_land_ice_surface_compiles():
    from sympl import DataArray

    from climt._core.compile import compile_component
    surface = small_surface(implicit_fluxes=True)
    arrays = surface_state("cold", surface)
    state = {}
    for name, value in arrays.items():
        properties = surface.input_properties[name]
        dims = [d if d != '*' else 'column' for d in properties['dims']]
        state[name] = DataArray(value, dims=dims, attrs={'units': properties['units']})
    compiled = compile_component(surface, state)
    raw = compiled.extract(state)
    traced = {k: jnp.asarray(v) for k, v in raw.items() if k != 'area_type'}
    static = {'area_type': raw['area_type']}
    expected = compiled(raw, timestep=1800.0)
    actual = jax.jit(lambda r: compiled({**r, **static}, timestep=1800.0, xp=jnp))(traced)
    for exp, act in zip(expected, actual):
        assert set(exp) == set(act)
        for name in exp:
            assert_close(act[name], exp[name], name)
