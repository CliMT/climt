"""climt.StableBoundaryLayer: Louis (1979) with a long stable tail.

Stability functions (Louis 1979 eqs. 14, 15, 20, 22, 24) and the component's
surface-flux modes, budgets and behaviour under strong stability.
"""
import numpy as np
import pytest

from climt._components.stable_boundary_layer.stability import (
    interface_c, interior_c, mixing_length, stability_function, surface_c)

B = 9.4


def test_interface_c_takes_the_lower_level_as_z():
    # Eq. 24 maps eq. 18's z0 -> z and z -> z + dz: z is the lower level of
    # the pair, dz the distance to the upper one (Louis 1979, p. 193).
    lower, upper, length = 1000.0, 1500.0, 80.0
    expected = interior_c(length, lower, upper - lower, B, 7.4)
    assert interface_c(length, lower, upper, B, 7.4) == pytest.approx(expected, rel=1e-14)
    midpoint = interior_c(length, 0.5 * (lower + upper), upper - lower, B, 7.4)
    assert abs(expected - midpoint) > 0.1 * expected


# ------------------------------------------------------ stability functions

@pytest.mark.parametrize("long_tail", [True, False])
def test_F_is_one_at_neutral(long_tail):
    assert stability_function(0.0, 1.0, B, long_tail) == pytest.approx(1.0)


@pytest.mark.parametrize("long_tail", [True, False])
def test_F_slope_is_continuous_at_zero(long_tail):
    eps = 1e-6
    c = 0.0   # c * sqrt(|Ri|) -> 0 at neutral, so the unstable slope is -b
    stable = (stability_function(eps, c, B, long_tail) - 1.0) / eps
    unstable = (1.0 - stability_function(-eps, c, B, long_tail)) / eps
    assert stable == pytest.approx(-B, rel=1e-3)
    assert unstable == pytest.approx(-B, rel=1e-3)


def test_louis1979_tail_matches_eq_15():
    assert stability_function(1.0, 1.0, B, False) == pytest.approx(1.0 / (1.0 + 4.7) ** 2)


def _flux_proxy(dtheta, long_tail, z=100.0, U=5.0, theta=250.0, g=9.80665):
    Ri = g * z * dtheta / (theta * U * U)
    return stability_function(Ri, 1.0, B, long_tail) * dtheta


def test_long_tail_flux_grows_with_inversion():
    dtheta = np.linspace(1.0, 80.0, 200)
    long_tail = np.array([_flux_proxy(d, True) for d in dtheta])
    assert np.all(np.diff(long_tail) > 0)
    louis = np.array([_flux_proxy(d, False) for d in dtheta])
    assert np.all(np.diff(louis[dtheta > 1.5]) < 0)


def test_free_convection_limit_keeps_the_flux_finite():
    # F ~ sqrt(|Ri|) for Ri -> -inf, and Ri ~ 1/U^2, so F * U tends to a constant.
    c = surface_c(3.35e-3, 100.0, 0.1, B, 7.4)
    values = []
    for U in (1e-1, 1e-2, 1e-3):
        Ri = -9.80665 * 100.0 * 5.0 / (300.0 * U * U)
        values.append(stability_function(Ri, c, B, True) * U)
    assert values[2] == pytest.approx(values[1], rel=1e-2)
    assert np.isfinite(values[2])


def test_interior_c_uses_corrected_eq_24():
    c = interior_c(80.0, 1000.0, 500.0, B, 7.4)
    assert c == pytest.approx(0.0693, rel=1e-2)


def test_mixing_length_is_blackadar():
    assert mixing_length(1000.0, 0.4, 100.0) == pytest.approx(400.0 / 5.0)
    assert mixing_length(1.0, 0.4, 100.0) == pytest.approx(0.4, rel=1e-2)


# ------------------------------------------------------------ the component

from datetime import timedelta  # noqa: E402

from sympl import get_constant  # noqa: E402

import climt  # noqa: E402
from climt import load_atmospheric_properties, reset_atmospheric_properties  # noqa: E402

DT = timedelta(seconds=1200)


def _constants():
    return (get_constant('gravitational_acceleration', 'm s^-2'),
            get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'),
            climt._core.condensibles.get_condensible_constants().Lv)


def _state(component, nx=None, ny=None, nz=30):
    return climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=nx, ny=ny, nz=nz))


def _dp(state):
    p_int = np.asarray(state['air_pressure_on_interface_levels'])
    p_int = p_int.reshape(p_int.shape[0], -1)
    return p_int[:-1] - p_int[1:]


def _integral(state, name, reference=None):
    """Mass-weighted column integral; layer masses from ``reference`` (the
    input state) when ``state`` is a component's output."""
    g = _constants()[0]
    field = np.asarray(state[name])
    field = field.reshape(field.shape[0], -1)
    return np.sum(field * _dp(reference if reference is not None else state), axis=0) / g


def _scalar(field):
    return float(np.asarray(field).ravel()[0])


def _set(state, air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02):
    np.asarray(state['air_temperature'])[:] = air_T
    np.asarray(state['specific_humidity'])[:] = q
    np.asarray(state['eastward_wind'])[:] = u
    np.asarray(state['northward_wind'])[:] = v
    np.asarray(state['surface_temperature'])[:] = Ts
    np.asarray(state['surface_specific_humidity'])[:] = qs
    return state


@pytest.mark.parametrize("kwargs", [dict(surface_fluxes='flux'),
                                    dict(stable_function='short'),
                                    dict(diffuse='theta'),
                                    dict(gustiness=0.0),
                                    dict(minimum_shear=0.0),
                                    dict(minimum_shear=-1e-3)])
def test_invalid_options_raise(kwargs):
    with pytest.raises(ValueError):
        climt.StableBoundaryLayer(**kwargs)


def test_bulk_mode_diagnoses_surface_fluxes():
    component = climt.StableBoundaryLayer()
    assert 'surface_upward_sensible_heat_flux' in component.diagnostic_properties
    assert 'surface_upward_latent_heat_flux' in component.diagnostic_properties
    assert 'boundary_layer_height' not in component.diagnostic_properties


def test_external_mode_requires_the_flux_inputs():
    component = climt.StableBoundaryLayer(surface_fluxes='external')
    assert 'surface_upward_sensible_heat_flux' in component.input_properties
    assert 'surface_upward_sensible_heat_flux' not in component.diagnostic_properties


def test_bulk_column_budget_closes_against_diagnosed_fluxes():
    _, cp, lv = _constants()
    component = climt.StableBoundaryLayer()
    state = _set(_state(component))
    h0, w0 = cp * _integral(state, 'air_temperature'), _integral(state, 'specific_humidity')
    diagnostics, new = component(state, timestep=DT)
    dt = DT.total_seconds()
    sh = _scalar(diagnostics['surface_upward_sensible_heat_flux'])
    lh = _scalar(diagnostics['surface_upward_latent_heat_flux'])
    assert sh > 0 and lh > 0
    assert cp * _integral(new, 'air_temperature', state)[0] - h0[0] == pytest.approx(sh * dt, rel=1e-10)
    assert _integral(new, 'specific_humidity', state)[0] - w0[0] == pytest.approx(lh * dt / lv, rel=1e-10)


def test_bulk_momentum_budget_closes_against_the_stress_diagnostic():
    component = climt.StableBoundaryLayer()
    state = _set(_state(component), v=-4.0)
    before = {n: _integral(state, n)[0] for n in ('eastward_wind', 'northward_wind')}
    diagnostics, new = component(state, timestep=DT)
    for name, stress in (('eastward_wind', 'surface_downward_eastward_stress'),
                         ('northward_wind', 'surface_downward_northward_stress')):
        change = _integral(new, name, state)[0] - before[name]
        assert change == pytest.approx(-_scalar(diagnostics[stress]) * DT.total_seconds(),
                                       rel=1e-10)


@pytest.mark.parametrize('diffuse', ['dry_static_energy', 'temperature'])
def test_none_mode_conserves(diffuse):
    component = climt.StableBoundaryLayer(surface_fluxes=None, diffuse=diffuse)
    state = _set(_state(component), q=0.005, v=3.0)
    T = np.asarray(state['air_temperature'])
    T[:] = 300.0 - 0.02 * np.arange(T.shape[0])[:, None].reshape(T.shape[0], *([1] * (T.ndim - 1)))
    names = ('air_temperature', 'specific_humidity', 'eastward_wind', 'northward_wind')
    before = {n: _integral(state, n)[0] for n in names}
    _, new = component(state, timestep=DT)
    for n in names:
        assert _integral(new, n, state)[0] == pytest.approx(before[n], rel=1e-12), n


def test_none_mode_stress_is_advisory():
    # No drag is applied without surface fluxes; the stress reported is the
    # bulk stress a separate surface component could apply.
    component = climt.StableBoundaryLayer(surface_fluxes=None)
    state = _set(_state(component), u=10.0)
    before = _integral(state, 'eastward_wind')[0]
    diagnostics, new = component(state, timestep=DT)
    assert _integral(new, 'eastward_wind', state)[0] == pytest.approx(before, rel=1e-12)
    assert _scalar(diagnostics['surface_downward_eastward_stress']) > 0.0


def test_external_mode_applies_prescribed_fluxes_exactly():
    _, cp, lv = _constants()
    component = climt.StableBoundaryLayer(surface_fluxes='external')
    state = _set(_state(component))
    np.asarray(state['surface_upward_sensible_heat_flux'])[:] = 50.0
    np.asarray(state['surface_upward_latent_heat_flux'])[:] = 100.0
    h0, w0 = cp * _integral(state, 'air_temperature')[0], _integral(state, 'specific_humidity')[0]
    _, new = component(state, timestep=DT)
    dt = DT.total_seconds()
    assert cp * _integral(new, 'air_temperature', state)[0] - h0 == pytest.approx(50.0 * dt, rel=1e-10)
    assert _integral(new, 'specific_humidity', state)[0] - w0 == pytest.approx(100.0 * dt / lv, rel=1e-10)


def test_warms_and_moistens_over_a_warm_wet_surface():
    component = climt.StableBoundaryLayer()
    state = _set(_state(component))
    _, new = component(state, timestep=DT)
    assert np.asarray(new['air_temperature'])[0].item() > 250.0
    assert np.asarray(new['specific_humidity'])[0].item() > 0.0


def _cold_surface_flux(stable_function):
    component = climt.StableBoundaryLayer(stable_function=stable_function)
    state = _state(component)
    _set(state, air_T=260.0, u=5.0, Ts=240.0, qs=0.0)
    diagnostics, _ = component(state, timestep=DT)
    return _scalar(diagnostics['surface_upward_sensible_heat_flux'])


def test_long_tail_carries_more_heat_down_over_a_cold_surface():
    long_tail = _cold_surface_flux('long_tail')
    louis = _cold_surface_flux('louis1979')
    assert long_tail < 0 and louis < 0
    assert abs(long_tail) > abs(louis)


def test_dry_adiabat_is_left_alone():
    component = climt.StableBoundaryLayer(surface_fluxes=None)
    state = _set(_state(component), q=0.0)
    _, cp, _ = _constants()
    rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
    p = np.asarray(state['air_pressure'])
    ps = np.asarray(state['surface_air_pressure'])
    np.asarray(state['air_temperature'])[:] = 300.0 * (p / ps) ** (rd / cp)
    before = np.asarray(state['air_temperature']).copy()
    _, new = component(state, timestep=timedelta(hours=1))
    assert np.max(np.abs(np.asarray(new['air_temperature']) - before)) < 0.02


def test_calm_air_gives_finite_output():
    component = climt.StableBoundaryLayer()
    state = _set(_state(component), u=0.0, v=0.0, Ts=240.0, air_T=260.0)
    diagnostics, new = component(state, timestep=DT)
    for field in list(new.values()) + list(diagnostics.values()):
        assert np.all(np.isfinite(np.asarray(field)))


def test_grid_columns_match_single_columns():
    component = climt.StableBoundaryLayer()
    grid = _state(component, nx=4, ny=3, nz=20)
    ncol = np.asarray(grid['surface_temperature']).size
    ts = np.linspace(240.0, 310.0, ncol)
    u = np.linspace(0.5, 15.0, ncol)
    np.asarray(grid['surface_temperature'])[:] = ts.reshape(np.asarray(grid['surface_temperature']).shape)
    U = np.asarray(grid['eastward_wind'])
    U[:] = u.reshape((1,) + U.shape[1:])
    _, new_grid = component(grid, timestep=DT)
    T_grid = np.asarray(new_grid['air_temperature']).reshape(20, -1)
    for i in (0, ncol // 2, ncol - 1):
        single = _state(component, nz=20)
        np.asarray(single['surface_temperature'])[:] = ts[i]
        np.asarray(single['eastward_wind'])[:] = u[i]
        _, new = component(single, timestep=DT)
        assert np.allclose(np.asarray(new['air_temperature']).ravel(), T_grid[:, i], rtol=1e-12)


@pytest.fixture
def titan():
    load_atmospheric_properties("titan")
    yield
    reset_atmospheric_properties()


def test_runs_under_titan(titan):
    component = climt.StableBoundaryLayer()
    state = _state(component, nz=20)
    _set(state, air_T=92.0, q=0.01, u=1.0, Ts=93.0, qs=0.02)
    np.asarray(state['surface_air_pressure'])[:] = 1.467e5
    diagnostics, new = component(state, timestep=DT)
    for field in list(new.values()) + list(diagnostics.values()):
        assert np.all(np.isfinite(np.asarray(field)))


# Base-commit outputs captured before extracting LouisDrag (rtol=1e-12 check).
_BASE_OUTPUTS = [
    (
        "unstable",
        dict(air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02),
        "long_tail",
        dict(
            T0=272.1583864771491,
            T1=250.00917923130967,
            q0=0.0063473156592307066,
            u0=7.516045394575275,
            v0=0.0,
            sh=971.7473040615002,
            lh=692.6966671936955,
            tau_e=0.10843179504620251,
            tau_n=0.0,
        ),
    ),
    (
        "unstable",
        dict(air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02),
        "louis1979",
        dict(
            T0=272.16971816333717,
            T1=250.0000005238133,
            q0=0.006350643958816288,
            u0=7.514611225614146,
            v0=0.0,
            sh=971.5162625351911,
            lh=692.5277991547949,
            tau_e=0.1084111047088388,
            tau_n=0.0,
        ),
    ),
    (
        "stable",
        dict(air_T=260.0, q=0.0, u=5.0, v=0.0, Ts=240.0, qs=0.0),
        "long_tail",
        dict(
            T0=259.3195122307735,
            T1=260.00044950598993,
            q0=0.0,
            u0=4.874102792850935,
            v0=0.0,
            sh=-29.862576884335557,
            lh=0.0,
            tau_e=0.00549580657665518,
            tau_n=0.0,
        ),
    ),
    (
        "stable",
        dict(air_T=260.0, q=0.0, u=5.0, v=0.0, Ts=240.0, qs=0.0),
        "louis1979",
        dict(
            T0=259.74388476127166,
            T1=260.0000000370566,
            q0=0.0,
            u0=4.952905608784685,
            v0=0.0,
            sh=-11.223423975820845,
            lh=0.0,
            tau_e=0.002054227911979579,
            tau_n=0.0,
        ),
    ),
]


@pytest.mark.parametrize(
    "backend",
    ["numpy", pytest.param("jax", marks=pytest.mark.jax)],
)
@pytest.mark.parametrize("label, state_kw, stable_function, expected", _BASE_OUTPUTS)
def test_stable_boundary_layer_cache_unchanged(
    backend, label, state_kw, stable_function, expected
):
    component = climt.StableBoundaryLayer(stable_function=stable_function)
    state = _set(_state(component), **state_kw)
    if backend == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp

        raw = {
            name: jnp.asarray(np.asarray(state[name]))
            for name in component.input_properties
        }
        diagnostics, new = component.array_call(raw, DT)
    else:
        diagnostics, new = component(state, timestep=DT)

    got = {
        "T0": float(np.asarray(new["air_temperature"]).ravel()[0]),
        "T1": float(np.asarray(new["air_temperature"]).ravel()[1]),
        "q0": float(np.asarray(new["specific_humidity"]).ravel()[0]),
        "u0": float(np.asarray(new["eastward_wind"]).ravel()[0]),
        "v0": float(np.asarray(new["northward_wind"]).ravel()[0]),
        "sh": float(np.asarray(diagnostics["surface_upward_sensible_heat_flux"]).ravel()[0]),
        "lh": float(np.asarray(diagnostics["surface_upward_latent_heat_flux"]).ravel()[0]),
        "tau_e": float(np.asarray(diagnostics["surface_downward_eastward_stress"]).ravel()[0]),
        "tau_n": float(np.asarray(diagnostics["surface_downward_northward_stress"]).ravel()[0]),
    }
    for key, ref in expected.items():
        atol = 1e-15 if ref == 0.0 else 0.0
        assert got[key] == pytest.approx(ref, rel=1e-12, abs=atol), (
            f"{backend}/{label}/{stable_function}/{key}"
        )


def test_stable_boundary_layer_uses_its_list_drag():
    from sympl import DiagnosticComponent

    class FixedDrag(DiagnosticComponent):
        input_properties = {}
        diagnostic_properties = {
            "surface_drag_coefficient_for_momentum_in_air": {
                "dims": ["*"], "units": "dimensionless"},
            "surface_drag_coefficient_for_heat_in_air": {
                "dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = np.asarray(state["surface_temperature"]).shape
            return {
                "surface_drag_coefficient_for_momentum_in_air": np.full(shape, 2e-3),
                "surface_drag_coefficient_for_heat_in_air": np.full(shape, 3e-3),
            }

    # 1. Default [LouisDrag()] ignores stale drag values already in state.
    default_bl = climt.StableBoundaryLayer()
    clean = _set(_state(default_bl))
    diag_clean, new_clean = default_bl(clean, timestep=DT)

    stale = climt.get_default_state(
        [climt.StableBoundaryLayer(diagnostics=[])],
        grid_state=climt.get_grid(nz=30),
    )
    _set(stale)
    stale["surface_roughness_length"] = clean["surface_roughness_length"].copy()
    stale["surface_drag_coefficient_for_momentum_in_air"].values[...] = 0.99
    stale["surface_drag_coefficient_for_heat_in_air"].values[...] = 0.99
    diag_stale, new_stale = default_bl(stale, timestep=DT)
    for key in new_clean:
        np.testing.assert_allclose(
            np.asarray(new_stale[key]), np.asarray(new_clean[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_clean:
        np.testing.assert_allclose(
            np.asarray(diag_stale[key]), np.asarray(diag_clean[key]), rtol=1e-14, atol=0.0
        )

    # 2. Custom diagnostics list overrides stale drag values in state.
    custom_bl = climt.StableBoundaryLayer(diagnostics=[FixedDrag()])
    assert "surface_drag_coefficient_for_momentum_in_air" not in custom_bl.input_properties
    assert "surface_drag_coefficient_for_heat_in_air" not in custom_bl.input_properties
    assert "surface_drag_coefficient_for_momentum_in_air" in custom_bl.diagnostic_properties
    assert "surface_drag_coefficient_for_heat_in_air" in custom_bl.diagnostic_properties
    diag_custom, new_custom = custom_bl(stale, timestep=DT)
    assert _scalar(diag_custom["surface_drag_coefficient_for_momentum_in_air"]) == 2e-3
    assert _scalar(diag_custom["surface_drag_coefficient_for_heat_in_air"]) == 3e-3
    assert not np.allclose(np.asarray(new_custom["air_temperature"]), np.asarray(new_clean["air_temperature"]))


def test_stable_boundary_layer_empty_diagnostics_reads_state():
    empty_bl = climt.StableBoundaryLayer(diagnostics=[])
    assert "surface_drag_coefficient_for_momentum_in_air" in empty_bl.input_properties
    assert "surface_drag_coefficient_for_heat_in_air" in empty_bl.input_properties
    assert "surface_roughness_length" not in empty_bl.input_properties
    assert "surface_drag_coefficient_for_momentum_in_air" not in empty_bl.diagnostic_properties
    assert "surface_drag_coefficient_for_heat_in_air" not in empty_bl.diagnostic_properties

    default_bl = climt.StableBoundaryLayer()
    state = _set(_state(default_bl))
    drag_out = climt.LouisDrag()(state)
    diag_ref, new_ref = default_bl(state, timestep=DT)

    state_with_drag = _set(_state(empty_bl))
    state_with_drag["surface_drag_coefficient_for_momentum_in_air"] = (
        drag_out["surface_drag_coefficient_for_momentum_in_air"]
    )
    state_with_drag["surface_drag_coefficient_for_heat_in_air"] = (
        drag_out["surface_drag_coefficient_for_heat_in_air"]
    )
    diag_empty, new_empty = empty_bl(state_with_drag, timestep=DT)
    for key in new_ref:
        np.testing.assert_allclose(
            np.asarray(new_empty[key]), np.asarray(new_ref[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_empty:
        np.testing.assert_allclose(
            np.asarray(diag_empty[key]), np.asarray(diag_ref[key]), rtol=1e-14, atol=0.0
        )


def test_roughness_length_keyword_removed():
    with pytest.raises(TypeError):
        climt.StableBoundaryLayer(roughness_length=1e-3)


def test_stable_boundary_layer_params_defaults():
    from climt._components.stable_boundary_layer.component import StableBoundaryLayerParams

    assert "z0" not in StableBoundaryLayerParams._fields
    assert StableBoundaryLayerParams._field_defaults == {
        "b": 9.4,
        "c_star_m": 7.4,
        "c_star_h": 5.3,
        "R": 0.74,
        "lam": 100.0,
        "gust": 1.0,
        "s_min": 1e-3,
    }
