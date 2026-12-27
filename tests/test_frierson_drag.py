"""climt.FriersonDrag and SimpleBoundaryLayer(diagnostics=[...])."""
from datetime import timedelta
import inspect

import numpy as np
import pytest
from sympl import DiagnosticComponent, get_constant

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._components.simple_boundary_layer.component import BoundaryLayerParams
from climt._core.condensibles import get_condensible_constants
from tests.jax_cases import planet

DT = timedelta(seconds=1200)
_CM = "surface_drag_coefficient_for_momentum_in_air"
_CH = "surface_drag_coefficient_for_heat_in_air"


def _state(
    component=None,
    nx=None,
    ny=None,
    nz=30,
    air_T=250.0,
    q=0.0,
    u=10.0,
    v=0.0,
    Ts=320.0,
    qs=0.02,
    z0=None,
):
    if component is None:
        component = climt.FriersonDrag()
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=nx, ny=ny, nz=nz)
    )
    np.asarray(state["air_temperature"])[:] = air_T
    np.asarray(state["specific_humidity"])[:] = q
    np.asarray(state["eastward_wind"])[:] = u
    np.asarray(state["northward_wind"])[:] = v
    np.asarray(state["surface_temperature"])[:] = Ts
    np.asarray(state["surface_specific_humidity"])[:] = qs
    if z0 is not None:
        np.asarray(state["surface_roughness_length"])[:] = z0
    return state


def _scalar(field):
    return float(np.asarray(field).ravel()[0])


# Extracted from SimpleBoundaryLayer's base-commit kernel (lines 120-178 of
# climt/_components/simple_boundary_layer/component.py, P0=100000.0).
@pytest.mark.parametrize(
    "label, state_kw, ric, expected_c",
    [
        (
            "unstable",
            dict(air_T=250.0, q=0.0, u=10.0, v=0.0, Ts=320.0, qs=0.02),
            1.0,
            0.0008207855330252687,
        ),
        (
            "stable_subcritical",
            dict(air_T=280.0, q=0.0, u=10.0, v=0.0, Ts=279.0, qs=0.0),
            1.0,
            0.0007747263017056129,
        ),
        (
            "supercritical",
            dict(air_T=290.0, q=0.0, u=5.0, v=0.0, Ts=250.0, qs=0.0),
            1.0,
            0.0,
        ),
        (
            "calm_unstable",
            dict(air_T=280.0, q=0.0, u=0.2, v=0.1, Ts=290.0, qs=0.005),
            1.0,
            0.000807621421738303,
        ),
        (
            "stable_subcritical_z0_1e-3",
            dict(air_T=280.0, q=0.0, u=10.0, v=0.0, Ts=279.0, qs=0.0, z0=1e-3),
            1.0,
            0.0013566732461488015,
        ),
        (
            "stable_subcritical_ric_0.5",
            dict(air_T=280.0, q=0.0, u=10.0, v=0.0, Ts=279.0, qs=0.0),
            0.5,
            0.0007425151058471105,
        ),
    ],
)
def test_frierson_drag_matches_old_kernel(label, state_kw, ric, expected_c):
    comp = climt.FriersonDrag(critical_richardson_number=ric)
    state = _state(comp, **state_kw)
    out = comp(state)
    cm = np.asarray(out[_CM])
    ch = np.asarray(out[_CH])
    assert cm is not ch
    assert not np.shares_memory(cm, ch)
    atol = 0.0
    assert _scalar(cm) == pytest.approx(expected_c, rel=1e-12, abs=atol), label
    assert _scalar(ch) == pytest.approx(expected_c, rel=1e-12, abs=atol), label


def test_frierson_drag_defaults_and_params():
    assert BoundaryLayerParams._fields == ("Rd", "Cp", "g", "k", "P0", "Lv", "eps_v", "fb", "Ric")
    assert "z0" not in BoundaryLayerParams._fields
    assert BoundaryLayerParams._field_defaults == {"fb": 0.1, "Ric": 1.0}

    drag_sig = inspect.signature(climt.FriersonDrag.__init__)
    sbl_sig = inspect.signature(climt.SimpleBoundaryLayer.__init__)
    assert drag_sig.parameters["critical_richardson_number"].default == 1.0
    assert sbl_sig.parameters["critical_richardson_number"].default == 1.0
    assert sbl_sig.parameters["specific_fraction"].default == 0.1
    assert sbl_sig.parameters["diagnostics"].default is None
    assert "roughness_length" not in sbl_sig.parameters


@pytest.mark.parametrize("planet_name", ("earth", "titan"))
def test_the_virtual_temperature_is_the_condensibles(planet_name):
    """Air exactly as light as the surface's, by the vapour's own Rv / Rd - 1, has Ri = 0 and so the neutral
    drag. With water's 0.608 for methane the drag in this state is 26% lower."""
    T, q, qs = {"earth": (290.0, 0.005, 0.02), "titan": (93.0, 0.03, 0.06)}[planet_name]
    with planet(planet_name):
        component = climt.SimpleBoundaryLayer()
        rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        g = get_constant("gravitational_acceleration", "m s^-2")
        kappa = rd / get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        eps_v = get_condensible_constants().Rv / rd - 1.0
        state = _state(component, air_T=T, q=q, qs=qs, u=2.0)
        depth = np.log(_scalar(state["surface_air_pressure"])
                       / np.asarray(state["air_pressure_on_interface_levels"]).ravel()[1])
        np.asarray(state["surface_temperature"])[:] = (
            T * np.exp(kappa * depth) * (1.0 + eps_v * q) / (1.0 + eps_v * qs))
        drag = _scalar(component(state, timestep=DT)[0][_CM])
    height = rd * (1.0 + eps_v * q) * T / g * depth
    neutral = (0.4 / np.log(height / _scalar(state["surface_roughness_length"]))) ** 2
    assert drag == pytest.approx(neutral, rel=1e-10)


def test_frierson_drag_per_cell_roughness_length():
    comp = climt.FriersonDrag()
    z0_vals = np.array([3.21e-5, 1e-3, 0.05])
    grid = _state(comp, nx=3, nz=20, u=6.0, air_T=280.0, Ts=285.0, qs=0.01, q=0.005)
    np.asarray(grid["surface_roughness_length"])[:] = z0_vals.reshape(
        np.asarray(grid["surface_roughness_length"]).shape
    )
    out_grid = comp(grid)
    cm_grid = np.asarray(out_grid[_CM]).ravel()
    ch_grid = np.asarray(out_grid[_CH]).ravel()

    assert cm_grid[0] < cm_grid[1] < cm_grid[2]
    assert np.array_equal(cm_grid, ch_grid)
    for i, z0_i in enumerate(z0_vals):
        single = _state(
            comp, nz=20, u=6.0, air_T=280.0, Ts=285.0, qs=0.01, q=0.005, z0=z0_i
        )
        out_single = comp(single)
        assert cm_grid[i] == pytest.approx(_scalar(out_single[_CM]), rel=1e-13, abs=0.0)
        assert ch_grid[i] == pytest.approx(_scalar(out_single[_CH]), rel=1e-13, abs=0.0)


@pytest.fixture
def titan():
    load_atmospheric_properties("titan")
    yield
    reset_atmospheric_properties()


def test_frierson_drag_runs_under_titan(titan):
    comp = climt.FriersonDrag()
    assert comp._P0 == get_constant("reference_air_pressure", "Pa")
    state = _state(comp, nz=20, air_T=92.0, q=0.01, u=2.0, Ts=93.0, qs=0.02)
    np.asarray(state["surface_air_pressure"])[:] = 1.467e5
    out = comp(state)
    for name in comp.diagnostic_properties:
        val = np.asarray(out[name])
        assert np.all(np.isfinite(val)) and np.all(val > 0.0), name


def test_frierson_drag_uses_shared_surface_richardson_number():
    from climt._components.simple_boundary_layer import component as sbl_component
    from climt._components.simple_boundary_layer import drag as sbl_drag

    assert sbl_drag.surface_richardson_number is sbl_component.surface_richardson_number


def test_simple_boundary_layer_uses_its_list_drag():
    class FixedDrag(DiagnosticComponent):
        input_properties = {}
        diagnostic_properties = {
            _CM: {"dims": ["*"], "units": "dimensionless"},
            _CH: {"dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = np.asarray(state["surface_temperature"]).shape
            return {
                _CM: np.full(shape, 2e-3),
                _CH: np.full(shape, 3e-3),
            }

    # 1. Default [FriersonDrag()] ignores stale drag values already in state.
    default_bl = climt.SimpleBoundaryLayer()
    clean = _state(default_bl)
    diag_clean, new_clean = default_bl(clean, timestep=DT)

    stale = _state(climt.SimpleBoundaryLayer(diagnostics=[]))
    stale["surface_roughness_length"].values[...] = clean["surface_roughness_length"].values
    stale[_CM].values[...] = 0.99
    stale[_CH].values[...] = 0.99
    diag_stale, new_stale = default_bl(stale, timestep=DT)
    for key in new_clean:
        np.testing.assert_allclose(
            np.asarray(new_stale[key]), np.asarray(new_clean[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_clean:
        np.testing.assert_allclose(
            np.asarray(diag_stale[key]), np.asarray(diag_clean[key]), rtol=1e-14, atol=0.0
        )

    # 2. Custom diagnostics list overrides stale drag values in state and closes budgets
    #    even when C_m != C_h.
    custom_bl = climt.SimpleBoundaryLayer(diagnostics=[FixedDrag()])
    assert _CM not in custom_bl.input_properties
    assert _CH not in custom_bl.input_properties
    assert "surface_roughness_length" in custom_bl.input_properties
    assert _CM in custom_bl.diagnostic_properties
    assert _CH in custom_bl.diagnostic_properties
    diag_custom, new_custom = custom_bl(stale, timestep=DT)
    assert _scalar(diag_custom[_CM]) == 2e-3
    assert _scalar(diag_custom[_CH]) == 3e-3
    assert not np.allclose(
        np.asarray(new_custom["air_temperature"]), np.asarray(new_clean["air_temperature"])
    )

    g = get_constant("gravitational_acceleration", "m s^-2")
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    lv = get_constant("latent_heat_of_condensation", "J kg^-1")
    p_int = np.asarray(stale["air_pressure_on_interface_levels"])
    dp = p_int[:-1] - p_int[1:]
    dt = DT.total_seconds()
    dH = cp * np.sum(
        (np.asarray(new_custom["air_temperature"]) - np.asarray(stale["air_temperature"])) * dp
    ) / g
    dW = np.sum(
        (np.asarray(new_custom["specific_humidity"]) - np.asarray(stale["specific_humidity"])) * dp
    ) / g
    dU = np.sum(
        (np.asarray(new_custom["eastward_wind"]) - np.asarray(stale["eastward_wind"])) * dp
    ) / g
    assert np.isclose(dH, _scalar(diag_custom["surface_upward_sensible_heat_flux"]) * dt, rtol=1e-10)
    assert np.isclose(dW, _scalar(diag_custom["surface_upward_latent_heat_flux"]) * dt / lv, rtol=1e-10)
    assert np.isclose(dU, -_scalar(diag_custom["surface_downward_eastward_stress"]) * dt, rtol=1e-10)


def test_simple_boundary_layer_empty_diagnostics_reads_state():
    empty_bl = climt.SimpleBoundaryLayer(diagnostics=[])
    assert _CM in empty_bl.input_properties
    assert _CH in empty_bl.input_properties
    assert "surface_roughness_length" in empty_bl.input_properties
    assert _CM not in empty_bl.diagnostic_properties
    assert _CH not in empty_bl.diagnostic_properties

    default_bl = climt.SimpleBoundaryLayer()
    state = _state(default_bl)
    drag_out = climt.FriersonDrag()(state)
    diag_ref, new_ref = default_bl(state, timestep=DT)

    state_with_drag = _state(empty_bl)
    state_with_drag[_CM] = drag_out[_CM]
    state_with_drag[_CH] = drag_out[_CH]
    diag_empty, new_empty = empty_bl(state_with_drag, timestep=DT)
    for key in new_ref:
        np.testing.assert_allclose(
            np.asarray(new_empty[key]), np.asarray(new_ref[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_empty:
        np.testing.assert_allclose(
            np.asarray(diag_empty[key]), np.asarray(diag_ref[key]), rtol=1e-14, atol=0.0
        )


def test_simple_boundary_layer_roughness_length_keyword_removed():
    with pytest.raises(TypeError):
        climt.SimpleBoundaryLayer(roughness_length=1e-3)


def test_richardson_diffusivity_vanishes_at_and_above_ric():
    from climt._components.simple_boundary_layer.component import (
        _richardson_diffusivity,
    )

    params = BoundaryLayerParams(
        Rd=287.0, Cp=1004.64, g=9.80665, k=0.4, P0=101320.0, Lv=2.5e6, eps_v=0.608
    )
    assert _richardson_diffusivity(params.Ric, 5.0, 2e-3, 100.0, 3.21e-5, params) == 0.0
    assert _richardson_diffusivity(2.0 * params.Ric, 5.0, 2e-3, 100.0, 3.21e-5, params) == 0.0

    class PositiveDrag(DiagnosticComponent):
        input_properties = {}
        diagnostic_properties = {
            _CM: {"dims": ["*"], "units": "dimensionless"},
            _CH: {"dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = np.asarray(state["surface_temperature"]).shape
            return {_CM: np.full(shape, 2e-3), _CH: np.full(shape, 2e-3)}

    # Supercritical surface layer (Ri_a > Ric) with a stably stratified layer
    # immediately above (count >= 2) so the diffusivity loop executes.
    bl_none = climt.SimpleBoundaryLayer(
        surface_fluxes=None, diagnostics=[PositiveDrag()]
    )
    state = _state(bl_none, air_T=290.0, q=0.0, u=5.0, v=0.0, Ts=250.0, qs=0.0)
    T_profile = np.asarray(state["air_temperature"]).copy()
    T_profile[2:] = 310.0
    np.asarray(state["air_temperature"])[:] = T_profile
    diag, new_state = bl_none(state, timestep=DT)
    assert _scalar(diag["boundary_layer_height"]) > 0.0
    for key in new_state:
        arr = np.asarray(new_state[key])
        assert np.all(np.isfinite(arr)), key
    # With no surface fluxes and K == 0 everywhere for Ri_a >= Ric, the profile
    # must stay untouched (negative K would anti-diffuse layer 0 vs layer 1).
    np.testing.assert_allclose(
        np.asarray(new_state["air_temperature"]), T_profile, rtol=1e-14, atol=0.0
    )

    # Bulk mode stays finite and only exchanges with layer 0 (layers 1+ untouched).
    bl_bulk = climt.SimpleBoundaryLayer(
        surface_fluxes="bulk", diagnostics=[PositiveDrag()]
    )
    diag_bulk, new_bulk = bl_bulk(state, timestep=DT)
    new_T_bulk = np.asarray(new_bulk["air_temperature"])
    assert np.all(np.isfinite(new_T_bulk))
    assert _scalar(new_T_bulk[0]) < _scalar(T_profile[0])
    np.testing.assert_allclose(new_T_bulk[1:], T_profile[1:], rtol=1e-14, atol=0.0)
