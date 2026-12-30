"""climt.ReedJablonowskiDrag and SimplePhysics(diagnostics=[...])."""
from datetime import timedelta
import inspect

import numpy as np
import pytest
from sympl import DiagnosticComponent

import climt
from climt._components.simple_physics import kernel as sp_kernel
from climt._components.simple_physics.kernel import SimplePhysicsParams

DT = timedelta(seconds=600)
_CH = "surface_drag_coefficient_for_heat_in_air"
_CM = "surface_drag_coefficient_for_momentum_in_air"
_MOVED_KWARGS = (
    "drag_coefficient_heat_fluxes",
    "base_momentum_drag_coefficient",
    "wind_dependent_momentum_drag_coefficient",
    "maximum_momentum_drag_coefficient",
)


def _state(component=None, nx=None, ny=None, nz=20, u=5.0, v=0.0):
    if component is None:
        component = climt.SimplePhysics()
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=nx, ny=ny, nz=nz)
    )
    np.asarray(state["eastward_wind"])[:] = u
    np.asarray(state["northward_wind"])[:] = v
    if "surface_temperature" in state:
        np.asarray(state["surface_temperature"])[:] = 300.0
    if "air_temperature" in state:
        np.asarray(state["air_temperature"])[:] = 290.0
    return state


def _scalar(field):
    return float(np.asarray(field).ravel()[0])


def test_reed_jablonowski_drag_exports():
    from climt._components import simple_physics as sp_pkg

    assert hasattr(climt, "ReedJablonowskiDrag")
    assert climt.ReedJablonowskiDrag in climt.__all__
    assert climt._components.ReedJablonowskiDrag is climt.ReedJablonowskiDrag
    assert climt.ReedJablonowskiDrag in climt._components.__all__
    assert sp_pkg.ReedJablonowskiDrag is climt.ReedJablonowskiDrag
    assert "ReedJablonowskiDrag" in sp_pkg.__all__


def test_reed_jablonowski_drag_defaults_and_params():
    drag_sig = inspect.signature(climt.ReedJablonowskiDrag.__init__)
    assert drag_sig.parameters["drag_coefficient_heat_fluxes"].default == 0.0011
    assert drag_sig.parameters["base_momentum_drag_coefficient"].default == 0.0007
    assert (
        drag_sig.parameters["wind_dependent_momentum_drag_coefficient"].default
        == 0.000065
    )
    assert drag_sig.parameters["maximum_momentum_drag_coefficient"].default == 0.002

    sp_sig = inspect.signature(climt.SimplePhysics.__init__)
    assert sp_sig.parameters["diagnostics"].default is None
    for name in _MOVED_KWARGS:
        assert name not in sp_sig.parameters
        assert name not in SimplePhysicsParams._fields


@pytest.mark.parametrize("kwarg", _MOVED_KWARGS)
def test_simple_physics_moved_drag_kwargs_removed(kwarg):
    with pytest.raises(TypeError):
        climt.SimplePhysics(**{kwarg: 0.001})


def test_reed_jablonowski_drag_uses_shared_v20():
    from climt._components.simple_physics import drag as sp_drag

    assert sp_drag._V20 is sp_kernel._V20
    assert sp_drag._V20 == 20.0


def test_reed_jablonowski_drag_formula_and_calm_air():
    cd_h = 0.0013
    cd0 = 0.0008
    cd1 = 0.00005
    cm = 0.0025
    drag = climt.ReedJablonowskiDrag(
        drag_coefficient_heat_fluxes=cd_h,
        base_momentum_drag_coefficient=cd0,
        wind_dependent_momentum_drag_coefficient=cd1,
        maximum_momentum_drag_coefficient=cm,
    )
    u_vals = np.array([0.0, 3.0, 19.99, 20.0, 30.0])
    v_vals = np.array([0.0, 4.0, 0.0, 0.0, 40.0])
    speeds = np.sqrt(u_vals ** 2 + v_vals ** 2)
    expected_cm = np.where(speeds < 20.0, cd0 + cd1 * speeds, cm)
    expected_ch = np.full_like(speeds, cd_h)

    state = _state(drag, nx=len(u_vals), nz=5)
    np.asarray(state["eastward_wind"])[:] = u_vals.reshape(1, 1, -1)
    np.asarray(state["northward_wind"])[:] = v_vals.reshape(1, 1, -1)
    out = drag(state)

    got_cm = np.asarray(out[_CM])
    got_ch = np.asarray(out[_CH])
    assert got_cm is not got_ch
    assert not np.shares_memory(got_cm, got_ch)
    assert np.all(np.isfinite(got_cm))
    assert np.all(np.isfinite(got_ch))
    np.testing.assert_allclose(got_cm.ravel(), expected_cm, rtol=1e-15, atol=0.0)
    np.testing.assert_allclose(got_ch.ravel(), expected_ch, rtol=1e-15, atol=0.0)
    # Calm air explicitly equals base momentum and constant heat drag.
    assert got_cm.ravel()[0] == cd0
    assert got_ch.ravel()[0] == cd_h


def test_simple_physics_uses_its_list_drag():
    class FixedDrag(DiagnosticComponent):
        input_properties = {}
        diagnostic_properties = {
            _CH: {"dims": ["*"], "units": "dimensionless"},
            _CM: {"dims": ["*"], "units": "dimensionless"},
        }

        def __init__(self, c_h, c_m):
            self._c_h = c_h
            self._c_m = c_m
            super().__init__()

        def array_call(self, state):
            shape = np.asarray(state["surface_temperature"]).shape
            return {
                _CH: np.full(shape, self._c_h, dtype=np.float64),
                _CM: np.full(shape, self._c_m, dtype=np.float64),
            }

    # 1. Default [ReedJablonowskiDrag()] ignores stale drag values already in state.
    default_sp = climt.SimplePhysics()
    clean = _state(default_sp, u=8.0, v=2.0)
    diag_clean, new_clean = default_sp(clean, timestep=DT)

    stale = _state(climt.SimplePhysics(diagnostics=[]), u=8.0, v=2.0)
    stale[_CH].values[...] = 0.99
    stale[_CM].values[...] = 0.99
    diag_stale, new_stale = default_sp(stale, timestep=DT)
    for key in new_clean:
        np.testing.assert_allclose(
            np.asarray(new_stale[key]), np.asarray(new_clean[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_clean:
        np.testing.assert_allclose(
            np.asarray(diag_stale[key]), np.asarray(diag_clean[key]), rtol=1e-14, atol=0.0
        )

    # 2. Custom diagnostics list removes drag from inputs, exposes them as
    #    diagnostics, overrides stale state values, and drives both fluxes and drag.
    custom_sp = climt.SimplePhysics(diagnostics=[FixedDrag(c_h=0.0025, c_m=0.004)])
    assert _CH not in custom_sp.input_properties
    assert _CM not in custom_sp.input_properties
    assert _CH in custom_sp.diagnostic_properties
    assert _CM in custom_sp.diagnostic_properties
    diag_custom, new_custom = custom_sp(stale, timestep=DT)
    assert _scalar(diag_custom[_CH]) == 0.0025
    assert _scalar(diag_custom[_CM]) == 0.004
    assert not np.allclose(
        np.asarray(new_custom["eastward_wind"]), np.asarray(new_clean["eastward_wind"])
    )
    assert not np.allclose(
        np.asarray(diag_custom["surface_upward_sensible_heat_flux"]),
        np.asarray(diag_clean["surface_upward_sensible_heat_flux"]),
    )

    # 3. surface_fluxes=False still emits declared drag diagnostics.
    no_flux_sp = climt.SimplePhysics(surface_fluxes=False)
    assert _CH in no_flux_sp.diagnostic_properties
    assert _CM in no_flux_sp.diagnostic_properties
    diag_nf, _ = no_flux_sp(clean, timestep=DT)
    assert _CH in diag_nf and _CM in diag_nf
    np.testing.assert_allclose(
        np.asarray(diag_nf[_CH]), np.asarray(diag_clean[_CH]), rtol=1e-14, atol=0.0
    )
    np.testing.assert_allclose(
        np.asarray(diag_nf[_CM]), np.asarray(diag_clean[_CM]), rtol=1e-14, atol=0.0
    )


def test_simple_physics_empty_diagnostics_reads_state():
    empty_sp = climt.SimplePhysics(diagnostics=[])
    assert _CH in empty_sp.input_properties
    assert _CM in empty_sp.input_properties
    assert _CH not in empty_sp.diagnostic_properties
    assert _CM not in empty_sp.diagnostic_properties

    default_sp = climt.SimplePhysics()
    state = _state(default_sp, nx=4, u=10.0, v=3.0)
    drag_out = climt.ReedJablonowskiDrag()(state)
    diag_ref, new_ref = default_sp(state, timestep=DT)

    state_with_drag = _state(empty_sp, nx=4, u=10.0, v=3.0)
    state_with_drag[_CH] = drag_out[_CH]
    state_with_drag[_CM] = drag_out[_CM]
    diag_empty, new_empty = empty_sp(state_with_drag, timestep=DT)
    for key in new_ref:
        np.testing.assert_allclose(
            np.asarray(new_empty[key]), np.asarray(new_ref[key]), rtol=1e-14, atol=0.0
        )
    for key in diag_empty:
        np.testing.assert_allclose(
            np.asarray(diag_empty[key]), np.asarray(diag_ref[key]), rtol=1e-14, atol=0.0
        )

    # Varying C_m across columns via state matches single-column runs.
    cm_vals = np.linspace(0.0005, 0.0025, 4)
    state_with_drag[_CM].values[...] = cm_vals.reshape(
        state_with_drag[_CM].values.shape
    )
    diag_multi, new_multi = empty_sp(state_with_drag, timestep=DT)
    for i, cm_i in enumerate(cm_vals):
        single = _state(empty_sp, u=10.0, v=3.0)
        single[_CH].values[...] = drag_out[_CH].values.ravel()[i]
        single[_CM].values[...] = cm_i
        diag_one, new_one = empty_sp(single, timestep=DT)
        for key in new_one:
            np.testing.assert_allclose(
                np.asarray(new_multi[key])[..., i],
                np.asarray(new_one[key]).reshape(np.asarray(new_multi[key])[..., i].shape),
                rtol=1e-14,
                atol=0.0,
            )
        for key in diag_one:
            np.testing.assert_allclose(
                np.asarray(diag_multi[key]).ravel()[i],
                _scalar(diag_one[key]),
                rtol=1e-14,
                atol=0.0,
            )


def test_simple_physics_passes_through_multilevel_diagnostic():
    class ExtraMidLevelDiag(DiagnosticComponent):
        input_properties = {
            "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        }
        diagnostic_properties = {
            "extra_mid_level_field": {
                "dims": ["mid_levels", "*"],
                "units": "degK",
            },
        }

        def array_call(self, state):
            return {"extra_mid_level_field": state["air_temperature"] + 1.0}

    sp = climt.SimplePhysics(
        diagnostics=[climt.ReedJablonowskiDrag(), ExtraMidLevelDiag()]
    )
    assert "extra_mid_level_field" in sp.diagnostic_properties
    state = _state(sp, nx=3, ny=2, nz=5, u=8.0, v=2.0)
    diag, _ = sp(state, timestep=DT)
    expected = np.asarray(state["air_temperature"]) + 1.0
    got = diag["extra_mid_level_field"]
    assert got.dims == state["air_temperature"].dims
    assert got.shape == expected.shape
    np.testing.assert_allclose(np.asarray(got), expected, rtol=1e-14, atol=0.0)

