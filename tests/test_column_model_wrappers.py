"""Tests for wrapper translation and scheduling in climt._core.schedule and ColumnModel."""

from datetime import timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CompileError
from tests.column_demo_cases import demo_components, demo_state, sympl_loop
from tests.jax_cases import PLANETS, planet as planet_context


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


class CountingTendency(sympl.TendencyComponent):
    input_properties = {"air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"}}
    tendency_properties = {"air_temperature": {"units": "degK s^-1"}}
    diagnostic_properties = {"count_diag": {"dims": ["*"], "units": "dimensionless"}}

    def __init__(self):
        self.calls = 0
        super().__init__()

    def array_call(self, state):
        self.calls += 1
        tnd = np.full_like(state["air_temperature"], 1e-4)
        diag = np.full(state["air_temperature"].shape[1:], float(self.calls))
        return {"air_temperature": tnd}, {"count_diag": diag}


class CountingDiagnostic(sympl.DiagnosticComponent):
    input_properties = {"air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"}}
    diagnostic_properties = {"diag_value": {"dims": ["mid_levels", "*"], "units": "degK"}}

    def __init__(self):
        self.calls = 0
        super().__init__()

    def array_call(self, state):
        self.calls += 1
        return {"diag_value": state["air_temperature"] + self.calls}


class CountingStepper(sympl.Stepper):
    input_properties = {"air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"}}
    output_properties = {"air_temperature": {"units": "degK"}}
    diagnostic_properties = {"step_count": {"dims": ["*"], "units": "dimensionless"}}

    def __init__(self):
        self.calls = 0
        super().__init__()

    def array_call(self, state, timestep):
        self.calls += 1
        diag = {"step_count": np.full(state["air_temperature"].shape[1:], float(self.calls))}
        out = {"air_temperature": state["air_temperature"] + 0.1}
        return diag, out


class OutputNotInputStepper(sympl.Stepper):
    input_properties = {"air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"}}
    output_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
    diagnostic_properties = {}

    def array_call(self, state, timestep):
        return {}, {"surface_temperature": state["air_temperature"][0] + 1.0}


def _simple_state(component):
    grid = climt.get_grid(nx=1, ny=1, nz=5)
    state = climt.get_default_state([component], grid_state=grid)
    state["air_temperature"].values[...] = 280.0
    return state


def _assert_state_matches(model, expected, rtol=1e-10, atol=1e-12):
    assert model.time == expected["time"]
    for name, array in model.state.items():
        spec = model.specs[name]
        value = expected[name]
        if spec.units and "units" in value.attrs:
            value = value.to_units(spec.units)
        value = np.asarray(value.transpose(*spec.dims).values)
        if np.issubdtype(value.dtype, np.number):
            np.testing.assert_allclose(array, value, rtol=rtol, atol=atol, err_msg=name)
        else:
            np.testing.assert_array_equal(array, value, err_msg=name)


@pytest.mark.parametrize("planet", PLANETS)
def test_wrapped_demo_column_matches_the_sympl_loop(planet):
    timestep = timedelta(minutes=10)
    with planet_context(planet):
        components = demo_components(planet)
        state = demo_state(planet, components)
        model = climt.build_column_model(state, timestep=timestep, **components)
        expected = sympl_loop(state, components, timestep, 300)
        model.run(300)
        _assert_state_matches(model, expected, rtol=1e-10, atol=1e-12)


def test_update_frequency_runs_every_k_steps():
    c = CountingTendency()
    state = _simple_state(c)
    wrapped = sympl.UpdateFrequencyWrapper(c, timedelta(hours=1))
    model = climt.build_column_model(
        state, timestep=timedelta(minutes=10), tendency_components=[wrapped]
    )
    assert model.step_index == 0
    model.run(13)
    assert model.step_index == 13
    assert c.calls == 3
    assert float(model.state["count_diag"].item()) == 3.0


def test_update_frequency_in_diagnostics():
    # A bare Stepper under UpdateFrequencyWrapper is refused
    # (test_update_frequency_around_a_bare_stepper_is_refused).
    d = CountingDiagnostic()
    state = _simple_state(d)
    model = climt.build_column_model(
        state,
        timestep=timedelta(minutes=10),
        diagnostic_components=[sympl.UpdateFrequencyWrapper(d, timedelta(minutes=30))],
    )
    model.run(7)
    # 7 steps: 0..6 -> diag on 0, 3, 6 (3 calls)
    assert d.calls == 3


def test_time_differencing_enters_the_adams_bashforth_history():
    timestep = timedelta(minutes=10)
    base_state = climt.get_default_state(
        [climt.HuangCondensation()], grid_state=climt.get_grid(nx=1, ny=1, nz=25)
    )
    p = base_state["air_pressure"].to_units("Pa").values
    base_state["air_temperature"].values[...] = 288.0 * (p / 1e5) ** 0.19
    base_state["specific_humidity"].values[...] = 0.015 * (p / 1e5) ** 2.0

    wrapped_kwargs = {"tendency_components": [sympl.TimeDifferencingWrapper(climt.HuangCondensation())]}
    stepper_kwargs = {"steppers": [climt.HuangCondensation()]}

    model_wrapped = climt.build_column_model(base_state, timestep=timestep, **wrapped_kwargs)
    model_wrapped.run(5)
    expected_wrapped = sympl_loop(base_state, wrapped_kwargs, timestep, 5)
    _assert_state_matches(model_wrapped, expected_wrapped, rtol=1e-12, atol=0)

    model_stepper = climt.build_column_model(base_state, timestep=timestep, **stepper_kwargs)
    model_stepper.run(5)
    assert not np.allclose(
        model_wrapped.state["air_temperature"],
        model_stepper.state["air_temperature"],
        rtol=0,
        atol=1e-12,
    )


def test_supported_nested_wrappers_match_sympl():
    timestep = timedelta(minutes=10)
    base_state = climt.get_default_state(
        [climt.HuangCondensation(), climt.SimCloud(use_omega=False)],
        grid_state=climt.get_grid(nx=1, ny=1, nz=25),
    )
    p = base_state["air_pressure"].to_units("Pa").values
    base_state["air_temperature"].values[...] = 288.0 * (p / 1e5) ** 0.19
    base_state["specific_humidity"].values[...] = 0.015 * (p / 1e5) ** 2.0

    components = {
        "tendency_components": [
            sympl.UpdateFrequencyWrapper(
                sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
                timedelta(minutes=30),
            ),
            sympl.UpdateFrequencyWrapper(
                climt.DiagnosticAsTendency(climt.SimCloud(use_omega=False)),
                timedelta(minutes=20),
            ),
        ]
    }
    model = climt.build_column_model(base_state, timestep=timestep, **components)
    model.run(12)
    expected = sympl_loop(base_state, components, timestep, 12)
    _assert_state_matches(model, expected, rtol=1e-12, atol=0)


def test_interval_not_a_whole_number_of_steps_is_refused():
    c = CountingTendency()
    state = _simple_state(c)
    with pytest.raises(CompileError, match="UpdateFrequencyWrapper.*45 min"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=45),
            tendency_components=[sympl.UpdateFrequencyWrapper(c, timedelta(hours=1))],
        )


def test_scaling_wrapper_is_refused():
    c = CountingTendency()
    state = _simple_state(c)
    wrapped = sympl.ScalingWrapper(c, tendency_scale_factors={"air_temperature": 2.0})
    with pytest.raises(CompileError, match="ScalingWrapper"):
        climt.build_column_model(
            state, timestep=timedelta(minutes=10), tendency_components=[wrapped]
        )


def test_invalid_wrapper_nestings_and_groups_are_refused():
    tnd = CountingTendency()
    diag = CountingDiagnostic()
    stp = CountingStepper()
    state = _simple_state(tnd)

    with pytest.raises(CompileError, match="TimeDifferencingWrapper.*UpdateFrequencyWrapper"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            tendency_components=[
                sympl.TimeDifferencingWrapper(
                    sympl.UpdateFrequencyWrapper(stp, timedelta(minutes=20))
                )
            ],
        )

    with pytest.raises(CompileError, match="UpdateFrequencyWrapper"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            tendency_components=[
                sympl.UpdateFrequencyWrapper(
                    sympl.UpdateFrequencyWrapper(tnd, timedelta(minutes=20)),
                    timedelta(hours=1),
                )
            ],
        )

    with pytest.raises(CompileError, match="TimeDifferencingWrapper"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            tendency_components=[sympl.TimeDifferencingWrapper(tnd)],
        )

    with pytest.raises(CompileError, match="DiagnosticAsTendency"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            tendency_components=[climt.DiagnosticAsTendency(tnd)],
        )

    with pytest.raises(CompileError, match="diagnostic_components"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            diagnostic_components=[climt.DiagnosticAsTendency(diag)],
        )


def test_labels_and_translate_share_seen_counts():
    from climt._core.schedule import call_scheduled, labels, translate

    c1 = CountingTendency()
    c2 = CountingTendency()
    d = CountingDiagnostic()
    state = _simple_state(c1)

    wrapped = [
        sympl.UpdateFrequencyWrapper(c1, timedelta(minutes=20)),
        climt.DiagnosticAsTendency(d),
        c2,
    ]
    assert labels(wrapped) == ["CountingTendency", "CountingDiagnostic", "CountingTendency_2"]

    counts = {}
    first = translate([c1], "tendency_components", state, 600.0, seen_counts=counts)
    second = translate([c2], "tendency_components", state, 600.0, seen_counts=counts)
    assert first[0].label == "CountingTendency"
    assert second[0].label == "CountingTendency_2"

    raw = first[0].compiled.extract(state)
    tnd, diag_out = call_scheduled(first[0], raw, 600.0)
    np.testing.assert_allclose(tnd["air_temperature"], 1e-4)
    assert float(diag_out["count_diag"].item()) == 1.0


def test_time_differenced_output_not_in_inputs_uses_state_value():
    timestep = timedelta(minutes=10)
    stp = OutputNotInputStepper()
    state = climt.get_default_state(
        [stp, climt.GrayLongwaveRadiation()],
        grid_state=climt.get_grid(nx=1, ny=1, nz=5),
    )
    state["air_temperature"].values[...] = 280.0
    state["surface_temperature"].values[...] = 280.5

    kwargs = {"tendency_components": [sympl.TimeDifferencingWrapper(stp)]}
    model = climt.build_column_model(state, timestep=timestep, **kwargs)
    model.run(2)
    expected = sympl_loop(state, kwargs, timestep, 2)
    _assert_state_matches(model, expected, rtol=1e-12, atol=0)


def test_update_frequency_around_a_bare_stepper_is_refused():
    # On the steps it skips, the wrapper would write the cached outputs back and
    # reset the state to its value at the last update (sympl does the same).
    stp = CountingStepper()
    state = _simple_state(CountingTendency())
    with pytest.raises(CompileError, match="UpdateFrequencyWrapper around CountingStepper"):
        climt.build_column_model(
            state,
            timestep=timedelta(minutes=10),
            steppers=[sympl.UpdateFrequencyWrapper(stp, timedelta(hours=1))],
        )
