import numpy as np
import pytest
from sympl import DiagnosticComponent

from climt._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)


def _make_component(name, inputs, diagnostics, fn=None):
    class _ToyComponent(DiagnosticComponent):
        input_properties = inputs
        diagnostic_properties = diagnostics

        def array_call(self, state):
            if fn is not None:
                return fn(state)
            return {k: np.zeros(1) for k in self.diagnostic_properties}

    _ToyComponent.__name__ = name
    _ToyComponent.__qualname__ = name
    return _ToyComponent()


class ToyA(DiagnosticComponent):
    input_properties = {"x": {"dims": ["*"], "units": "K"}}
    diagnostic_properties = {"y": {"dims": ["*"], "units": "K"}}

    def array_call(self, state):
        return {"y": state["x"] + 1.0}


class ToyB(DiagnosticComponent):
    input_properties = {"y": {"dims": ["*"], "units": "K"}}
    diagnostic_properties = {"z": {"dims": ["*"], "units": "K"}}

    def array_call(self, state):
        return {"z": state["y"] * 2.0}


def test_merge_chains():
    own_inputs = {"z": {"dims": ["*"], "units": "K"}}
    inputs, exposed = merge_diagnostic_properties(own_inputs, [ToyA(), ToyB()])
    assert set(inputs.keys()) == {"x"}
    assert inputs["x"] == {"dims": ["*"], "units": "K"}
    assert set(exposed.keys()) == {"y", "z"}
    assert exposed["y"] == {"dims": ["*"], "units": "K"}
    assert exposed["z"] == {"dims": ["*"], "units": "K"}


def test_merge_empty_list_keeps_inputs():
    own_inputs = {
        "a": {"dims": ["*"], "units": "K"},
        "b": {"dims": ["mid_levels", "*"], "units": "Pa"},
    }
    inputs, exposed = merge_diagnostic_properties(own_inputs, [])
    assert inputs == own_inputs
    assert inputs is not own_inputs
    assert exposed == {}


def test_merge_duplicate_writer_raises():
    other_a = _make_component(
        "OtherWriter",
        {"x": {"dims": ["*"], "units": "K"}},
        {"y": {"dims": ["*"], "units": "K"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [ToyA(), other_a])
    msg = str(excinfo.value)
    assert "ToyA" in msg
    assert "OtherWriter" in msg
    assert "y" in msg


def test_merge_unit_mismatch_raises():
    b_degc = _make_component(
        "ToyBDegC",
        {"y": {"dims": ["*"], "units": "degC"}},
        {"z": {"dims": ["*"], "units": "K"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [ToyA(), b_degc])
    msg = str(excinfo.value)
    assert "ToyA" in msg
    assert "ToyBDegC" in msg
    assert "y" in msg


def test_merge_scale_and_invalid_unit_mismatch_raises():
    a_meters = _make_component(
        "ProducerMeters",
        {"x": {"dims": ["*"], "units": "m"}},
        {"y": {"dims": ["*"], "units": "m"}},
    )
    b_km = _make_component(
        "ConsumerKm",
        {"y": {"dims": ["*"], "units": "km"}},
        {"z": {"dims": ["*"], "units": "m"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [a_meters, b_km])
    assert "ProducerMeters" in str(excinfo.value)
    assert "ConsumerKm" in str(excinfo.value)

    b_bogus = _make_component(
        "ConsumerBogus",
        {"y": {"dims": ["*"], "units": "not_a_real_unit"}},
        {"z": {"dims": ["*"], "units": "m"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [a_meters, b_bogus])
    assert "ProducerMeters" in str(excinfo.value)
    assert "ConsumerBogus" in str(excinfo.value)


def test_merge_parent_unit_mismatch_raises():
    own_inputs = {"z": {"dims": ["*"], "units": "degC"}}
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties(own_inputs, [ToyA(), ToyB()])
    msg = str(excinfo.value)
    assert "ToyB" in msg
    assert "parent" in msg
    assert "z" in msg


def test_merge_consumer_consumer_unit_mismatch_raises():
    c1 = _make_component(
        "ConsumerOne",
        {"x": {"dims": ["*"], "units": "K"}},
        {"y": {"dims": ["*"], "units": "K"}},
    )
    c2 = _make_component(
        "ConsumerTwo",
        {"x": {"dims": ["*"], "units": "degC"}},
        {"z": {"dims": ["*"], "units": "K"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [c1, c2])
    msg = str(excinfo.value)
    assert "ConsumerOne" in msg
    assert "ConsumerTwo" in msg
    assert "x" in msg

    own_inputs = {"x": {"dims": ["*"], "units": "degC"}}
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties(own_inputs, [c1])
    msg = str(excinfo.value)
    assert "parent" in msg
    assert "ConsumerOne" in msg
    assert "x" in msg


def test_merge_dims_mismatch_raises():
    b_2d = _make_component(
        "ToyB2D",
        {"y": {"dims": ["mid_levels", "*"], "units": "K"}},
        {"z": {"dims": ["*"], "units": "K"}},
    )
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties({}, [ToyA(), b_2d])
    msg = str(excinfo.value)
    assert "ToyA" in msg
    assert "ToyB2D" in msg
    assert "y" in msg

    own_inputs = {"z": {"dims": ["mid_levels", "*"], "units": "K"}}
    with pytest.raises(ValueError) as excinfo:
        merge_diagnostic_properties(own_inputs, [ToyA(), ToyB()])
    msg = str(excinfo.value)
    assert "ToyB" in msg
    assert "parent" in msg
    assert "z" in msg


def test_merge_equivalent_units_and_tuple_dims_agree():
    a_degk = _make_component(
        "ToyADegK",
        {"x": {"dims": ("*",), "units": "m s^-1"}},
        {"y": {"dims": ("*",), "units": "degK"}},
    )
    b_k = _make_component(
        "ToyBK",
        {"y": {"dims": ["*"], "units": "K"}},
        {"z": {"dims": ["*"], "units": "m/s"}},
    )
    own_inputs = {
        "x": {"dims": ["*"], "units": "m/s"},
        "z": {"dims": ("*",), "units": "m s^-1"},
    }
    inputs, exposed = merge_diagnostic_properties(own_inputs, [a_degk, b_k])
    assert set(inputs.keys()) == {"x"}
    assert set(exposed.keys()) == {"y", "z"}


def test_merge_does_not_mutate_property_dicts():
    own_inputs = {"z": {"dims": ["*"], "units": "K"}}
    a = ToyA()
    b = ToyB()
    own_snapshot = {"z": {"dims": ["*"], "units": "K"}}
    a_in_snapshot = dict(a.input_properties)
    a_diag_snapshot = dict(a.diagnostic_properties)

    inputs, exposed = merge_diagnostic_properties(own_inputs, [a, b])
    inputs["x"]["units"] = "mutated"
    inputs["x"]["dims"].append("extra")
    exposed["y"]["units"] = "mutated"

    assert own_inputs == own_snapshot
    assert a.input_properties == a_in_snapshot
    assert a.diagnostic_properties == a_diag_snapshot
    assert a.input_properties["x"]["units"] == "K"
    assert a.input_properties["x"]["dims"] == ["*"]
    assert a.diagnostic_properties["y"]["units"] == "K"


def test_run_in_order():
    arr = np.array([1.0, 2.0, 3.0])
    raw_state = {"x": arr}
    out = run_diagnostics([ToyA(), ToyB()], raw_state)
    assert set(raw_state.keys()) == {"x"}
    assert raw_state["x"] is arr
    np.testing.assert_allclose(out["y"], [2.0, 3.0, 4.0])
    np.testing.assert_allclose(out["z"], [4.0, 6.0, 8.0])


def test_run_empty_list():
    raw_state = {"x": np.array([1.0])}
    out = run_diagnostics([], raw_state)
    assert out == {}
    assert set(raw_state.keys()) == {"x"}


# ---- collisions between a list member and the parent ----------------------

def _writer(name, written):
    return _make_component(
        name, {}, {written: {"dims": ["*"], "units": "K"}},
    )


def test_member_writing_a_parent_diagnostic_raises():
    own_inputs = {"x": {"dims": ["*"], "units": "K"}}
    own_outputs = {"flux": {"dims": ["*"], "units": "K"}}
    with pytest.raises(ValueError) as err:
        merge_diagnostic_properties(
            own_inputs, [_writer("Intruder", "flux")],
            parent_outputs=own_outputs, parent_name="MyParent",
        )
    assert "Intruder" in str(err.value) and "MyParent" in str(err.value)
    assert "flux" in str(err.value)


def test_member_writing_a_parent_input_it_does_not_supply_raises():
    own_inputs = {"surface_temperature": {"dims": ["*"], "units": "K"}}
    with pytest.raises(ValueError) as err:
        merge_diagnostic_properties(
            own_inputs, [_writer("Intruder", "surface_temperature")],
            parent_name="MyParent", list_supplied=set(),
        )
    assert "Intruder" in str(err.value) and "MyParent" in str(err.value)


def test_member_may_supply_drag_and_soil_inputs():
    own_inputs = {
        "surface_drag_coefficient_for_heat_in_air":
            {"dims": ["*"], "units": "dimensionless"},
    }
    comp = _make_component(
        "Drag", {},
        {"surface_drag_coefficient_for_heat_in_air":
            {"dims": ["*"], "units": "dimensionless"}},
    )
    inputs, exposed = merge_diagnostic_properties(
        own_inputs, [comp], list_supplied=LIST_SUPPLIED_QUANTITIES)
    assert inputs == {}
    assert "surface_drag_coefficient_for_heat_in_air" in exposed


def test_empty_list_is_never_a_collision():
    own_inputs = {"surface_drag_coefficient_for_heat_in_air":
                  {"dims": ["*"], "units": "dimensionless"}}
    inputs, exposed = merge_diagnostic_properties(
        own_inputs, [], parent_outputs={"flux": {"dims": ["*"], "units": "K"}})
    assert set(inputs) == set(own_inputs) and exposed == {}


def test_parents_reject_a_member_colliding_with_them():
    import climt

    sensible = _writer("Intruder", "surface_upward_sensible_heat_flux")
    temperature = _writer("Intruder", "surface_temperature")
    for parent in (climt.SecondBEST, climt.StableBoundaryLayer,
                   climt.SimpleBoundaryLayer, climt.SimplePhysics):
        with pytest.raises(ValueError, match="Intruder"):
            parent(diagnostics=[sensible])
        with pytest.raises(ValueError, match="Intruder"):
            parent(diagnostics=[temperature])
    wind = _writer("Intruder", "eastward_wind_at_10m")
    with pytest.raises(ValueError, match="Intruder"):
        climt.SurfaceLayerDiagnostics(diagnostics=[wind])
    with pytest.raises(ValueError, match="Intruder"):
        climt.SurfaceLayerDiagnostics(
            diagnostics=[_writer("Intruder", "surface_temperature")])


def test_default_lists_construct():
    import climt

    for parent in (climt.SecondBEST, climt.StableBoundaryLayer,
                   climt.SimpleBoundaryLayer, climt.SimplePhysics,
                   climt.SurfaceLayerDiagnostics):
        parent()
        parent(diagnostics=[])
