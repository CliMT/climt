"""Helpers for components that run a user-supplied list of diagnostics."""

import numpy as np
from sympl import DataArray


def _copy_prop(prop):
    copied = dict(prop)
    if isinstance(copied.get("dims"), list):
        copied["dims"] = list(copied["dims"])
    return copied


def _units_agree(u1, u2):
    if u1 == u2:
        return True
    if u1 is None or u2 is None:
        return False
    try:
        converted = DataArray([0.0, 1.0], attrs={"units": u1}).to_units(u2)
    except Exception:
        return False
    return bool(np.allclose(converted.values, [0.0, 1.0], rtol=0.0, atol=1e-12))


def _dims_agree(d1, d2):
    if d1 is None or d2 is None:
        return d1 == d2
    return list(d1) == list(d2)


def _check_compatible(name, owner1, prop1, owner2, prop2):
    u1 = prop1.get("units")
    u2 = prop2.get("units")
    if not _units_agree(u1, u2):
        raise ValueError(
            f"Unit mismatch for {name!r}: {owner1} uses {u1!r}, "
            f"{owner2} uses {u2!r}"
        )
    d1 = prop1.get("dims")
    d2 = prop2.get("dims")
    if not _dims_agree(d1, d2):
        raise ValueError(
            f"Dims mismatch for {name!r}: {owner1} uses {d1!r}, "
            f"{owner2} uses {d2!r}"
        )


#: Quantities a list member may write although the parent also names them as
#: inputs: they are what the lists exist to supply. A member writing any
#: other parent input would remove it from the parent's inputs, so the parent
#: would no longer read the model's value of it.
LIST_SUPPLIED_QUANTITIES = frozenset({
    "surface_drag_coefficient_for_momentum_in_air",
    "surface_drag_coefficient_for_heat_in_air",
    "surface_roughness_length",
    "soil_porosity",
    "albedo_of_wet_soil",
    "soil_water_retention_exponent",
    "soil_hydraulic_conductivity_at_saturation",
    "soil_suction_at_saturation",
    "thermal_conductivity_of_soil",
    "density_of_soil",
    "heat_capacity_of_soil",
})


def merge_diagnostic_properties(own_inputs: dict, diagnostics: list,
                                parent_outputs: dict | None = None,
                                parent_name: str = "parent",
                                list_supplied=None) -> tuple[dict, dict]:
    """Merge ``own_inputs`` with the inputs and outputs of ``diagnostics``.

    Returns ``(inputs, exposed)`` where:
    - ``inputs`` contains ``own_inputs`` minus every quantity produced by the
      list, plus each component's inputs not produced by an earlier component
      in ``diagnostics``;
    - ``exposed`` is the union of all components' ``diagnostic_properties``.

    Raises ``ValueError`` (naming both components, or ``parent_name`` when the
    conflict is with ``own_inputs``) if two components write the same quantity,
    or if any producer/consumer or consumer/consumer pair disagrees on a
    quantity's units or dimensions. It also raises, naming the member and
    ``parent_name``, if a member writes a quantity the parent writes itself
    (a name in ``parent_outputs``, the parent's diagnostics and outputs), or
    one of the parent's inputs that is not in ``LIST_SUPPLIED_QUANTITIES``.
    """
    diagnostics = list(diagnostics)
    parent_outputs = parent_outputs or {}
    for comp in diagnostics:
        comp_name = type(comp).__name__
        for name in comp.diagnostic_properties:
            if name in parent_outputs:
                raise ValueError(
                    f"{comp_name} writes {name!r}, which {parent_name} writes "
                    "itself; two writers of one quantity"
                )
            if (list_supplied is not None and name in own_inputs
                    and name not in list_supplied):
                raise ValueError(
                    f"{comp_name} writes {name!r}, which is an input of "
                    f"{parent_name} that the list does not supply; it would "
                    "replace the model's value"
                )
    producers = {}
    exposed = {}
    consumers = {name: [(parent_name, prop)] for name, prop in own_inputs.items()}
    diag_inputs = {}
    produced_so_far = set()

    for comp in diagnostics:
        comp_name = type(comp).__name__
        for name, prop in comp.input_properties.items():
            consumers.setdefault(name, []).append((comp_name, prop))
            if name not in produced_so_far and name not in diag_inputs:
                diag_inputs[name] = _copy_prop(prop)
        for name, prop in comp.diagnostic_properties.items():
            if name in producers:
                prev_name, _ = producers[name]
                raise ValueError(
                    f"Duplicate diagnostic {name!r}: written by both "
                    f"{prev_name} and {comp_name}"
                )
            producers[name] = (comp_name, prop)
            exposed[name] = _copy_prop(prop)
            produced_so_far.add(name)

    for name, cons_list in consumers.items():
        if name in producers:
            prod_name, prod_prop = producers[name]
            for cons_name, cons_prop in cons_list:
                _check_compatible(name, prod_name, prod_prop, cons_name, cons_prop)
        first_name, first_prop = cons_list[0]
        for other_name, other_prop in cons_list[1:]:
            _check_compatible(name, first_name, first_prop, other_name, other_prop)

    inputs = {
        name: _copy_prop(prop)
        for name, prop in own_inputs.items()
        if name not in producers
    }
    for name, prop in diag_inputs.items():
        if name not in inputs:
            inputs[name] = prop

    return inputs, exposed


def run_diagnostics(diagnostics: list, raw_state: dict) -> dict:
    """Run ``diagnostics`` in order on ``raw_state``, returning all outputs.

    Does not mutate ``raw_state``.
    """
    working_state = dict(raw_state)
    outputs = {}
    for comp in diagnostics:
        diag = comp.array_call(working_state)
        working_state.update(diag)
        outputs.update(diag)
    return outputs
