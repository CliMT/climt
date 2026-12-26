"""Tracers registered with ``sympl.register_tracer``, for components that mix every one of them.

sympl's ``uses_tracers`` hands a component the tracers without listing them in
``output_properties``, and ``TimeDifferencingWrapper`` (which runs a ``Stepper``
inside ``GFSDynamicalCore``) drops every output that is not listed. A component
that moves tracers therefore reads them when it is built, as ordinary inputs and
outputs or tendencies. The dynamics too need them registered before they are built.
"""
from sympl import get_tracer_unit_dict


def registered_tracer_properties(own, dims=('mid_levels', '*')):
    """Properties, on mid levels, of the registered tracers that are not in ``own``,
    the names the component handles itself (specific humidity)."""
    return {name: {'dims': list(dims), 'units': units}
            for name, units in get_tracer_unit_dict().items() if name not in own}


def check_no_later_tracers(component, moved=None):
    """Raise RuntimeError if a tracer was registered after ``component`` was built.

    ``moved`` are the names the component moves; by default all its inputs."""
    moved = component.input_properties if moved is None else moved
    late = sorted(registered_tracer_properties(moved))
    if late:
        raise RuntimeError(
            "{} does not move the tracer(s) {}: register tracers with "
            "sympl.register_tracer before building the component".format(
                type(component).__name__, ", ".join(late)))
