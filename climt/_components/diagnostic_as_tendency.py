from sympl import TendencyComponent


class DiagnosticAsTendency(TendencyComponent):
    """
    Wraps a DiagnosticComponent as a TendencyComponent with no tendencies.

    Some steppers, such as GFSDynamicalCore, accept only TendencyComponents.
    Wrapping a diagnostic (e.g. SimCloud, LagrangianPressureTendency or
    SurfaceSpecificHumidity) lets it run inside such a stepper; its
    diagnostics are added to the state and nothing is time-stepped.

    Example:
        >>> clouds = DiagnosticAsTendency(SimCloud())
    """

    input_properties = {}
    diagnostic_properties = {}
    tendency_properties = {}

    def __init__(self, component, **kwargs):
        """
        Args:
            component: the DiagnosticComponent to wrap.
        """
        self._component = component
        self.input_properties = component.input_properties
        self.diagnostic_properties = component.diagnostic_properties
        self.tendency_properties = {}
        super(DiagnosticAsTendency, self).__init__(**kwargs)

    def array_call(self, state):
        """Runs the wrapped component and returns (no tendencies, its diagnostics)."""
        return {}, self._component.array_call(state)
