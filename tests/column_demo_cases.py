"""Shared three-planet wrapped column demo builders for numba and JAX builder tests."""

import copy
from datetime import timedelta

import numpy as np
import sympl

import climt
from tests.jax_cases import CORK_TABLES, _PLANET_PROFILES


_SURFACE_TEMPERATURES = {
    "earth": 290.0,
    "trappist1e": 290.0,
    "titan": 92.0,
}

_SURFACE_PRESSURES = {
    "earth": 1e5,
    "trappist1e": 1e5,
    "titan": 1.467e5,
}


def _unwrap_component(component):
    inner = component
    while True:
        if isinstance(inner, sympl.UpdateFrequencyWrapper):
            inner = inner.component
        elif isinstance(inner, sympl.TimeDifferencingWrapper):
            inner = inner._implicit
        elif isinstance(inner, climt.DiagnosticAsTendency):
            inner = inner._component
        else:
            return inner


def demo_components(planet, cork=True, wrap_steppers=False):
    """Keyword arguments for ``build_column_model`` for the three-planet demo.

    ``HuangCondensation`` and ``StableBoundaryLayer`` are Steppers. In a column
    they step themselves after the Adams-Bashforth step (``steppers``), as
    ``examples/aquaplanet/run.py`` does: inside Adams-Bashforth their
    tendencies grow a 2-dt mode (TRAPPIST-1e reached q = -2 g/kg on day 32 at
    dt = 15 min). ``wrap_steppers=True`` wraps them in
    ``TimeDifferencingWrapper`` among the tendency components instead, as
    ``build_gcm`` requires, since GFS takes only tendencies.

    Call inside :func:`tests.jax_cases.planet(planet)`.
    """
    tendency_components = []
    if cork:
        lw_table, sw_table = CORK_TABLES[planet]
        tendency_components.extend([
            sympl.UpdateFrequencyWrapper(
                climt.CorkShortwaveRadiation(optics="correlated_k", table=sw_table),
                timedelta(hours=1),
            ),
            sympl.UpdateFrequencyWrapper(
                climt.CorkLongwaveRadiation(optics="correlated_k", table=lw_table),
                timedelta(hours=1),
            ),
        ])
    if wrap_steppers:
        tendency_components.extend([
            sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
            climt.EmanuelConvectionPython(),
            climt.DiagnosticAsTendency(climt.SimCloud(use_omega=False)),
            sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer()),
        ])
        return {"tendency_components": tendency_components}
    tendency_components.extend([
        climt.EmanuelConvectionPython(),
        climt.DiagnosticAsTendency(climt.SimCloud(use_omega=False)),
    ])
    return {
        "tendency_components": tendency_components,
        "steppers": [climt.HuangCondensation(), climt.StableBoundaryLayer()],
    }


def demo_state(planet, components, nz=25):
    """Build a 1x1 column state for the wrapped three-planet demo.

    Call inside :func:`tests.jax_cases.planet(planet)`.
    """
    cfg = _PLANET_PROFILES[planet]
    ps = _SURFACE_PRESSURES[planet]
    ts = _SURFACE_TEMPERATURES[planet]
    grid = climt.get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=ps)

    all_components = []
    for key in ("diagnostic_components", "tendency_components", "steppers"):
        all_components.extend(_unwrap_component(c) for c in components.get(key, ()))
    state = climt.get_default_state(all_components, grid_state=grid)

    p = np.asarray(state["air_pressure"].to_units("Pa").values, dtype=np.float64)
    x = p / ps
    t_floor = 70.0 if planet == "titan" else 200.0
    state["air_temperature"].values[...] = np.maximum(ts * (x ** cfg["exp"]), t_floor)
    state["specific_humidity"].values[...] = cfg["q0"] * (x ** cfg["q_exp"])
    state["surface_temperature"].values[...] = ts
    state["area_type"].values[...] = "sea"
    if "solar_zenith_angle" in state:
        state["solar_zenith_angle"].values[...] = np.deg2rad(60.0)
    if "flux_adjustment_for_earth_sun_distance" in state:
        state["flux_adjustment_for_earth_sun_distance"].values[...] = 0.5
    if "eastward_wind" in state:
        state["eastward_wind"].values[...] = 5.0
    return state


class PrecipitationOfTheStep:
    """What ``build_column_model`` does to the precipitation that tendency components report and
    ``sympl.AdamsBashforth`` does not: give it the weights of the tendencies, so that it is the
    water the air loses in the step. Call it on the diagnostics of every step."""

    names = ("convective_precipitation_rate", "stratiform_precipitation_rate",
             "precipitation_amount", "snowfall_amount")
    weights = ((1.0,), (1.5, -0.5), (23.0 / 12, -4.0 / 3, 5.0 / 12),
               (55.0 / 24, -59.0 / 24, 37.0 / 24, -3.0 / 8))

    def __init__(self, order):
        self._order = order
        self._history = []

    def __call__(self, diagnostics):
        now = {name: diagnostics[name].copy(deep=True) for name in self.names if name in diagnostics}
        self._history = [now] + self._history[:self._order - 1]
        for name in now:
            diagnostics[name] = now[name].copy(deep=True)
            diagnostics[name].values[...] = sum(
                w * past[name].values for w, past in zip(self.weights[len(self._history) - 1], self._history))
        return diagnostics


def sympl_loop(state, components, timestep, n_steps, surface=None):
    """Reference sympl loop matching ``examples/simcloud_test/amip_runs.py``.

    Runs diagnostics, ``AdamsBashforth(*tendency_components)``, steppers,
    gives the precipitation the weights of the tendencies
    (``PrecipitationOfTheStep``), resets prescribed fields, advances ``state["time"]``, then calls
    ``surface(state)`` if provided.
    """
    state = copy.deepcopy(state)
    if components.get("time_stepping", "adams_bashforth") == "euler":
        order = 1
    else:
        order = components.get("order", 3)
    diagnostic_components = components.get("diagnostic_components", ())
    tendency_components = components.get("tendency_components", ())
    steppers = components.get("steppers", ())
    time_stepper = sympl.AdamsBashforth(*tendency_components, order=order) if tendency_components else None
    precipitation = PrecipitationOfTheStep(order)
    prescribed = {
        name: state[name].values.copy()
        for name in components.get("prescribed", ())
    }
    for _ in range(n_steps):
        for diagnostic in diagnostic_components:
            state.update(diagnostic(state))
        if time_stepper is not None:
            diagnostics, state = time_stepper(state, timestep)
            state.update(precipitation(diagnostics))
        for stepper in steppers:
            diagnostics, new_state = stepper(state, timestep)
            state.update(diagnostics)
            state.update(new_state)
        for name, value in prescribed.items():
            state[name].values[:] = value
        state["time"] += timestep
        if surface is not None:
            state.update(surface(state))
    return state
