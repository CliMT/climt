"""The list form of ``CoupledSurface``: every surface model of a run behind one call.

``CoupledSurface([Surface(...), ...])`` builds a ``_MultiSurface``. The driver
calls it once per atmosphere step, after the dycore and the time advance::

    state.update(surface.prime(state, recompute=True))   # once, before the loop
    ...
    state["time"] += dt
    state.update(surface(state))

How the engine is organised (for the tasks that extend it):

- ``Surface`` is a plain, validated record of what the user asked for.
- ``_Entry`` holds what the engine keeps per surface: its resolved cell mask,
  the runner that calls its model, its running sums (``forcing``,
  ``returned``, ``window``), the boundary that ends its open window, and the
  fields of its last step. Every call adds to the sums of every surface; a
  surface steps when the call lands on its boundary (every call for
  ``interval=None``), and its sums are emptied after the merge.
- ``_DirectRunner`` calls a sympl component as is; ``_ColumnRunner`` steps a
  component that couples columns (``couples_columns = True``, as
  ``CodronOcean``) through ``build_column_model``. Both return the model's
  fields as ``_Field`` (array, dims, units), named as the model names them.
- One call is ``_window`` for each surface (does it step now, from when,
  for how long; every boundary error is raised here, before anything is
  added), ``_surface_humidity`` (step 1), ``_bulk_or_state_fluxes`` (step 2
  for ``fluxes="bulk"``/``"state"``), then for each surface ``_view`` and
  ``_accumulate`` (step 3), and on its boundary ``_model_view``, ``_fed`` and
  ``_step`` (the run and ``last_closure``; ``fluxes="model"`` surfaces report
  their fluxes here). Then ``_merge_fields`` and ``_merge_fluxes`` (step 4)
  and ``_account`` (``interface_residual``; the windows that ended close).
- Only surfaces that own at least one cell take part (``_active``); a
  surface that owns none is never run and returns nothing.
- A surface under another (``over=``, spec §5.6) is taken after it
  (``_order``). ``_pass_down`` replaces ``_accumulate`` for it: its sums are
  ``_PassedDown``, filled from what the surface over it reported in this
  call. Right after it steps, ``_adjust_below`` applies the upper model's
  corrections. Ownership, bulk fluxes and the flux merge see top surfaces
  only. ``_check_stack`` refuses what cannot work when the list is built.
"""
from collections import Counter
from datetime import timedelta

import numpy as np
import sympl
from sympl import DiagnosticComponent, ImplicitTendencyComponent, Stepper, TendencyComponent

from .._core.column_model import build_column_model
from .._core.diagnostic_lists import LIST_SUPPLIED_QUANTITIES, merge_diagnostic_properties
from .._core.surface_fluxes import (AIR_HUMIDITY_RESPONSE, AIR_TEMPERATURE_RESPONSE,
                                    LATENT_FLUX_CORRECTION, LATENT_FLUX_DERIVATIVE,
                                    SENSIBLE_FLUX_CORRECTION, SENSIBLE_FLUX_DERIVATIVE,
                                    bulk_flux_derivatives, bulk_fluxes,
                                    condensate_latent_heat_and_density,
                                    lowest_level_air_density, lowest_level_wind_speed)
from .codron_ocean.coupling import SurfaceForcingAccumulator
from .coupled_surface import (_Spec, _boundary_at_or_after, _canonical, _cell_areas,
                              _convert, _layer_closure, _mask_for)
from .surface_layer_diagnostics.drag import ConstantDrag
from .surface_specific_humidity import SurfaceSpecificHumidity

__all__ = ("Surface",)

SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
EVAPORATION = "evaporation_rate"
HUMIDITY = "surface_specific_humidity"
EVAPORATION_EFFICIENCY = "surface_evaporation_efficiency"
TEMPERATURE = "surface_temperature"
#: Defaults used by ``_base`` when the state lacks a field a surface reports
#: (fields not listed default to 0.0).
_FIELD_DEFAULTS = {EVAPORATION_EFFICIENCY: 1.0}
#: The values of ``CoupledSurface(..., surface_humidity=)``.
SURFACE_HUMIDITIES = ("saturation", "evaporation_efficiency")
TURBULENT_FLUXES = (SENSIBLE, LATENT)
#: Corrections a surface that couples its skin implicitly reports on its own cells.
#: Cells whose owner reports none get 0, not the state's value from an earlier step.
CORRECTIONS = (SENSIBLE_FLUX_CORRECTION, LATENT_FLUX_CORRECTION)
#: The fields step 2 gives each surface, with the units they are kept in.
FLUX_UNITS = {SENSIBLE: "W m^-2", LATENT: "W m^-2", EVAPORATION: "m s^-1"}
DRAG_COEFFICIENT = "surface_drag_coefficient_for_heat_in_air"
#: Fields the wrapper itself writes; model fields of these names are not merged.
_WRAPPER_FIELDS = tuple(FLUX_UNITS) + (HUMIDITY,)
FLUX_SOURCES = ("bulk", "model", "state", "implicit")
#: The air's implicit response to a surface flux (m^2 s kg^-1), reported by a boundary layer.
AIR_RESPONSE = "air_response_resistance_to_surface_flux"
#: Slopes of the turbulent fluxes in the surface temperature that a ``fluxes="implicit"``
#: surface is given with the fluxes, and the corrections it reports.
DERIVATIVES = (SENSIBLE_FLUX_DERIVATIVE, LATENT_FLUX_DERIVATIVE)
DERIVATIVE_UNITS = "W m^-2 K^-1"
#: Half-width of the centred difference of the saturation humidity, K (as in the surfaces
#: that linearise their own fluxes).
DQSAT_STEP = 0.01
#: The ``area_type`` a model sees on the cells it does not own (spec §5.4).
NOT_OWNED = "none"
NET = "surface_net_downward_heat_flux"
#: Atmospheric inputs a surface with an interval is stepped with as their mean over
#: the interval, if its model takes them itself: the radiative fluxes, the turbulent
#: fluxes and evaporation of step 2 and the precipitation rates. (The stresses are
#: forcing, averaged by the ``SurfaceForcingAccumulator``.) Every other input is
#: the state's value at the boundary, as in the one-surface form.
AVERAGED = (SurfaceForcingAccumulator.radiative_fields + tuple(FLUX_UNITS)
            + ("convective_precipitation_rate", "stratiform_precipitation_rate"))
EAST_STRESS = "surface_downward_eastward_stress"
NORTH_STRESS = "surface_downward_northward_stress"
FRESHWATER = "freshwater_flux_into_surface_below"
#: What a surface over another reports, and the forcing input of the surface under it that
#: each becomes (spec §5.6). Heat is required; the stresses come as a pair or not at all
#: (then the atmosphere's stress is passed down); freshwater is passed through when reported.
PASS_DOWN = {
    "heat_flux_into_surface_below": NET,
    "eastward_stress_on_surface_below": EAST_STRESS,
    "northward_stress_on_surface_below": NORTH_STRESS,
    FRESHWATER: FRESHWATER,
}
PASS_HEAT = "heat_flux_into_surface_below"
PASS_STRESSES = ("eastward_stress_on_surface_below", "northward_stress_on_surface_below")
#: The atmosphere's stress, passed down when the surface over another passes none.
#: One name: the stress on a surface is ``surface_downward_*_stress`` whichever
#: medium exerts it. In the state it is the atmosphere's; as the forcing of a
#: surface under another, it is what the surface above passes down.
ATMOSPHERE_STRESS = {EAST_STRESS: EAST_STRESS, NORTH_STRESS: NORTH_STRESS}
#: Units of every forcing field a model can be fed.
FORCING_UNITS = dict(SurfaceForcingAccumulator.mean_units, **{FRESHWATER: "m s^-1"})
#: The default ``state_names`` of a surface that another lies over: the surface over it
#: writes ``surface_temperature`` on the shared cells.
LOWER_STATE_NAMES = {TEMPERATURE: "sea_surface_temperature"}


class Surface(object):
    """One surface model of a ``CoupledSurface`` list, and the cells it owns.

    Args:
        model (sympl.Stepper or sympl.DiagnosticComponent): The surface model.
            A ``DiagnosticComponent`` (``DataOcean``) has its diagnostics
            replace the state's values on its cells. ``TendencyComponent``s
            (``SlabSurface``) are refused with ``TypeError``: no configuration
            needs one, and forward Euler over a coupling interval is better
            written as a ``Stepper``.
        where: The cells it owns. An ``area_type`` value; a tuple of them; a
            boolean array on the dims of the state's ``area_type``; or a
            callable ``state -> boolean array``, evaluated once, on the first
            call (``prime`` or ``__call__``), and kept.
        interval (datetime.timedelta or None): ``None`` steps the model every
            call, over the time since the last call. Otherwise a positive
            timedelta: boundaries fall on multiples of ``interval`` after
            2000-01-01 00:00, and the model steps over ``interval`` when a
            call lands on one, returning its last values in between (see
            ``CoupledSurface``). A
            ``fluxes="model"`` surface cannot have an interval longer than one
            call (``ValueError`` on the first call).
        fluxes (str): Where its turbulent fluxes come from (spec §5.3):
            ``"bulk"`` (the shared bulk formula, beta = 1), ``"model"`` (the
            model's own diagnostics ``surface_upward_sensible_heat_flux``,
            ``surface_upward_latent_heat_flux`` and, if reported,
            ``evaporation_rate``), ``"state"`` (the state's values), or
            ``"implicit"`` (for a surface that solves its skin with a given flux:
            ``SeaIce``, ``LandIce`` or ``ThicknessDistributionSeaIce`` built with
            ``implicit_surface_flux=True``, else ``ValueError``). ``"implicit"`` gives
            the model the bulk fluxes at the old surface temperature and their slopes
            in it (with the response R if the ``CoupledSurface`` has
            ``air_response=True``, and its drag list), and returns the flux the
            surface applied, the given flux plus the correction it reports. It needs
            ``interval=None``. A surface that reports the two corrections is accepted
            in no other mode (``ValueError``): nothing else would add them to the flux
            the air gets.
        prescribed (dict): ``{model input name: MonthlyClimatology}``; the
            field at the middle of the step replaces the state's. Not for the
            forcing the wrapper computes (``surface_net_downward_heat_flux``,
            the ``surface_downward_*_stress``) or a surface above passes down
            (``freshwater_flux_into_surface_below``): ``ValueError``.
        over (str or None): The ``name`` of a surface this one lies on top of
            (sea ice over the ocean, spec §5.6). It must cover exactly that
            surface's cells, and the order in the list does not matter. This
            surface is their top owner (surface temperature, albedos,
            fluxes), and its model must report
            ``heat_flux_into_surface_below`` (W m^-2, downward); it may also
            report ``eastward_stress_on_surface_below`` and
            ``northward_stress_on_surface_below`` (N m^-2, both or neither;
            without them the atmosphere's stress is passed down) and
            ``freshwater_flux_into_surface_below`` (m s^-1). These force the
            surface under it, as ``surface_net_downward_heat_flux``, the two
            ``surface_downward_*_stress`` and
            ``freshwater_flux_into_surface_below``. They must be means over
            the step the model reports them for.

            If its model has ``adjust_below(lower_outputs) ->
            (lower_corrections, own_updates)``, it is called once, right after
            each step of the surface under it (and so after this model's own
            step of the same call). ``lower_outputs`` is ``{state name:
            quantity}`` of that step, on the full grid. Both results are
            ``{state name: increment}``, arrays shaped like the field and in
            its units, and are added before the merge: the first to the lower
            surface's fields, the second to this surface's. One level of
            stacking is supported.
        name (str or None): Used in messages and ``last_closure``. Defaults to
            ``where`` for a string, ``"+".join(where)`` for a tuple, and
            ``"surface_<i>"`` (its place in the list) otherwise. Names must be
            unique within a ``CoupledSurface``, so of two surfaces on the same
            ``where`` (a stack) one needs a ``name``.
        state_names (dict or None): ``{model field name: state field name}``.
            The model reads and writes the state field under its own name; a
            renamed input the state lacks raises ``ValueError``. For a surface
            that another lies over, ``{"surface_temperature":
            "sea_surface_temperature"}`` is added unless given, and any other
            field it writes that the surface over it also writes must be
            renamed here (else ``ValueError``).
    """

    def __init__(self, model, where, interval=None, fluxes="bulk", prescribed=None,
                 over=None, name=None, state_names=None):
        if isinstance(model, (TendencyComponent, ImplicitTendencyComponent)):
            raise TypeError(
                "Surface: {} is a TendencyComponent; the list form of CoupledSurface "
                "takes a sympl Stepper or DiagnosticComponent".format(type(model).__name__))
        if not isinstance(model, (Stepper, DiagnosticComponent)):
            raise TypeError(
                "Surface: model must be a sympl Stepper or DiagnosticComponent, got "
                "{}".format(type(model).__name__))
        if isinstance(where, list):
            where = tuple(where)
        if isinstance(where, tuple):
            if not where or not all(isinstance(w, str) for w in where):
                raise TypeError(
                    "Surface: a tuple where must hold area_type strings, got {!r}".format(where))
        elif not (isinstance(where, str) or callable(where) or _is_bool_array(where)):
            raise TypeError(
                "Surface: where must be an area_type, a tuple of them, a boolean array or "
                "a callable, got {}".format(type(where).__name__))
        if interval is not None and (not isinstance(interval, timedelta)
                                     or interval <= timedelta(0)):
            raise ValueError(
                "Surface: interval must be None or a positive timedelta, "
                "got {!r}".format(interval))
        if fluxes not in FLUX_SOURCES:
            raise ValueError("Surface: fluxes must be one of {}, got {!r}".format(
                FLUX_SOURCES, fluxes))
        inputs = model.input_properties
        prescribed = dict(prescribed or {})
        for field in prescribed:
            if field not in inputs:
                raise ValueError("Surface: prescribed field {} is not an input of {}".format(
                    field, type(model).__name__))
            if field in FORCING_UNITS:
                raise ValueError(
                    "Surface: {} cannot be prescribed; CoupledSurface computes the forcing of "
                    "{} itself".format(field, type(model).__name__))
        if over is not None and not isinstance(over, str):
            raise TypeError("Surface: over must be the name of another Surface, got "
                            "{!r}".format(over))
        state_names = dict(state_names or {})
        if not all(isinstance(k, str) and isinstance(v, str) for k, v in state_names.items()):
            raise TypeError("Surface: state_names must map str to str")
        if fluxes == "implicit":
            _check_implicit_fluxes(model)
            if interval is not None:
                raise ValueError(
                    "Surface: fluxes='implicit' needs interval=None: the correction is the "
                    "slope times the skin change of one step, so the surface steps every call")
        if fluxes != "implicit":
            _check_no_corrections(model, fluxes)
        if fluxes == "model":
            _check_model_fluxes(model)
        else:
            _check_not_own_fluxes(model, fluxes)
        if name is None:
            if isinstance(where, str):
                name = where
            elif isinstance(where, tuple):
                name = "+".join(where)
        elif not isinstance(name, str):
            raise TypeError("Surface: name must be a str, got {!r}".format(name))
        self.model = model
        self.where = where
        self.interval = interval
        self.fluxes = fluxes
        self.prescribed = prescribed
        self.over = over
        self.name = name
        self.state_names = state_names

    def __repr__(self):
        return "Surface({}, name={!r}, fluxes={!r})".format(
            type(self.model).__name__, self.name, self.fluxes)


def _is_bool_array(where):
    array = np.asarray(getattr(where, "values", where))
    return array.dtype == bool and array.ndim > 0


def _check_model_fluxes(model):
    reported = set(model.diagnostic_properties) | set(getattr(model, "output_properties", {}))
    missing = [name for name in TURBULENT_FLUXES if name not in reported]
    if missing:
        raise ValueError(
            "Surface: fluxes='model' needs a model that reports {}; {} does not".format(
                " and ".join(missing), type(model).__name__))
    taken = [name for name in TURBULENT_FLUXES + tuple(SurfaceForcingAccumulator.mean_units)
             if name in model.input_properties]
    if taken:
        raise ValueError(
            "Surface: a fluxes='model' surface is stepped on the atmosphere itself, but {} "
            "takes {} as input".format(type(model).__name__, ", ".join(taken)))


def _check_implicit_fluxes(model):
    """A ``fluxes="implicit"`` surface takes the turbulent fluxes and their slopes as inputs
    and reports the two corrections (applied minus given)."""
    missing = [name for name in TURBULENT_FLUXES + DERIVATIVES
               if name not in model.input_properties]
    missing += [name for name in CORRECTIONS if name not in model.diagnostic_properties]
    if missing:
        raise ValueError(
            "Surface: fluxes='implicit' needs a surface that solves with a given flux, built "
            "with implicit_surface_flux=True (it takes {} and reports {}); {} lacks {}".format(
                ", ".join(TURBULENT_FLUXES + DERIVATIVES), ", ".join(CORRECTIONS),
                type(model).__name__, ", ".join(missing)))


def _check_no_corrections(model, fluxes):
    """A surface that reports the flux corrections solves with a given flux and applies a
    different one. Only ``fluxes="implicit"`` adds them to the flux the air is given; in the
    other modes nothing reads them, and the ice would apply more or less than the air gets."""
    reported = [name for name in CORRECTIONS if name in model.diagnostic_properties]
    if reported:
        raise ValueError(
            "Surface: {} reports {}, the difference between the flux it applied and the one it "
            "was given; only fluxes='implicit' returns the applied flux to the air (got "
            "fluxes={!r}). Use fluxes='implicit'".format(
                type(model).__name__, " and ".join(reported), fluxes))


def _check_not_own_fluxes(model, fluxes):
    """A model that computes its own turbulent fluxes (reports them, does not take them)
    must be ``fluxes="model"``: else the atmosphere would get other fluxes than the ones
    the model used, and energy and water would leak."""
    reported = set(model.diagnostic_properties) | set(getattr(model, "output_properties", {}))
    if (all(name in reported for name in TURBULENT_FLUXES)
            and not any(name in model.input_properties for name in TURBULENT_FLUXES)):
        raise ValueError(
            "Surface: {} computes its own turbulent fluxes, so it must be fluxes='model' "
            "(got fluxes={!r}): the atmosphere must get the fluxes the model used".format(
                type(model).__name__, fluxes))


def _kind(model):
    return "stepper" if isinstance(model, Stepper) else "diagnostic"


def _check_over(surfaces, names):
    """Check every ``over=``; return the names of the surfaces something lies over."""
    by_name = dict(zip(names, surfaces))
    targets = Counter(surface.over for surface in surfaces if surface.over is not None)
    crowded = sorted(name for name, n in targets.items() if n > 1)
    if crowded:
        raise ValueError("CoupledSurface: more than one surface lies over {}".format(
            ", ".join(repr(name) for name in crowded)))
    for surface, name in zip(surfaces, names):
        over = surface.over
        if over is None:
            continue
        if over == name:
            raise ValueError("CoupledSurface: surface {!r} lies over itself".format(name))
        if over not in by_name:
            raise ValueError(
                "CoupledSurface: surface {!r} lies over {!r}, which is not the name of a "
                "surface (names: {})".format(name, over, ", ".join(repr(n) for n in names)))
        if by_name[over].over is not None or name in targets:
            raise NotImplementedError(
                "CoupledSurface: surface {!r} lies over {!r}, and one of them is also over "
                "or under a third surface; only one level of stacking is supported".format(
                    name, over))
    return set(targets)


def _check_stack(upper, lower):
    """What a surface over another (``upper``) and the one under it must satisfy;
    sets ``upper.passed``."""
    where = "CoupledSurface: surface {!r} lies over {!r}".format(upper.name, lower.name)
    reported = upper.writes()

    def state_name(name):
        return upper.state_names.get(name, name)

    if state_name(PASS_HEAT) not in reported:
        raise ValueError("{}, but {} does not report {}, the heat it passes down".format(
            where, type(upper.model).__name__, PASS_HEAT))
    stresses = [state_name(name) in reported for name in PASS_STRESSES]
    if any(stresses) and not all(stresses):
        raise ValueError("{}: {} reports one of {} but not both".format(
            where, type(upper.model).__name__, " and ".join(PASS_STRESSES)))
    upper.passed = {forcing: state_name(name) for name, forcing in PASS_DOWN.items()
                    if state_name(name) in reported}
    if lower.surface.fluxes != "bulk":
        raise ValueError(
            "{}: {!r} is forced by what {!r} passes down, so fluxes={!r} does not apply to "
            "it".format(where, lower.name, upper.name, lower.surface.fluxes))
    atmospheric = [name for name in AVERAGED if name in lower.reads]
    if atmospheric:
        raise ValueError(
            "{}: {} takes {}, but the atmosphere's fields do not reach a surface under "
            "another; it is forced only through {}".format(
                where, type(lower.model).__name__, ", ".join(atmospheric),
                ", ".join(FORCING_UNITS)))
    if FRESHWATER in lower.forcing_names and FRESHWATER not in upper.passed:
        raise ValueError("{}: {} takes {}, which {} does not report".format(
            where, type(lower.model).__name__, FRESHWATER, type(upper.model).__name__))
    if lower.kind == "diagnostic" and lower.forcing_names:
        raise ValueError(
            "{}: a DiagnosticComponent under another surface cannot take {} (prime has "
            "nothing passed down to give it)".format(where, ", ".join(lower.forcing_names)))
    if upper.interval is not None:
        if lower.interval is None:
            raise ValueError(
                "{}: {!r} steps every {}, so {!r} under it needs an interval that is a "
                "multiple of that, not interval=None".format(
                    where, upper.name, upper.interval, lower.name))
        if lower.interval % upper.interval:
            raise ValueError(
                "{}: the interval of {!r} ({}) must be a multiple of the interval of {!r} "
                "({})".format(where, lower.name, lower.interval, upper.name, upper.interval))
    clash = sorted((upper.writes() & lower.writes()) - set(_WRAPPER_FIELDS))
    if clash:
        raise ValueError(
            "{}: both write {}; rename {!r}'s with state_names".format(
                where, ", ".join(clash), lower.name))


class _Field(object):
    """A model field: a NumPy array on ``dims`` in ``units``."""

    __slots__ = ("array", "dims", "units")

    def __init__(self, array, dims, units):
        self.array, self.dims, self.units = array, tuple(dims), units


class _DirectRunner(object):
    """Calls the sympl component itself: ``model(view, timestep)`` or ``model(view)``."""

    def __init__(self, model):
        self.model = model
        self.kind = _kind(model)
        properties = dict(model.diagnostic_properties)
        if self.kind == "stepper":
            properties.update(model.output_properties)
        self._properties = properties

    def run(self, view, timestep):
        backend = sympl.get_backend()
        if self.kind == "stepper":
            diagnostics, outputs = self.model(view, timestep)
            produced = dict(diagnostics)
            produced.update(outputs)       # outputs written after diagnostics, as sympl does
        else:
            produced = self.model(view)
        fields = {}
        for name, quantity in produced.items():
            dims = tuple(backend.get_dims(quantity))
            shape = tuple(backend.get_shape(quantity))
            units = self._properties[name]["units"]
            fields[name] = _Field(_canonical({name: quantity}, name, _Spec(dims, shape, units)),
                                  dims, units)
        return fields


class _ColumnRunner(object):
    """Steps a component that couples columns through ``build_column_model``.

    The column model is built on first use with the view as example state, and
    built again if the step length changes.
    """

    def __init__(self, model):
        self.model = model
        self.kind = _kind(model)
        self._column_model = None
        self._timestep = None
        self._names = None

    def run(self, view, timestep):
        if self._column_model is None or timestep != self._timestep:
            group = "steppers" if self.kind == "stepper" else "diagnostic_components"
            self._column_model = build_column_model(dict(view), timestep=timestep,
                                                    **{group: [self.model]})
            self._timestep = timestep
            produced = list(self.model.diagnostic_properties)
            if self.kind == "stepper":
                produced += list(self.model.output_properties)
            self._names = tuple(dict.fromkeys(
                name for name in produced if name in self._column_model.specs))
        column_model = self._column_model
        for name in self.model.input_properties:
            column_model.state[name] = _canonical(view, name, column_model.specs[name])
        column_model.time = view["time"]
        column_model.step()
        fields = {}
        for name in self._names:
            spec = column_model.specs[name]
            fields[name] = _Field(np.array(column_model.state[name]), spec.dims, spec.units)
        return fields


class _Entry(object):
    """What the engine keeps for one ``Surface``.

    Per coupling window (one call for ``interval=None``, else from one
    boundary to the next) it holds three running sums, all emptied after the
    surface steps:

    - ``forcing``: the net downward heat flux and stresses it is forced with
      (radiation from the state, its own turbulent fluxes). Its ``count`` is
      the number of calls in the window, so ``forcing.count == 0`` means
      "on a boundary".
    - ``returned``: the same sum, built from the turbulent fluxes the wrapper
      returned (``interface_residual``).
    - ``window``: ``{state name: sum}`` of the ``AVERAGED`` inputs its model
      takes itself (surfaces with an interval only).

    For a surface that another lies over (``below``), ``forcing`` and
    ``returned`` are ``_PassedDown`` sums instead: what the surface over it
    passed down, from that model's diagnostics and from the fields the wrapper
    returned.
    """

    def __init__(self, surface, name, below=False):
        self.surface = surface
        self.name = name
        self.model = surface.model
        self.interval = surface.interval
        self.kind = _kind(surface.model)
        self.mask = None                    # bool array on the dims of area_type
        couples = getattr(surface.model, "couples_columns", False)
        self.runner = _ColumnRunner(surface.model) if couples else _DirectRunner(surface.model)
        self.upper = None                   # the _Entry over this one
        self.lower = None                   # the _Entry under this one
        #: ``{lower forcing name: state name of the field this surface passes down}``
        self.passed = {}
        self.state_names = (dict(LOWER_STATE_NAMES, **surface.state_names) if below
                            else dict(surface.state_names))
        inputs = surface.model.input_properties
        self.reads = {self.state_names.get(name, name): name for name in inputs}
        if below:
            self.forcing = _PassedDown()
            self.returned = _PassedDown()
            self.forcing_names = tuple(name for name in FORCING_UNITS if name in inputs)
        else:
            self.forcing = SurfaceForcingAccumulator()
            self.returned = SurfaceForcingAccumulator()
            self.forcing_names = tuple(
                name for name in SurfaceForcingAccumulator.mean_units if name in inputs)
        self.averaged = {} if self.interval is None or surface.fluxes == "model" or below else {
            name: inputs[self.reads[name]]["units"] for name in AVERAGED if name in self.reads}
        self.window = {}                    # {state name: (sum array, _Spec)}
        self.window_end = None              # the boundary that ends the open window
        self.last = None                    # fields of the last step, under state names
        #: Area sum (W m^-2 times weight) of forcing less returned fluxes over the
        #: last completed window; None before the first.
        self.residual = None

    def empty_sums(self):
        """Close the open window: its running sums are empty, as on a boundary."""
        self.forcing.reset()
        self.returned.reset()
        self.window = {}

    def writes(self):
        """State names of every field its model reports."""
        names = list(self.model.diagnostic_properties)
        if self.kind == "stepper":
            names += list(self.model.output_properties)
        return {self.state_names.get(name, name) for name in names}


class _PassedDown(object):
    """Running sums of what a surface passes down to the surface under it.

    The ``SurfaceForcingAccumulator`` interface the engine uses: ``count`` is
    the number of calls in the lower surface's open window (``tick`` once per
    call, so ``count == 0`` means "on a boundary"), ``mean()`` returns
    ``{forcing name: array}`` and ``reset()`` empties it.

    The surface over another reports its pass-down when it steps, for the
    whole window it stepped over. So each field is added with a weight, the
    number of calls that window covers (1 for a surface stepped every call).
    The lower interval is a multiple of the upper one (``_check_stack``) and
    both count from 2000-01-01 00:00, so at the lower surface's boundary the weights
    of each field add up to ``count``. The mean is then the sum over its calls
    divided by their number, as for the atmosphere's forcing, with no lag of
    one upper window.
    """

    def __init__(self):
        self.reset()

    def reset(self):
        self.count = 0
        self._sums = {}

    def tick(self):
        self.count += 1

    def add(self, name, value, weight):
        self._sums[name] = self._sums.get(name, 0.0) + weight * np.asarray(value, dtype=float)

    def mean(self):
        if self.count == 0:
            raise ValueError("_PassedDown.mean() called before any call was added")
        return {name: total / self.count for name, total in self._sums.items()}


class _MultiSurface(object):
    """Every surface model of a run, each on its own cells, behind one call.

    Built by ``CoupledSurface([Surface(...), ...])``. Each call, after the
    dycore and the time advance (spec §5.2):

    1. ``surface_specific_humidity`` is computed from the state's
       ``surface_temperature`` (Huang saturation, ``SurfaceSpecificHumidity``).
       With ``surface_humidity="saturation"`` (default) that is the returned
       field and the one bulk/state surfaces see. With
       ``surface_humidity="evaporation_efficiency"`` and
       ``surface_evaporation_efficiency`` (β) in the state, step 1 mixes it as
       ``β * q_sat + (1 - β) * q_1`` (exact ``q_sat`` where ``β == 1``, exact
       ``q_1`` where ``β == 0``) for them and the returned field.
       ``fluxes="model"`` surfaces receive raw ``q_sat`` either way, so a model
       computing its own β does not apply it twice.
    2. The turbulent fluxes of each surface on its cells: the bulk formula on
       the lowest model level (``fluxes="bulk"``), or the state's values
       (``"state"``). ``minimum_wind_speed`` (m s^-1, default 0: none) is the least
       wind the bulk formula uses; a ``fluxes="model"`` surface takes its own keyword of
       that name.
    3. Each surface adds this call to its running sums, and steps if the
       call is on its boundary. A surface with ``interval=None`` steps every
       call, over the time since the last call or ``prime``. A surface with an
       interval steps when the call lands on a multiple of it after
       2000-01-01 00:00, over ``interval``, from the boundary before; a call that
       passes its boundary without landing on it, or jumps over one to land
       on a later one, raises ``ValueError`` naming it. A ``Stepper`` sees the
       time its step starts from, a ``DiagnosticComponent`` the time it ends,
       and ``prescribed`` fields are taken at the middle of the step. The
       model is run on its view: the state, with the fluxes of step 2 and the
       humidity of step 1 (both 0 off its cells), ``area_type`` set to
       ``"none"`` off its cells, and
       ``state_names`` applied. A model that takes
       ``surface_net_downward_heat_flux`` or the surface stresses gets their
       mean over the window from ``SurfaceForcingAccumulator`` (radiation from
       the state, the turbulent fluxes of step 2), 0 off its cells, and a
       ``ValueError`` if one is not finite on its cells. The radiative and
       turbulent fluxes, evaporation, stresses and precipitation rates a
       model takes itself (``AVERAGED``) are also their means over the
       window; every other input is the state's at the boundary. Between its
       boundaries a surface returns the fields of its last step. A
       ``fluxes="model"`` surface's fluxes are its diagnostics of this step.
    4. The return, merged by owner: ``surface_temperature``,
       ``surface_specific_humidity``, the two turbulent fluxes and
       ``evaporation_rate``, and every model output and diagnostic (renamed
       by ``state_names``). Each field is written on its owner's cells; other
       cells keep the state's values, or 0 for a field the state does not
       have (1.0 for ``surface_evaporation_efficiency``). A field without the horizontal dims (``land_ice_column_
       temperature``) is returned as its one model wrote it. Nothing returned
       aliases the state.

    The fluxes of step 2 come from the surface temperature before step 3, so
    the fluxes a model is stepped with are the fluxes the boundary layer
    applies over the next step (G2). A model that owns no cells is never run.

    A surface under another (``Surface(..., over=)``, e.g. the ocean under sea
    ice) is stepped after it in the same call. It takes no part in step 2: its
    forcing is the mean over its window of what the surface over it passed
    down, each value counting for the calls of the upper step that reported
    it. ``surface_temperature`` on the shared cells is the upper surface's,
    and the lower one keeps its own in the state as
    ``sea_surface_temperature``, which the caller must put in a fresh state.

    On the first call (``prime`` or ``__call__``) every cell must have
    exactly one owner (not counting surfaces under another), else
    ``ValueError`` names the cells' counts. Surface names must be unique
    (checked when built).

    ``prime(state, recompute=False)`` is called once before the loop.

    Every prognostic lives in the state, so the only thing a checkpoint can
    lose is the running sums. When ``state_on_boundary()`` is true they are
    all empty, and a new wrapper with ``prime(restored)`` (which returns the
    saved fluxes) continues bit for bit, and its calls return the same fields:
    until a surface with an interval first steps, it returns the values the
    state held at ``prime``.

    Attributes:
        last_closure (dict): ``{surface name: float or None}``, W m^-2: the
            one-surface form's heat-budget residual of the surface's last
            step, ``ρc (H1 ΔT1 + H2 ΔT2)/Δt − (F̄ + Q + floor)`` averaged over its
            cells with its own cell areas. None before its first step, and for
            a model without ``_params`` (density, heat capacity, layer depths)
            and two layer temperatures (``BucketHydrology``, ``LandIce``). The
            step itself, before any ``adjust_below`` correction.
        interface_residual (float or None): W m^-2. Over the last completed
            window of each surface (the last call, for ``interval=None``), the
            mean net downward heat flux it was forced with, less the same mean
            built from the turbulent fluxes the wrapper returned, on its
            cells; summed with weights (the state's ``cell_area``, else
            cos(latitude)) and divided by the weights of all cells. 0 up to
            round-off when the atmosphere gets what the surfaces were forced
            with (G2). It checks the wrapper, not the models: for a
            ``fluxes="model"`` surface both sides are the fluxes the model
            reports, so a model that reports one flux and steps on another is
            not detected. For a surface under another, the same difference between
            its forcing and the returned ``heat_flux_into_surface_below``;
            heat moved by ``adjust_below`` is not part of it. None until every
            surface that owns a cell has stepped.
    """

    def __init__(self, surfaces, diagnostics=None, surface_humidity="saturation",
                 air_response=False, minimum_wind_speed=0.0):
        self._air_response = bool(air_response)
        #: m s^-1; SurfaceCoupler reads it too.
        self._min_wind = float(minimum_wind_speed)
        if surface_humidity not in SURFACE_HUMIDITIES:
            raise ValueError("CoupledSurface: surface_humidity must be one of {}, got {!r}".format(
                SURFACE_HUMIDITIES, surface_humidity))
        self._mixed_humidity = surface_humidity == "evaporation_efficiency"
        surfaces = list(surfaces)
        if not surfaces:
            raise ValueError("CoupledSurface: give at least one Surface")
        for surface in surfaces:
            if not isinstance(surface, Surface):
                raise TypeError("CoupledSurface: the list must hold Surface objects, got "
                                "{}".format(type(surface).__name__))
        names = [surface.name if surface.name is not None else "surface_{}".format(i)
                 for i, surface in enumerate(surfaces)]
        duplicates = sorted(name for name, n in Counter(names).items() if n > 1)
        if duplicates:
            raise ValueError(
                "CoupledSurface: surface names must be unique; {} is used more than once "
                "(give name=)".format(", ".join(repr(name) for name in duplicates)))
        if self._air_response:
            # A "model" surface computes its own fluxes: only one that takes R (and the two
            # increments) as inputs uses the air's response, else air_response does nothing
            # for it and its flux is the response-free one.
            deaf = [name for surface, name in zip(surfaces, names)
                    if surface.fluxes == "model" and AIR_RESPONSE not in surface.model.input_properties]
            if deaf:
                raise ValueError(
                    "CoupledSurface: air_response=True has no effect on {}: a fluxes='model' "
                    "surface computes its own flux and takes R only if built with "
                    "air_response=True (SecondBEST, LandIceSurface). Build it so, or leave "
                    "CoupledSurface's air_response off".format(
                        ", ".join(repr(name) for name in deaf)))
        lowers = _check_over(surfaces, names)
        self._entries = [_Entry(surface, name, below=name in lowers)
                         for surface, name in zip(surfaces, names)]
        by_name = {entry.name: entry for entry in self._entries}
        for entry in self._entries:
            if entry.surface.over is not None:
                lower = by_name[entry.surface.over]
                entry.lower, lower.upper = lower, entry
                _check_stack(entry, lower)
        #: The order surfaces are taken in within a call: every surface over another
        #: before the one under it, so its pass-down of this call is there.
        self._order = ([entry for entry in self._entries if entry.upper is None]
                       + [entry for entry in self._entries if entry.upper is not None])
        #: Components that make the drag coefficient of the bulk fluxes (``None``:
        #: ``ConstantDrag()``; ``[]``: the state's own). Called on the state; their
        #: outputs are used and not returned, as the state may carry another component's.
        self._drag_diagnostics = ([ConstantDrag()] if diagnostics is None
                                  else list(diagnostics))
        # The same property check the list parents make: units and dims agree, no member
        # writes a field the wrapper returns itself or an input other than the drag.
        merge_diagnostic_properties(
            {DRAG_COEFFICIENT: {"dims": ["*"], "units": "dimensionless"}},
            self._drag_diagnostics,
            parent_outputs={name: {} for name in (
                TEMPERATURE, HUMIDITY, SENSIBLE, LATENT, EVAPORATION, EVAPORATION_EFFICIENCY)
                + CORRECTIONS},
            list_supplied=LIST_SUPPLIED_QUANTITIES, parent_name="CoupledSurface")
        self._humidity = SurfaceSpecificHumidity()
        self._area_dims = None
        self._area_shape = None
        self._weights = None
        self._last_time = None
        #: ``{surface name: W m^-2 or None}``: heat-budget residual of each
        #: surface's last step.
        self.last_closure = {name: None for name in names}
        #: W m^-2: forcing summed into the surfaces less the fluxes returned.
        self.interface_residual = None

    @property
    def surfaces(self):
        return tuple(entry.surface for entry in self._entries)

    def state_on_boundary(self):
        """True when no surface holds forcing: a checkpoint now restarts exactly."""
        return all(entry.forcing.count == 0 for entry in self._entries)

    # --- the two calls --------------------------------------------------------------------

    def prime(self, state, recompute=False):
        """The fields the atmosphere needs before its first step. Steps no ``Stepper``
        and empties every running sum, so ``state_on_boundary()`` is true after it, also
        when an earlier run of this wrapper stopped between boundaries.

        If ``recompute`` is False and the state holds both turbulent fluxes
        and ``surface_specific_humidity`` (a restart), returns copies of them
        (and of ``evaporation_rate``, if present), and no model is called.
        Otherwise (a fresh run, or a start file from another coupling)
        evaluates the ``DiagnosticComponent`` surfaces (``DataOcean``'s first
        SST), then computes steps 1, 2 and 4 of a call from the result. A
        ``fluxes="model"`` surface that is not a ``DiagnosticComponent`` is not
        run, so its cells keep the state's fluxes (0 if the state has none), as
        do a ``fluxes="state"`` surface's. A model input the state lacks is
        filled from the model's ``initial_fields(state)``, if it has that method
        (``LandIceSurface``), and returned with the rest. The model sees
        ``area_type`` as ``"none"`` off its cells there too. Fields the state has
        are kept, so a fresh state, which has every field but at its default, must
        be given the ``initial_fields`` by the caller first.

        The caller says which case it is: a fresh state from
        ``get_default_state`` already holds the flux fields, as zeros.
        """
        self._resolve(state)
        for entry in self._entries:
            entry.empty_sums()
        saved = TURBULENT_FLUXES + (HUMIDITY,)
        restored = not recompute and all(name in state for name in saved)
        # Not after a restart: a prognostic a checkpoint lost must not be reset silently.
        filled = {} if restored else self._missing_initial_fields(state)
        state = dict(state, **filled)
        # Between its boundaries a surface with an interval returns its last fields. Until
        # it steps, those are the state's: after a restart, what the continuous run's last
        # step put there.
        for entry in self._active():
            if entry.interval is not None:
                entry.last = self._from_state(state, entry)
        if restored:
            if EVAPORATION in state:
                saved += (EVAPORATION,)
            units = dict(FLUX_UNITS, **{HUMIDITY: "kg/kg"})
            out = {name: self._copy(state, name, units[name]) for name in saved}
            self._last_time = state["time"]
            return out
        produced = {}
        for entry in self._active():
            if entry.kind == "diagnostic":
                humidity_view = (self._saturation_humidity(state)
                                 if entry.surface.fluxes == "model" and HUMIDITY in entry.reads
                                 else None)
                view = self._view(state, entry, None, humidity_view)
                model_view = self._model_view(view, entry, state["time"], None)
                if entry.forcing_names:     # this instant's forcing; nothing is held
                    accumulator = SurfaceForcingAccumulator()   # (a top surface: _check_stack)
                    self._check_forcing(view, entry, accumulator)
                    with np.errstate(invalid="ignore", over="ignore"):
                        accumulator.add(view)
                    dims = sympl.get_backend().get_dims(
                        view[SurfaceForcingAccumulator.reference_field])
                    model_view.update(self._fed(entry, accumulator, dims))
                produced[entry.name] = entry.last = self._run(entry, model_view, None)
        fields = self._merge_fields(state, produced)
        working = dict(state)
        working.update(fields)
        q_sat = self._saturation_humidity(working)
        humidity = self._surface_humidity(working, q_sat=q_sat)
        fluxes = self._bulk_or_state_fluxes(working, humidity, q_sat, required=False)
        for entry in self._active():
            if entry.surface.fluxes == "model":
                fluxes[entry.name] = self._model_fluxes(working, entry, produced.get(entry.name))
        self._last_time = state["time"]
        fields.update(self._merge_fluxes(state, humidity, fluxes))
        return dict(filled, **fields)

    def _missing_initial_fields(self, state):
        """The model inputs ``state`` lacks, from the ``initial_fields`` of the models
        that have one, each given its own cells only (``area_type`` ``"none"`` elsewhere)."""
        filled = {}
        for entry in self._active():
            missing = [name for name in entry.reads if name not in state]
            if missing and hasattr(entry.model, "initial_fields"):
                view = self._view(state, entry, None, None)
                initial = {entry.state_names.get(name, name): field
                           for name, field in entry.model.initial_fields(view).items()}
                filled.update({name: initial[name] for name in missing if name in initial})
        return filled

    def __call__(self, state):
        time = state["time"]
        if self._last_time is None:
            raise ValueError(
                "CoupledSurface: call prime(state) once before the first call; it sets the "
                "time the first step starts from")
        timestep = time - self._last_time
        if timestep <= timedelta(0):
            raise ValueError(
                "CoupledSurface: state time {} did not advance since the last call ({}); "
                "surfaces {} cannot step".format(
                    time, self._last_time,
                    ", ".join(repr(entry.name) for entry in self._entries)))
        self._resolve(state)
        active = self._active()
        # Every boundary is checked before anything is added, so an error leaves no
        # surface with a partial sum.
        steps = {entry.name: self._window(entry, time, timestep) for entry in active}
        q_sat = self._saturation_humidity(state)
        humidity = self._surface_humidity(state, q_sat=q_sat)
        fluxes = self._bulk_or_state_fluxes(state, humidity, q_sat, required=True)
        produced = {}
        stepped = []
        calls = {}         # {name: calls of the window it stepped over}, for this call's steps
        for entry in active:            # a surface over another before the one under it
            start, length = steps[entry.name]
            if entry.upper is not None:
                self._pass_down(state, entry, produced.get(entry.upper.name),
                                calls.get(entry.upper.name))
                view = self._view(state, entry, None, None)
            elif entry.surface.fluxes != "model":
                view = self._view(state, entry, fluxes[entry.name], humidity)
                self._accumulate(view, entry)
            if length is None:          # between boundaries: its last values
                produced[entry.name] = entry.last or {}
                continue
            if entry.surface.fluxes == "model":
                view = self._view(state, entry, None, q_sat)
            model_view = self._model_view(view, entry, start, length)
            if entry.forcing_names:
                model_view.update(self._fed(entry, entry.forcing, self._area_dims))
            produced[entry.name] = entry.last = self._step(state, entry, model_view, length)
            if entry.surface.fluxes == "model":
                fluxes[entry.name] = self._model_fluxes(state, entry, produced[entry.name])
                self._accumulate(self._view(state, entry, fluxes[entry.name], humidity), entry)
            if entry.surface.fluxes == "implicit":
                # The surface applied the given flux plus its correction: that is what the
                # atmosphere gets, and what the forcing sum of this call holds.
                fluxes[entry.name] = self._applied_fluxes(entry, fluxes[entry.name],
                                                          produced[entry.name])
                entry.forcing.reset()
                self._accumulate(self._view(state, entry, fluxes[entry.name], humidity), entry)
            calls[entry.name] = entry.forcing.count
            if entry.upper is not None:
                self._adjust_below(entry, produced)
            stepped.append(entry)
        self._last_time = time
        out = self._merge_fields(state, produced)
        out.update(self._merge_fluxes(state, humidity, fluxes))
        self._account(state, out, active, stepped, calls)
        return out

    def _window(self, entry, time, timestep):
        """``(start, step length)`` of the step ``entry`` takes in this call, or
        ``(None, None)`` if this call is between its boundaries.

        A surface stepped every call steps over the time since the last call
        or ``prime``. A surface with an interval steps when the call lands on
        its boundary (a multiple of the interval after 2000-01-01 00:00), over the
        interval, from the boundary before (Ruling B); a run that starts
        between boundaries steps its first, partial window the same way, with
        the mean of the calls it has.
        """
        interval = entry.interval
        if interval is None:
            return self._last_time, timestep
        model_fluxes = entry.surface.fluxes == "model"
        if model_fluxes and interval > timestep:
            raise ValueError(
                "CoupledSurface: surface {!r}: fluxes='model' with an interval ({}) longer "
                "than one call ({}) is not supported; give it interval=None".format(
                    entry.name, interval, timestep))
        if entry.forcing.count == 0:
            entry.window_end = _boundary_at_or_after(time, interval)
            if self._last_time < entry.window_end - interval:
                # e.g. a 40-minute call against a 20-minute interval: one window cannot
                # stand for two.
                raise ValueError(
                    "CoupledSurface: surface {!r}: the call from {} to {} jumps over its "
                    "coupling boundary {}; the atmosphere timestep must divide "
                    "interval={}".format(entry.name, self._last_time, time,
                                         entry.window_end - interval, interval))
        elif time > entry.window_end:
            raise ValueError(
                "CoupledSurface: surface {!r}: time {} passed its coupling boundary {} "
                "without a call on it; the atmosphere timestep must divide interval={}".format(
                    entry.name, time, entry.window_end, interval))
        if time == entry.window_end:
            return time - interval, interval
        if model_fluxes:
            raise ValueError(
                "CoupledSurface: surface {!r}: fluxes='model' with an interval is stepped "
                "on every call, but time {} is not on its boundary {}; give it "
                "interval=None".format(entry.name, time, entry.window_end))
        return None, None

    # --- cells ---------------------------------------------------------------------------

    def _active(self):
        """Surfaces with a cell, every surface over another before the one under it."""
        return [entry for entry in self._order if entry.mask.any()]

    def _resolve(self, state):
        """Each surface's mask, and the ownership check; once, on the first call."""
        if self._area_dims is not None:
            return
        backend = sympl.get_backend()
        quantity = state["area_type"]
        area_dims = tuple(backend.get_dims(quantity))
        area = _area_values(quantity).astype(str)
        masks = {}
        for entry in self._entries:
            where = entry.surface.where
            if isinstance(where, str):
                mask = area == where
            elif isinstance(where, tuple):
                mask = np.isin(area, where)
            else:
                if callable(where):
                    where = where(state)
                mask = np.asarray(getattr(where, "values", where))
                if mask.dtype != bool or mask.shape != area.shape:
                    raise ValueError(
                        "CoupledSurface: surface {!r}: where must be a boolean array shaped "
                        "like area_type {}, got {} {}".format(
                            entry.name, area.shape, mask.dtype, mask.shape))
                mask = mask.copy()
            masks[entry.name] = mask
        # Top: no other surface lies over it (spec §5.1). Ownership is theirs alone.
        top = [entry for entry in self._entries if entry.upper is None]
        count = sum(masks[entry.name].astype(int) for entry in top)
        missing = count == 0
        if missing.any():
            kinds = Counter(area[missing])
            raise ValueError(
                "CoupledSurface: {} cells have no surface ({}); every cell needs exactly "
                "one".format(int(missing.sum()), ", ".join(
                    "area_type {!r}: {}".format(kind, n) for kind, n in sorted(kinds.items()))))
        shared = count > 1
        if shared.any():
            owners = Counter()
            for index in zip(*np.nonzero(shared)):
                owners[tuple(e.name for e in top if masks[e.name][index])] += 1
            raise ValueError(
                "CoupledSurface: {} cells are owned by more than one surface ({})".format(
                    int(shared.sum()), ", ".join(
                        "{}: {}".format(" and ".join(repr(n) for n in names), k)
                        for names, k in sorted(owners.items()))))
        for entry in self._entries:
            if entry.lower is not None:
                differ = masks[entry.name] != masks[entry.lower.name]
                if differ.any():
                    raise ValueError(
                        "CoupledSurface: surface {!r} lies over {!r} and must cover exactly "
                        "its cells; {} cells are in one of them only".format(
                            entry.name, entry.lower.name, int(differ.sum())))
        for entry in self._entries:
            entry.mask = masks[entry.name]
        self._area_dims = area_dims
        self._area_shape = area.shape
        try:            # the state's cell_area, else cos(latitude)
            self._weights = _cell_areas(None, state, area_dims, area.shape)
        except ValueError:     # no latitude axis on area_type's dims (columns)
            self._weights = np.ones(area.shape)

    def _spec(self, units):
        return _Spec(self._area_dims, self._area_shape, units)

    def _quantity(self, array, name, units):
        return sympl.get_backend().create_quantity(np.array(array), name=name, units=units,
                                                   dims=list(self._area_dims))

    # --- steps 1 and 2: humidity and fluxes ----------------------------------------------

    def _saturation_humidity(self, state):
        with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
            quantity = self._humidity(state)[HUMIDITY]
        return _canonical({HUMIDITY: quantity}, HUMIDITY, self._spec("kg/kg"))

    def _surface_humidity(self, state, q_sat=None):
        if q_sat is None:
            q_sat = self._saturation_humidity(state)
        if not self._mixed_humidity or EVAPORATION_EFFICIENCY not in state:
            return q_sat
        beta = _canonical(state, EVAPORATION_EFFICIENCY, self._spec("dimensionless"))
        if np.all(beta == 1.0):
            return q_sat
        # The state's q1 also with air_response=True: the field returned and the views are the
        # R = 0 scheme's, and the bulk fluxes with R do not use the mix (_bulk_or_state_fluxes).
        q_air = self._lowest(state, "specific_humidity", "kg/kg")
        with np.errstate(invalid="ignore", over="ignore"):
            mixed = beta * q_sat + (1.0 - beta) * q_air
        return np.where(beta == 1.0, q_sat, np.where(beta == 0.0, q_air, mixed))

    def _lowest(self, state, name, units):
        """``name`` on the lowest model level, on the dims of ``area_type``."""
        backend = sympl.get_backend()
        quantity = state[name]
        dims = tuple(backend.get_dims(quantity))
        lengths = dict(zip(dims, backend.get_shape(quantity)))
        vertical = [d for d in dims if d not in self._area_dims]
        if len(vertical) != 1:
            raise ValueError("CoupledSurface: {} must have one vertical dim, has dims "
                             "{}".format(name, dims))
        spec = _Spec((vertical[0],) + self._area_dims,
                     (lengths[vertical[0]],) + self._area_shape, units)
        return _canonical(state, name, spec)[0]

    def _bulk_or_state_fluxes(self, state, humidity, q_sat, required):
        """Step 2 for every top ``"bulk"`` and ``"state"`` surface, 0 off its cells. A
        surface under another exchanges nothing with the atmosphere. The bulk formula
        uses the state's ``surface_temperature``, which is the top owner's.

        ``humidity`` is step 1's surface humidity and ``q_sat`` the saturation humidity it was
        made from. With ``surface_humidity="evaporation_efficiency"``, beta in the state and the
        air's response R in use, the evaporation is the series form with beta,
        ``beta g (q_sat - q1*) / (1 + beta g R)`` (``bulk_fluxes(..., beta=beta)``), and its slope
        ``L beta g q_sat' / (1 + beta g R)``: the mix beta q_sat + (1 - beta) q1 taken at the
        air humidity the step ends with, q1 = q1* + R E. At a fixed point it reduces to the R = 0
        flux beta g (q_sat - q1). Otherwise (R = 0) it is the mix of step 1 with beta = 1, the
        same flux at R = 0, bit for bit as before R existed."""
        fluxes = {}
        air = None
        series_beta = self._series_beta(state)
        for entry in self._active():
            if entry.upper is not None:
                continue
            if entry.surface.fluxes in ("bulk", "implicit"):
                if air is None:
                    temperature = self._lowest(state, "air_temperature", "degK")
                    air = dict(
                        wind=lowest_level_wind_speed(
                            self._lowest(state, "northward_wind", "m s^-1"),
                            self._lowest(state, "eastward_wind", "m s^-1"),
                            minimum=self._min_wind),
                        temperature=temperature,
                        humidity=self._lowest(state, "specific_humidity", "kg/kg"),
                        density=lowest_level_air_density(
                            self._lowest(state, "air_pressure", "Pa"), temperature),
                        surface=_canonical(state, TEMPERATURE, self._spec("degK")))
                    # With air_response, the no-flux T1* and q1*: the lowest layer's values less
                    # what the flux it last applied added (the density stays the state's).
                    d_temperature, d_humidity = self._air_increments(state, required)
                    air["temperature"] = air["temperature"] - d_temperature
                    air["humidity"] = air["humidity"] - d_humidity
                drag = dict(state)
                for component in self._drag_diagnostics:
                    drag.update(component(drag))
                if DRAG_COEFFICIENT not in drag:
                    raise ValueError(
                        "CoupledSurface: surface {!r} takes the bulk fluxes, which need {}; the "
                        "state has none and diagnostics=[] makes none".format(
                            entry.name, DRAG_COEFFICIENT))
                # Cells off this surface may hold anything (NaN on land): masked below.
                coefficient = _canonical(drag, DRAG_COEFFICIENT, self._spec("dimensionless"))
                response = self._response(state, required)
                if series_beta is None:     # step 1's surface humidity, beta = 1
                    surface_humidity, beta = humidity, 1.0
                else:                       # q_sat, beta in series with R
                    surface_humidity, beta = q_sat, series_beta
                with np.errstate(invalid="ignore", over="ignore"):
                    bulk = bulk_fluxes(air["wind"], air["surface"], air["temperature"],
                                       surface_humidity, air["humidity"], air["density"],
                                       bulk_coefficient=coefficient, beta=beta,
                                       air_response=response)
                values = {SENSIBLE: bulk["sensible_heat_flux"], LATENT: bulk["latent_heat_flux"],
                          EVAPORATION: bulk["evaporation_rate"]}
                if entry.surface.fluxes == "implicit":
                    slope = self._saturation_slope(state)
                    if (series_beta is None and self._mixed_humidity
                            and EVAPORATION_EFFICIENCY in state):
                        # R = 0: the given latent flux is g (beta q_sat + (1 - beta) q1 - q1), so
                        # its slope in T_s carries beta too.
                        slope = slope * _canonical(state, EVAPORATION_EFFICIENCY,
                                                   self._spec("dimensionless"))
                    with np.errstate(invalid="ignore", over="ignore"):
                        values.update(zip(DERIVATIVES, bulk_flux_derivatives(
                            air["wind"], air["density"], slope,
                            bulk_coefficient=coefficient, beta=beta,
                            air_response=response)))
            elif entry.surface.fluxes == "state":
                if required:
                    missing = [name for name in TURBULENT_FLUXES if name not in state]
                    if missing:
                        raise ValueError(
                            "CoupledSurface: surface {!r} takes its fluxes from the state, "
                            "which has no {}".format(entry.name, ", ".join(missing)))
                values = self._state_fluxes(state)
            else:
                continue
            fluxes[entry.name] = self._owned_fluxes(entry, values)
        return fluxes

    def _series_beta(self, state):
        """beta on area_type's dims when the bulk fluxes take it in series with the air's
        response (``surface_humidity="evaporation_efficiency"``, beta in the state, and R in use:
        ``air_response=True`` and R in the state), else None."""
        if not (self._mixed_humidity and EVAPORATION_EFFICIENCY in state
                and self._air_response and AIR_RESPONSE in state):
            return None
        return _canonical(state, EVAPORATION_EFFICIENCY, self._spec("dimensionless"))

    def _response(self, state, required):
        """R on area_type's dims: the state's ``air_response_resistance_to_surface_flux`` with
        ``air_response=True`` (0 in ``prime``, which runs before any boundary layer has
        reported it), else 0.0, the bulk formula with the air held fixed."""
        if not self._air_response:
            return 0.0
        if AIR_RESPONSE not in state:
            if required:
                raise ValueError(
                    "CoupledSurface: air_response=True needs the state's {}, which a boundary "
                    "layer built with report_air_response=True reports".format(AIR_RESPONSE))
            return 0.0
        return _canonical(state, AIR_RESPONSE, self._spec("m^2 s kg^-1"))

    def _air_increments(self, state, required):
        """``(dT1, dq1)`` on area_type's dims: the boundary layer's
        ``air_temperature_response_to_surface_flux`` (K) and
        ``specific_humidity_response_to_surface_flux`` (kg kg^-1), what the flux it last
        applied added to the lowest layer. 0.0 each without ``air_response=True``, and 0.0
        when R itself is absent (``prime``, before any boundary layer has run). A state that
        has R but lacks an increment is refused."""
        if not self._air_response or AIR_RESPONSE not in state:
            return 0.0, 0.0
        missing = [name for name in (AIR_TEMPERATURE_RESPONSE, AIR_HUMIDITY_RESPONSE)
                   if name not in state]
        if missing:
            raise ValueError(
                "CoupledSurface: air_response=True found {} in the state but not {}; a boundary "
                "layer built with report_air_response=True reports all three".format(
                    AIR_RESPONSE, " or ".join(missing)))
        return (_canonical(state, AIR_TEMPERATURE_RESPONSE, self._spec("degK")),
                _canonical(state, AIR_HUMIDITY_RESPONSE, self._spec("kg/kg")))

    def _saturation_slope(self, state):
        """d q_sat / dT at the state's surface temperature, kg kg^-1 K^-1: the centred
        difference of ``SurfaceSpecificHumidity``."""
        temperature = _canonical(state, TEMPERATURE, self._spec("degK"))
        shifted = []
        for delta in (DQSAT_STEP, -DQSAT_STEP):
            moved = dict(state)
            moved[TEMPERATURE] = self._quantity(temperature + delta, TEMPERATURE, "degK")
            shifted.append(self._saturation_humidity(moved))
        return (shifted[0] - shifted[1]) / (2.0 * DQSAT_STEP)

    def _applied_fluxes(self, entry, given, fields):
        """What a ``fluxes="implicit"`` surface applied: its given fluxes plus the corrections
        it reported (applied minus given, upward positive), with the evaporation of the
        applied latent flux."""
        applied = dict(given)
        for name, correction in zip(TURBULENT_FLUXES, CORRECTIONS):
            field = fields[correction]
            applied[name] = given[name] + np.where(entry.mask, _convert(
                correction, field.array, field.dims, field.units, self._spec("W m^-2")), 0.0)
        latent_heat, liquid_density = condensate_latent_heat_and_density()
        applied[EVAPORATION] = given[EVAPORATION] + (
            applied[LATENT] - given[LATENT]) / (latent_heat * liquid_density)
        return applied

    def _state_fluxes(self, state):
        return {name: (_canonical(state, name, self._spec(units)) if name in state
                       else np.zeros(self._area_shape))
                for name, units in FLUX_UNITS.items()}

    def _model_fluxes(self, state, entry, fields):
        """A ``fluxes="model"`` surface's fluxes: its diagnostics, or the state's if it
        was not run (``prime``)."""
        values = self._state_fluxes(state)
        if fields is not None:
            for name, units in FLUX_UNITS.items():
                if name in fields:
                    field = fields[name]
                    values[name] = _convert(name, field.array, field.dims, field.units,
                                            self._spec(units))
        return self._owned_fluxes(entry, values)

    def _owned_fluxes(self, entry, values):
        out = {}
        for name, value in values.items():
            bad = entry.mask & ~np.isfinite(value)
            if bad.any():
                raise ValueError(
                    "CoupledSurface: {} is not finite on {} cells of surface {!r} "
                    "(fluxes={!r})".format(name, int(bad.sum()), entry.name,
                                           entry.surface.fluxes))
            out[name] = np.where(entry.mask, value, 0.0)
        return out

    # --- step 3: the view and the run -----------------------------------------------------

    def _view(self, state, entry, fluxes, humidity):
        """The state as ``entry`` sees it, under the state's names: ``area_type``
        ``"none"`` off its cells, and the fluxes of step 2 and the humidity of
        step 1, if given (both 0 off its cells)."""
        view = dict(state)
        view["area_type"] = self._area_view(state["area_type"], entry.mask)
        if humidity is not None:
            view[HUMIDITY] = self._quantity(np.where(entry.mask, humidity, 0.0), HUMIDITY,
                                            "kg/kg")
        if fluxes is not None:
            for name, units in FLUX_UNITS.items():
                view[name] = self._quantity(fluxes[name], name, units)
            for name in DERIVATIVES:        # only a fluxes="implicit" surface is given them
                if name in fluxes:
                    view[name] = self._quantity(fluxes[name], name, DERIVATIVE_UNITS)
        return view

    def _model_view(self, view, entry, start, timestep):
        """What ``entry``'s model is run on, under the model's own names.

        The step runs from ``start`` over ``timestep`` (None in ``prime``: no
        step). A ``Stepper`` sees the time its step starts from, a
        ``DiagnosticComponent`` the time the step ends; prescribed fields are
        taken at the middle of the step. The ``AVERAGED`` inputs a surface with
        an interval takes are their means over the window. The forcing fields
        are added by the caller (``_fed``).
        """
        view = dict(view)
        end = start if timestep is None else start + timestep
        view["time"] = start if entry.kind == "stepper" else end
        if entry.window:
            count = entry.forcing.count
            for name, (total, spec) in entry.window.items():
                view[name] = sympl.get_backend().create_quantity(
                    total / count, name=name, units=spec.units, dims=list(spec.dims))
        model_view = dict(view)
        for model_name, state_name in entry.state_names.items():
            if state_name in view:
                model_view[model_name] = view[state_name]
            elif (model_name in entry.model.input_properties
                  and model_name not in entry.surface.prescribed):
                # Else the model would read the state's field of its own name (for an
                # ocean under ice, the ice's skin temperature).
                raise ValueError(
                    "CoupledSurface: surface {!r} reads {} from the state's {}, which the "
                    "state does not hold".format(entry.name, model_name, state_name))
        if entry.surface.prescribed:
            middle = start if timestep is None else start + timestep / 2
            model_view.update(self._prescribed(view, entry, middle))
        return model_view

    def _area_view(self, quantity, mask):
        raw = _area_values(quantity)
        fill = NOT_OWNED.encode() if raw.dtype.kind == "S" else NOT_OWNED
        return sympl.get_backend().create_quantity(
            np.where(mask, raw, fill), name="area_type", units="dimensionless",
            dims=list(self._area_dims))

    # --- step 3: running sums, forcing and the step ---------------------------------------

    def _check_forcing(self, view, entry, accumulator):
        missing = [name for name in accumulator.required_fields() if name not in view]
        if missing:
            raise ValueError(
                "CoupledSurface: surface {!r} needs {} to force {}".format(
                    entry.name, ", ".join(missing), type(entry.model).__name__))

    def _accumulate(self, view, entry):
        """Add this call to the entry's running sums (``view`` holds its fluxes)."""
        if entry.forcing_names:
            self._check_forcing(view, entry, entry.forcing)
        with np.errstate(invalid="ignore", over="ignore"):
            entry.forcing.add(self._complete(view, entry.forcing))
        backend = sympl.get_backend()
        for name, units in entry.averaged.items():
            if name not in view:       # the model raises its own missing-input error
                continue
            spec = _Spec(backend.get_dims(view[name]), backend.get_shape(view[name]), units)
            value = _canonical(view, name, spec)
            if name in entry.window:
                with np.errstate(invalid="ignore", over="ignore"):
                    value = entry.window[name][0] + value
            entry.window[name] = (value, spec)

    def _complete(self, view, accumulator):
        """``view`` with 0 for any radiative flux or stress it lacks.

        A state can lack them only for a model that does not take the forcing
        (else ``_check_forcing`` raised). Its sums then serve only
        ``interface_residual``, where these fields cancel between ``forcing``
        and ``returned``.
        """
        missing = [name for name in accumulator.required_fields() if name not in view]
        if not missing:
            return view
        view = dict(view)
        for name in missing:
            if name in SurfaceForcingAccumulator.radiative_fields:
                view[name] = sympl.get_backend().create_quantity(
                    np.zeros((1,) + self._area_shape), name=name, units="W m^-2",
                    dims=["interface_levels"] + list(self._area_dims))
            else:
                view[name] = self._quantity(np.zeros(self._area_shape), name, "N m^-2")
        return view

    def _pass_down(self, state, entry, upper_fields, upper_calls):
        """Add this call to the sums of ``entry``, a surface under another.

        When the surface over it stepped in this call (``upper_calls`` is the
        number of calls its step covered), each field it passes down is added
        with that weight. The atmosphere's stress is added every call for a
        stress it does not pass down. Every field is 0 off the entry's cells.
        """
        upper = entry.upper
        entry.forcing.tick()
        with np.errstate(invalid="ignore", over="ignore"):
            if upper_calls:
                for name, field_name in upper.passed.items():
                    if field_name not in upper_fields:
                        raise ValueError(
                            "CoupledSurface: surface {!r} did not return {}, which it passes "
                            "down to {!r}".format(upper.name, field_name, entry.name))
                    field = upper_fields[field_name]
                    value = _convert(field_name, field.array, field.dims, field.units,
                                     self._spec(FORCING_UNITS[name]))
                    entry.forcing.add(name, np.where(entry.mask, value, 0.0), upper_calls)
            for name, atmosphere in ATMOSPHERE_STRESS.items():
                if name in upper.passed:
                    continue
                if atmosphere in state:
                    value = _canonical(state, atmosphere, self._spec("N m^-2"))
                elif name in entry.forcing_names:
                    raise ValueError(
                        "CoupledSurface: surface {!r} needs {} to force {}, as {!r} passes "
                        "no stress down".format(entry.name, atmosphere,
                                                type(entry.model).__name__, upper.name))
                else:
                    value = np.zeros(self._area_shape)
                entry.forcing.add(name, np.where(entry.mask, value, 0.0), 1)

    def _adjust_below(self, lower, produced):
        """Call ``adjust_below`` of the model over ``lower``, if it has one, on the step
        ``lower`` just took, and add both results once."""
        upper = lower.upper
        adjust = getattr(upper.model, "adjust_below", None)
        if adjust is None:
            return
        backend = sympl.get_backend()
        outputs = {name: backend.create_quantity(np.array(field.array), name=name,
                                                 units=field.units, dims=list(field.dims))
                   for name, field in produced[lower.name].items()}
        corrections, updates = adjust(outputs)
        lower.last = produced[lower.name] = self._incremented(
            lower, produced[lower.name], corrections, "lower_corrections")
        upper.last = produced[upper.name] = self._incremented(
            upper, produced.get(upper.name) or {}, updates, "own_updates")

    @staticmethod
    def _incremented(entry, fields, increments, what):
        """``fields`` with ``increments`` ({state name: array on the field's dims, in its
        units}) added."""
        out = dict(fields)
        for name, increment in dict(increments or {}).items():
            if name not in out:
                raise ValueError(
                    "CoupledSurface: adjust_below of {!r} returned {} for {}, which "
                    "surface {!r} did not write in this step".format(
                        entry.upper.name if what == "lower_corrections" else entry.name,
                        what, name, entry.name))
            field = out[name]
            delta = np.asarray(increment, dtype=float)
            if delta.shape not in ((), field.array.shape):
                raise ValueError(
                    "CoupledSurface: adjust_below returned {} for {} shaped {}; {} is "
                    "{} on {}".format(what, name, delta.shape, name, field.array.shape,
                                      field.dims))
            out[name] = _Field(field.array + delta, field.dims, field.units)
        return out

    def _from_state(self, state, entry):
        """The state's values of every field ``entry``'s model reports, as its fields."""
        backend = sympl.get_backend()
        properties = dict(entry.model.diagnostic_properties)
        if entry.kind == "stepper":
            properties.update(entry.model.output_properties)
        fields = {}
        for model_name, prop in properties.items():
            name = entry.state_names.get(model_name, model_name)
            if name in state:
                dims = tuple(backend.get_dims(state[name]))
                spec = _Spec(dims, backend.get_shape(state[name]), prop["units"])
                fields[name] = _Field(_canonical(state, name, spec), dims, prop["units"])
        return fields

    def _fed(self, entry, accumulator, dims):
        """The mean forcing of ``accumulator`` (its arrays on ``dims``), 0 off the
        entry's cells."""
        with np.errstate(invalid="ignore", over="ignore"):
            mean = accumulator.mean()
        out = {}
        for name in entry.forcing_names:
            units = FORCING_UNITS[name]
            value = _convert(name, mean[name], dims, units, self._spec(units))
            out[name] = self._quantity(self._owned(entry, name, value), name, units)
        return out

    def _prescribed(self, state, entry, time):
        out = {}
        for name, climatology in entry.surface.prescribed.items():
            value = _convert(name, climatology(time, state), ("lat", "lon"), climatology.units,
                             self._spec(climatology.units))
            out[name] = self._quantity(self._owned(entry, name, value), name,
                                       climatology.units)
        return out

    def _owned(self, entry, name, value):
        bad = entry.mask & ~np.isfinite(value)
        if bad.any():
            raise ValueError("CoupledSurface: {} is not finite on {} cells of surface "
                             "{!r}".format(name, int(bad.sum()), entry.name))
        return np.where(entry.mask, value, 0.0)

    def _run(self, entry, view, timestep):
        """Run the model; its fields under the state's names."""
        return self._renamed(entry, entry.runner.run(view, timestep))

    def _step(self, state, entry, model_view, timestep):
        """Run the model over ``timestep`` and set its ``last_closure``."""
        fields = entry.runner.run(model_view, timestep)
        self.last_closure[entry.name] = self._closure(state, entry, model_view, fields,
                                                      timestep)
        return self._renamed(entry, fields)

    def _renamed(self, entry, fields):
        rename = entry.state_names
        return {rename.get(name, name): field for name, field in fields.items()}

    def _closure(self, state, entry, model_view, fields, timestep):
        """The one-surface form's heat-budget residual of this step, W m^-2, on the
        entry's cells; None for a model without ``_params`` or the two layer
        temperatures and ``surface_net_downward_heat_flux``. Fields are read
        under the model's names: its inputs from ``model_view``, its outputs and
        diagnostics from ``fields``."""
        params = getattr(entry.model, "_params", None)
        layers = (TEMPERATURE, "deep_ocean_temperature")
        inputs = entry.model.input_properties
        if params is None or NET not in inputs or any(
                name not in inputs or name not in fields for name in layers):
            return None
        dims, shape = fields[TEMPERATURE].dims, fields[TEMPERATURE].array.shape
        units = {TEMPERATURE: "degK", "deep_ocean_temperature": "degK"}

        def after(name):
            spec = _Spec(dims, shape, units.get(name, "W m^-2"))
            if name in fields:
                field = fields[name]
                return _convert(name, field.array, field.dims, field.units, spec)
            if name in inputs and name in model_view:
                return np.asarray(_canonical(model_view, name, spec), dtype=np.float64)
            return None

        before = {name: np.asarray(_canonical(model_view, name, _Spec(dims, shape, "degK")),
                                   dtype=np.float64) for name in layers}
        mask = _mask_for(entry.mask, self._area_dims, dims)
        mask = np.ones(shape, bool) if mask is None else np.broadcast_to(mask, shape)
        weights = _cell_areas(entry.model, state, dims, shape)
        return _layer_closure(params, before, after, mask, weights, timestep.total_seconds())

    # --- after the merge: interface residual ----------------------------------------------

    def _account(self, state, out, active, stepped, calls):
        """Add the returned fluxes to each surface's ``returned`` sum; close the windows
        of the surfaces that stepped, and update ``interface_residual``.

        For a surface under another, the returned side is the heat the surface
        over it reported passing down, as the wrapper returned it, with the
        weights of ``_pass_down``."""
        view = dict(state)
        for name in TURBULENT_FLUXES:      # on area_type's dims, as in the forcing views
            view[name] = self._quantity(_canonical(out, name, self._spec("W m^-2")), name,
                                        "W m^-2")
        for entry in active:
            with np.errstate(invalid="ignore", over="ignore"):
                if entry.upper is None:
                    entry.returned.add(self._complete(view, entry.returned))
                    continue
                entry.returned.tick()
                upper_calls = calls.get(entry.upper.name)
                if upper_calls:
                    heat = _canonical(out, entry.upper.passed[NET], self._spec("W m^-2"))
                    entry.returned.add(NET, np.where(entry.mask, heat, 0.0), upper_calls)
        for entry in stepped:
            forced = self._heat_mean(entry.forcing)
            returned = self._heat_mean(entry.returned)
            weights = np.where(entry.mask, self._weights, 0.0)
            # np.where, not weights * difference: off-cell values may be NaN.
            entry.residual = float(np.sum(weights * np.where(entry.mask, forced - returned,
                                                             0.0)))
            entry.empty_sums()
        if stepped and all(entry.residual is not None for entry in active):
            self.interface_residual = (sum(entry.residual for entry in active)
                                       / float(np.sum(self._weights)))

    @staticmethod
    def _heat_mean(accumulator):
        """The mean net downward heat flux of ``accumulator``. Every view added to it
        holds the turbulent fluxes on area_type's dims, so the mean is on them too."""
        with np.errstate(invalid="ignore", over="ignore"):
            return accumulator.mean()[NET]

    # --- step 4: the merge ----------------------------------------------------------------

    def _target(self, state, name, units, dims, shape):
        """Dims and shape of the state's field if it has one, else ``dims``/``shape``."""
        if name in state:
            backend = sympl.get_backend()
            return _Spec(backend.get_dims(state[name]), backend.get_shape(state[name]), units)
        return _Spec(dims, shape, units)

    def _base(self, state, name, spec):
        if name in state:
            return _canonical(state, name, spec)
        return np.full(spec.shape, _FIELD_DEFAULTS.get(name, 0.0))

    def _merge_fields(self, state, produced):
        """Every model field on its owner's cells; ``surface_temperature`` always."""
        specs, merged, whole = {}, {}, {}
        if TEMPERATURE in state:
            specs[TEMPERATURE] = self._target(state, TEMPERATURE, "degK", (), ())
            merged[TEMPERATURE] = self._base(state, TEMPERATURE, specs[TEMPERATURE])
        for entry in self._entries:
            for name, field in produced.get(entry.name, {}).items():
                if name in _WRAPPER_FIELDS:
                    continue
                if name not in specs:
                    specs[name] = self._target(state, name, field.units, field.dims,
                                               field.array.shape)
                    merged[name] = (np.zeros(specs[name].shape) if name in CORRECTIONS
                                    else self._base(state, name, specs[name]))
                spec = specs[name]
                new = _convert(name, field.array, field.dims, field.units, spec)
                mask = _mask_for(entry.mask, self._area_dims, spec.dims)
                if mask is None:
                    if name in whole:
                        raise ValueError(
                            "CoupledSurface: surfaces {!r} and {!r} both write {}, which has "
                            "no horizontal dims to share; rename one with state_names".format(
                                whole[name], entry.name, name))
                    whole[name] = entry.name
                    merged[name] = np.array(new)
                else:
                    merged[name] = np.where(mask, new, merged[name])
        backend = sympl.get_backend()
        return {name: backend.create_quantity(np.array(merged[name]), name=name,
                                              units=specs[name].units, dims=list(specs[name].dims))
                for name in merged}

    def _merge_fluxes(self, state, humidity, fluxes):
        """Step 4 for the wrapper's own fields: humidity everywhere, fluxes by owner."""
        backend = sympl.get_backend()
        out = {}
        spec = self._target(state, HUMIDITY, "kg/kg", self._area_dims, self._area_shape)
        value = _convert(HUMIDITY, humidity, self._area_dims, "kg/kg", spec)
        out[HUMIDITY] = backend.create_quantity(value, name=HUMIDITY, units=spec.units,
                                                dims=list(spec.dims))
        for name, units in FLUX_UNITS.items():
            spec = self._target(state, name, units, self._area_dims, self._area_shape)
            value = self._base(state, name, spec)
            for entry in self._entries:
                if entry.name in fluxes:
                    new = _convert(name, fluxes[entry.name][name], self._area_dims, units, spec)
                    mask = _mask_for(entry.mask, self._area_dims, spec.dims)
                    value = np.where(mask, new, value)
            out[name] = backend.create_quantity(np.array(value), name=name, units=spec.units,
                                                dims=list(spec.dims))
        return out

    def _copy(self, state, name, units):
        spec = self._target(state, name, units, (), ())
        return sympl.get_backend().create_quantity(
            _canonical(state, name, spec), name=name, units=spec.units, dims=list(spec.dims))


def _area_values(quantity):
    return np.asarray(getattr(quantity, "values", quantity))
