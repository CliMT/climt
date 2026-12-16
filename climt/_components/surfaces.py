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
  the runner that calls its model, and its ``SurfaceForcingAccumulator``.
  A surface stepped every call adds one call's forcing, steps, and resets;
  a surface with an interval keeps adding until its boundary.
- ``_DirectRunner`` calls a sympl component as is; ``_ColumnRunner`` steps a
  component that couples columns (``couples_columns = True``, as
  ``CodronOcean``) through ``build_column_model``. Both return the model's
  fields as ``_Field`` (array, dims, units), named as the model names them.
- One call is ``_surface_humidity`` (step 1), ``_bulk_or_state_fluxes``
  (step 2 for ``fluxes="bulk"``/``"state"``), ``_view`` and the runner for
  each surface (step 3; ``fluxes="model"`` surfaces report their fluxes
  here), then ``_merge_fields`` and ``_merge_fluxes`` (step 4).
- Only surfaces that own at least one cell take part (``_active``); a
  surface that owns none is never run and returns nothing.
"""
from collections import Counter
from datetime import timedelta

import numpy as np
import sympl
from sympl import DiagnosticComponent, ImplicitTendencyComponent, Stepper, TendencyComponent

from .._core.column_model import build_column_model
from .._core.surface_fluxes import (bulk_fluxes, lowest_level_air_density,
                                    lowest_level_wind_speed)
from .codron_ocean.coupling import SurfaceForcingAccumulator
from .coupled_surface import _DAY, _Spec, _canonical, _convert, _mask_for
from .surface_specific_humidity import SurfaceSpecificHumidity

__all__ = ("Surface",)

SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
EVAPORATION = "evaporation_rate"
HUMIDITY = "surface_specific_humidity"
TEMPERATURE = "surface_temperature"
TURBULENT_FLUXES = (SENSIBLE, LATENT)
#: The fields step 2 gives each surface, with the units they are kept in.
FLUX_UNITS = {SENSIBLE: "W m^-2", LATENT: "W m^-2", EVAPORATION: "m s^-1"}
#: Fields the wrapper itself writes; model fields of these names are not merged.
_WRAPPER_FIELDS = tuple(FLUX_UNITS) + (HUMIDITY,)
FLUX_SOURCES = ("bulk", "model", "state")
#: The ``area_type`` a model sees on the cells it does not own (spec §5.4).
NOT_OWNED = "none"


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
            call, over the time since the last call. Otherwise a timedelta
            that divides one day.
        fluxes (str): Where its turbulent fluxes come from (spec §5.3):
            ``"bulk"`` (the shared bulk formula, beta = 1), ``"model"`` (the
            model's own diagnostics ``surface_upward_sensible_heat_flux``,
            ``surface_upward_latent_heat_flux`` and, if reported,
            ``evaporation_rate``), or ``"state"`` (the state's values).
        prescribed (dict): ``{model input name: MonthlyClimatology}``; the
            field at the middle of the step replaces the state's.
        over (str or None): The ``name`` of a surface this one lies on top of.
        name (str or None): Used in messages and ``last_closure``. Defaults to
            ``where`` for a string, ``"+".join(where)`` for a tuple, and
            ``"surface_<i>"`` (its place in the list) otherwise. Names must be
            unique within a ``CoupledSurface``.
        state_names (dict or None): ``{model field name: state field name}``.
            The model reads and writes the state field under its own name.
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
                                     or interval <= timedelta(0)
                                     or _DAY % interval != timedelta(0)):
            raise ValueError(
                "Surface: interval must be None or a timedelta that divides one day, "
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
        if over is not None and not isinstance(over, str):
            raise TypeError("Surface: over must be the name of another Surface, got "
                            "{!r}".format(over))
        state_names = dict(state_names or {})
        if not all(isinstance(k, str) and isinstance(v, str) for k, v in state_names.items()):
            raise TypeError("Surface: state_names must map str to str")
        if fluxes == "model":
            _check_model_fluxes(model)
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


def _kind(model):
    return "stepper" if isinstance(model, Stepper) else "diagnostic"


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
    """What the engine keeps for one ``Surface``."""

    def __init__(self, surface, name):
        self.surface = surface
        self.name = name
        self.model = surface.model
        self.kind = _kind(surface.model)
        self.mask = None                    # bool array on the dims of area_type
        couples = getattr(surface.model, "couples_columns", False)
        self.runner = _ColumnRunner(surface.model) if couples else _DirectRunner(surface.model)
        self.forcing = SurfaceForcingAccumulator()
        inputs = surface.model.input_properties
        self.forcing_names = tuple(
            name for name in SurfaceForcingAccumulator.mean_units if name in inputs)


class _MultiSurface(object):
    """Every surface model of a run, each on its own cells, behind one call.

    Built by ``CoupledSurface([Surface(...), ...])``. Each call, after the
    dycore and the time advance (spec §5.2):

    1. ``surface_specific_humidity`` is computed from the state's
       ``surface_temperature`` (Huang saturation, ``SurfaceSpecificHumidity``).
    2. The turbulent fluxes of each surface on its cells: the bulk formula on
       the lowest model level (``fluxes="bulk"``), or the state's values
       (``"state"``).
    3. Each model is run on its view: the state, with the fluxes of step 2
       and the humidity of step 1 (both 0 off its cells), ``area_type`` set
       to ``"none"`` off its cells, and ``state_names`` applied. A model that
       takes ``surface_net_downward_heat_flux`` or the surface stresses gets
       them from ``SurfaceForcingAccumulator`` (radiation from the state, the
       turbulent fluxes of step 2), 0 off its cells, and a ``ValueError`` if
       one is not finite on its cells. A ``Stepper`` steps over the time
       since the last call or ``prime``, from that time; a
       ``DiagnosticComponent`` is evaluated at the state's time. A
       ``fluxes="model"`` surface's fluxes are its diagnostics of this step.
    4. The return, merged by owner: ``surface_temperature``,
       ``surface_specific_humidity``, the two turbulent fluxes and
       ``evaporation_rate``, and every model output and diagnostic (renamed
       by ``state_names``). Each field is written on its owner's cells; other
       cells keep the state's values, or 0 for a field the state does not
       have. A field without the horizontal dims (``land_ice_column_
       temperature``) is returned as its one model wrote it. Nothing returned
       aliases the state.

    The fluxes of step 2 come from the surface temperature before step 3, so
    the fluxes a model is stepped with are the fluxes the boundary layer
    applies over the next step (G2). A model that owns no cells is never run.

    On the first call (``prime`` or ``__call__``) every cell must have
    exactly one owner, else ``ValueError`` names the cells' counts. Surface
    names must be unique (checked when built).

    ``prime(state, recompute=False)`` is called once before the loop.

    Attributes:
        last_closure (dict): ``{surface name: float or None}``; None until
            closure is computed for a surface.
        interface_residual (float or None): W m^-2, area mean; None until
            computed.
    """

    def __init__(self, surfaces):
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
        for surface, name in zip(surfaces, names):
            if surface.interval is not None:
                raise NotImplementedError(
                    "CoupledSurface: surface {!r}: an interval is not supported yet; give "
                    "interval=None".format(name))
            if surface.over is not None:
                raise NotImplementedError(
                    "CoupledSurface: surface {!r}: a surface over another (over=) is not "
                    "supported yet".format(name))
        self._entries = [_Entry(surface, name) for surface, name in zip(surfaces, names)]
        self._humidity = SurfaceSpecificHumidity()
        self._area_dims = None
        self._area_shape = None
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
        """The fields the atmosphere needs before its first step. Steps no ``Stepper``.

        If ``recompute`` is False and the state holds both turbulent fluxes
        and ``surface_specific_humidity`` (a restart), returns copies of them
        (and of ``evaporation_rate``, if present), and no model is called.
        Otherwise (a fresh run, or a start file from another coupling)
        evaluates the ``DiagnosticComponent`` surfaces (``DataOcean``'s first
        SST), then computes steps 1, 2 and 4 of a call from the result. A
        ``fluxes="model"`` surface that is not a ``DiagnosticComponent`` is not
        run, so its cells keep the state's fluxes (0 if the state has none), as
        do a ``fluxes="state"`` surface's.

        The caller says which case it is: a fresh state from
        ``get_default_state`` already holds the flux fields, as zeros.
        """
        self._resolve(state)
        saved = TURBULENT_FLUXES + (HUMIDITY,)
        if not recompute and all(name in state for name in saved):
            if EVAPORATION in state:
                saved += (EVAPORATION,)
            units = dict(FLUX_UNITS, **{HUMIDITY: "kg/kg"})
            out = {name: self._copy(state, name, units[name]) for name in saved}
            self._last_time = state["time"]
            return out
        produced = {}
        for entry in self._active():
            if entry.kind == "diagnostic":
                view = self._view(state, entry, None, None, state["time"], None)
                produced[entry.name] = self._run(entry, view, None)
        fields = self._merge_fields(state, produced)
        working = dict(state)
        working.update(fields)
        humidity = self._surface_humidity(working)
        fluxes = self._bulk_or_state_fluxes(working, humidity, required=False)
        for entry in self._active():
            if entry.surface.fluxes == "model":
                fluxes[entry.name] = self._model_fluxes(working, entry, produced.get(entry.name))
        self._last_time = state["time"]
        fields.update(self._merge_fluxes(state, humidity, fluxes))
        return fields

    def __call__(self, state):
        time = state["time"]
        if self._last_time is None:
            raise ValueError(
                "CoupledSurface: call prime(state) once before the first call; it sets the "
                "time the first step starts from")
        timestep = time - self._last_time
        if timestep <= timedelta(0):
            raise ValueError(
                "CoupledSurface: state time {} did not advance since the last call "
                "({})".format(time, self._last_time))
        self._resolve(state)
        start = self._last_time
        humidity = self._surface_humidity(state)
        fluxes = self._bulk_or_state_fluxes(state, humidity, required=True)
        produced = {}
        for entry in self._active():
            view = self._view(state, entry, fluxes.get(entry.name), humidity, start, timestep)
            produced[entry.name] = self._run(entry, view, timestep)
            if entry.surface.fluxes == "model":
                fluxes[entry.name] = self._model_fluxes(state, entry, produced[entry.name])
        self._last_time = time
        out = self._merge_fields(state, produced)
        out.update(self._merge_fluxes(state, humidity, fluxes))
        return out

    # --- cells ---------------------------------------------------------------------------

    def _active(self):
        return [entry for entry in self._entries if entry.mask.any()]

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
        top = [entry for entry in self._entries if entry.surface.over is None]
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
            entry.mask = masks[entry.name]
        self._area_dims = area_dims
        self._area_shape = area.shape

    def _spec(self, units):
        return _Spec(self._area_dims, self._area_shape, units)

    def _quantity(self, array, name, units):
        return sympl.get_backend().create_quantity(np.array(array), name=name, units=units,
                                                   dims=list(self._area_dims))

    # --- steps 1 and 2: humidity and fluxes ----------------------------------------------

    def _surface_humidity(self, state):
        with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
            quantity = self._humidity(state)[HUMIDITY]
        return _canonical({HUMIDITY: quantity}, HUMIDITY, self._spec("kg/kg"))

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

    def _bulk_or_state_fluxes(self, state, humidity, required):
        """Step 2 for every ``"bulk"`` and ``"state"`` surface, 0 off its cells."""
        fluxes = {}
        air = None
        for entry in self._active():
            if entry.surface.fluxes == "bulk":
                if air is None:
                    temperature = self._lowest(state, "air_temperature", "degK")
                    air = dict(
                        wind=lowest_level_wind_speed(
                            self._lowest(state, "northward_wind", "m s^-1"),
                            self._lowest(state, "eastward_wind", "m s^-1")),
                        temperature=temperature,
                        humidity=self._lowest(state, "specific_humidity", "kg/kg"),
                        density=lowest_level_air_density(
                            self._lowest(state, "air_pressure", "Pa"), temperature),
                        surface=_canonical(state, TEMPERATURE, self._spec("degK")))
                # Cells off this surface may hold anything (NaN on land): masked below.
                with np.errstate(invalid="ignore", over="ignore"):
                    bulk = bulk_fluxes(air["wind"], air["surface"], air["temperature"], humidity,
                                       air["humidity"], air["density"])
                values = {SENSIBLE: bulk["sensible_heat_flux"], LATENT: bulk["latent_heat_flux"],
                          EVAPORATION: bulk["evaporation_rate"]}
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

    def _view(self, state, entry, fluxes, humidity, start, timestep):
        """The state as ``entry``'s model sees it, under the model's own names.

        The step runs from ``start`` over ``timestep`` (None in ``prime``: no
        step). A ``Stepper`` sees the time its step starts from, a
        ``DiagnosticComponent`` the time the step ends; prescribed fields are
        taken at the middle of the step.
        """
        view = dict(state)
        end = start if timestep is None else start + timestep
        view["time"] = start if entry.kind == "stepper" else end
        view["area_type"] = self._area_view(state["area_type"], entry.mask)
        if humidity is not None:
            view[HUMIDITY] = self._quantity(np.where(entry.mask, humidity, 0.0), HUMIDITY,
                                            "kg/kg")
        if fluxes is not None:
            for name, units in FLUX_UNITS.items():
                view[name] = self._quantity(fluxes[name], name, units)
        model_view = dict(view)
        for model_name, state_name in entry.surface.state_names.items():
            if state_name in view:
                model_view[model_name] = view[state_name]
        if entry.forcing_names:
            model_view.update(self._forcing(view, entry))
        if entry.surface.prescribed:
            middle = start if timestep is None else start + timestep / 2
            model_view.update(self._prescribed(state, entry, middle))
        return model_view

    def _area_view(self, quantity, mask):
        raw = _area_values(quantity)
        fill = NOT_OWNED.encode() if raw.dtype.kind == "S" else NOT_OWNED
        return sympl.get_backend().create_quantity(
            np.where(mask, raw, fill), name="area_type", units="dimensionless",
            dims=list(self._area_dims))

    def _forcing(self, view, entry):
        """Net downward heat flux and stresses of this call, 0 off the entry's cells."""
        missing = [name for name in entry.forcing.required_fields() if name not in view]
        if missing:
            raise ValueError(
                "CoupledSurface: surface {!r} needs {} to force {}".format(
                    entry.name, ", ".join(missing), type(entry.model).__name__))
        accumulator = entry.forcing
        with np.errstate(invalid="ignore", over="ignore"):
            accumulator.add(view)
            mean = accumulator.mean()
        accumulator.reset()        # stepped every call: nothing held between calls
        dims = sympl.get_backend().get_dims(view[SurfaceForcingAccumulator.reference_field])
        out = {}
        for name in entry.forcing_names:
            units = SurfaceForcingAccumulator.mean_units[name]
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
        fields = entry.runner.run(view, timestep)
        rename = entry.surface.state_names
        return {rename.get(name, name): field for name, field in fields.items()}

    # --- step 4: the merge ----------------------------------------------------------------

    def _target(self, state, name, units, dims, shape):
        """Dims and shape of the state's field if it has one, else ``dims``/``shape``."""
        if name in state:
            backend = sympl.get_backend()
            return _Spec(backend.get_dims(state[name]), backend.get_shape(state[name]), units)
        return _Spec(dims, shape, units)

    def _base(self, state, name, spec):
        return _canonical(state, name, spec) if name in state else np.zeros(spec.shape)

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
                    merged[name] = self._base(state, name, specs[name])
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
