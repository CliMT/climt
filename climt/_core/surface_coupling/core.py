"""Runtime of the raw-array surface coupler: ``SurfaceCoupler``.

One call of ``SurfaceCoupler.update`` mirrors one call of ``_MultiSurface``
(``climt/_components/surfaces.py``):

1. the surface humidity, on the whole grid;
2. the fluxes of each ``fluxes="bulk"`` (the shared bulk formula, beta = 1,
   the air held fixed) or ``"state"`` surface, 0 off its cells;
3. for each surface, its forcing sums and then its step (on its coupling
   boundary) or its last fields. A ``fluxes="model"`` surface steps first, on
   the saturation humidity, and the fluxes it reports are then summed;
4. the merge of what the surfaces wrote, each on its own cells;
5. ``interface_residual``, from the merged fluxes.

Everything remembered between calls is in the carry. Off a surface's cells
inputs may be NaN, so sums and merges select with ``where``, never by
multiplying with the mask.

This module does not import JAX at module level, so ``import climt`` stays
JAX-free. With ``xp=np`` a surface's step-or-keep branch is a Python ``if``;
with ``xp=jnp`` it is ``jax.lax.cond``.
"""

from datetime import timedelta

import numpy as np
import sympl

from ..compile import ArraySpec, CompileError, build_array_plan
from ..surface_fluxes import bulk_fluxes, lowest_level_air_density, lowest_level_wind_speed

_RADIATION = (
    ("downwelling_shortwave_flux_in_air", 1.0),
    ("upwelling_shortwave_flux_in_air", -1.0),
    ("downwelling_longwave_flux_in_air", 1.0),
    ("upwelling_longwave_flux_in_air", -1.0),
)
_STRESSES = (
    "surface_downward_eastward_stress",
    "surface_downward_northward_stress",
)
_SENSIBLE = "surface_upward_sensible_heat_flux"
_LATENT = "surface_upward_latent_heat_flux"
_EVAPORATION = "evaporation_rate"
_HUMIDITY = "surface_specific_humidity"
_TEMPERATURE = "surface_temperature"
_DEEP_TEMPERATURE = "deep_ocean_temperature"
_NET = "surface_net_downward_heat_flux"
_DRAG = "surface_drag_coefficient_for_heat_in_air"
#: Fields of the bulk formula taken on the lowest model level, with their units.
_BULK_AIR = (("northward_wind", "m s^-1"), ("eastward_wind", "m s^-1"),
             ("air_temperature", "degK"), ("specific_humidity", "kg/kg"),
             ("air_pressure", "Pa"))
_AREA_TYPE = "area_type"
_TURBULENT_FLUXES = (_SENSIBLE, _LATENT)
_FLUX_UNITS = {_SENSIBLE: "W m^-2", _LATENT: "W m^-2", _EVAPORATION: "m s^-1"}
_WRAPPER_FIELDS = tuple(_FLUX_UNITS) + (_HUMIDITY,)
_CLOSURE_SUPPLIED_OPTIONAL = (
    ("ocean_heat_transport_convergence", "model_raw"),
    ("ocean_freezing_floor_heat_flux", "produced"),
)
_CLOSURE_FIELD_PREFIX = "surface_energy_closure_"
_RESIDUAL_FIELD = "interface_residual"


def _plan(name, from_spec, to_spec, backend, slice_dim=None, slice_index=0):
    return build_array_plan(
        name, from_spec, to_spec, backend,
        slice_dim=slice_dim, slice_index=slice_index, error_prefix="SurfaceCoupler",
    )


def _scalar(value, xp):
    if xp is np:
        return np.array(value, dtype=np.float64)
    return xp.asarray(value, dtype=np.float64)


def _int_scalar(value, xp):
    if xp is np:
        return int(value)
    return xp.asarray(value, dtype=np.int32)


def _check_finite_np(name, surface_name, mask, value):
    bad = mask & ~np.isfinite(value)
    if bad.any():
        raise ValueError(
            "CoupledSurface: {} is not finite on {} cells of surface {!r}".format(
                name, int(bad.sum()), surface_name
            )
        )


def _safe(value, owned, xp):
    """``value`` with 1.0 where it is not finite and not ``owned``.

    What a surface computes off its cells is discarded, but under JAX the backward pass
    still goes through it, and 0 times a NaN derivative is NaN. On owned cells a NaN
    stays. ``owned`` is None for a field without horizontal dims."""
    if owned is None or value.dtype.kind != "f":
        return value
    return xp.where(owned | xp.isfinite(value), value, 1.0)


def _copy(value, xp):
    return value.copy() if xp is np else xp.asarray(value)


class _Bulk(object):
    """The plans and constants of the bulk fluxes, fixed at build."""

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)


class _Surface(object):
    """What the coupler keeps for one surface: fixed at build, never written by a call.

    A surface that owns no cell has ``active`` False and no model or plans.
    ``interval_steps`` is None for a surface stepped every call.
    """

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)


class SurfaceCoupler(object):
    """Compiled raw-array equivalent of ``CoupledSurface([Surface(...), ...])``.

    Call ``SurfaceCoupler.build(surface, state, timestep_seconds, xp=np)`` to
    validate, prime on a copy of ``state``, and compile
    ``SurfaceSpecificHumidity`` and every surface model. Then ``initial_carry``
    once, and ``update(raw, carry, boundaries(step_index))`` every step.
    """

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)
        self.residual_field = _RESIDUAL_FIELD
        #: The fields that are one number: NaN until first set.
        self.scalar_fields = (_RESIDUAL_FIELD,) + tuple(
            s.closure_field for s in self.surfaces)

    @classmethod
    def build(cls, surface, state, timestep_seconds, xp=np, extra_specs=None):
        """Validate ``surface``, prime a copy of ``state``, and compile kernels."""
        from .build import build_coupler

        return build_coupler(cls, surface, state, timestep_seconds, xp, extra_specs)

    @property
    def active(self):
        """The surfaces that own a cell, in list order."""
        return tuple(s for s in self.surfaces if s.active)

    def initial_value(self, name):
        """What an output field holds before anything writes it."""
        spec = self.output_specs[name]
        if name in self.scalar_fields:
            return np.array(np.nan, dtype=np.float64)
        return np.full(spec.shape, self._defaults.get(name, 0.0), dtype=np.float64)

    def initial_carry(self, xp=np):
        """A fresh carry: every surface's sums, count and last fields."""
        surfaces = {}
        for s in self.surfaces:
            if not s.active:
                surfaces[s.name] = {}
                continue
            surfaces[s.name] = {
                "flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
                "taux_sum": xp.zeros(self._area_shape, dtype=np.float64),
                "tauy_sum": xp.zeros(self._area_shape, dtype=np.float64),
                "returned_flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
                "count": _int_scalar(0, xp),
                "averaged": {
                    name: xp.zeros(spec.shape, dtype=np.float64)
                    for name, spec in s.averaged_specs.items()
                },
                "last": {name: xp.asarray(arr.copy()) for name, arr in s.initial_last.items()},
                "residual": _scalar(0.0, xp),
                "stepped": False if xp is np else xp.asarray(False),
                "closure": _scalar(np.nan, xp),
            }
        return {"surfaces": surfaces, "interface_residual": _scalar(np.nan, xp)}

    def boundaries(self, step_index):
        """One boolean (Python or traced) per surface: True when ``step_index`` lands
        on its coupling boundary; always True for ``interval=None``."""
        return tuple(
            True if s.interval_steps is None
            else (step_index % s.interval_steps) == s.first_boundary_step
            for s in self.surfaces
        )

    def host_input_arrays(self, surface, raw):
        """``{model input name: NumPy array}`` of the ``host_inputs`` of ``surface``'s
        model, as the model sees them (``area_type`` masked)."""
        host_inputs = tuple(getattr(surface.compiled_model.component, "host_inputs", ()))
        out = {}
        for model_name in surface.compiled_model.inputs:
            state_name = surface.reads_inv[model_name]
            if state_name not in host_inputs:
                continue
            if state_name == _AREA_TYPE:
                out[model_name] = surface.area_input
            elif model_name in surface.model_input_plans:
                out[model_name] = surface.model_input_plans[model_name].apply(
                    raw[state_name], xp=np)
        return out

    def update(self, raw, carry, on_boundary, *, xp=np, step_index=None, end_seconds=None,
               compiled_models=None):
        """Advance the coupler by one atmosphere step; ``(writes, carry)``.

        Args:
            raw (dict): canonical arrays of the model state; not modified.
            carry (dict): from ``initial_carry`` or the last call.
            on_boundary (tuple): ``boundaries(step_index)``.
            xp: ``numpy`` or ``jax.numpy``.
            step_index (int): needed with ``xp=np`` for a callable ``prescribed``.
            end_seconds: seconds since 2000-01-01 at the end of this step, traced
                float64; needed with ``xp=jnp`` by a surface that reads the time. A
                diagnostic surface is given it, a ``Stepper`` the start of its step
                (``end_seconds`` minus its interval). With ``xp=np`` the time comes
                from ``step_index``. A model with ``host_inputs`` also needs them
                bound in ``compiled_models``, as the JAX builders do.
            compiled_models (dict): ``{surface name: compiled model}`` to run in
                place of the ones compiled at build (bound JAX parameters).
        """
        compiled_models = compiled_models or {}
        errors = np.errstate(invalid="ignore", over="ignore", divide="ignore")
        with errors:
            humidity = self._humidity(raw, xp)
            state_fluxes = {
                name: (self._flux_input_plans[name].apply(raw[name], xp=xp)
                       if name in self._flux_input_plans
                       else xp.zeros(self._area_shape, dtype=np.float64))
                for name in _FLUX_UNITS
            }
            radiation = xp.zeros(self._area_shape, dtype=np.float64)
            for rad_name, sign, plan in self._radiation_plans:
                radiation = radiation + sign * plan.apply(raw[rad_name], xp=xp)
            stresses = tuple(
                self._stress_plans[name].apply(raw[name], xp=xp) if name in self._stress_plans
                else xp.zeros(self._area_shape, dtype=np.float64)
                for name in _STRESSES
            )

            bulk_values = None if self._bulk is None else self._bulk_fluxes(raw, humidity, xp)

            fluxes, subs, produced = {}, {}, {}
            for s, on in zip(self.surfaces, on_boundary):
                if not s.active:
                    continue
                view_humidity = xp.where(s.mask, humidity, 0.0)
                cm = compiled_models.get(s.name, s.compiled_model)
                if s.fluxes == "model":
                    # Every call is its boundary. It steps first, on q_sat and the state's
                    # flux fields; what it reports is then summed.
                    sub = carry["surfaces"][s.name]
                    result, reported = self._step(
                        s, raw, sub, view_humidity, state_fluxes, step_index, end_seconds,
                        cm, xp)
                    fluxes[s.name] = self._model_fluxes(s, state_fluxes, reported, xp)
                    sub = self._accumulate(
                        s, raw, sub, radiation, stresses, view_humidity, fluxes[s.name], xp)
                else:
                    fluxes[s.name] = self._owned_fluxes(
                        s, bulk_values if s.fluxes == "bulk" else state_fluxes, xp)
                    sub = self._accumulate(
                        s, raw, carry["surfaces"][s.name], radiation, stresses,
                        view_humidity, fluxes[s.name], xp)

                    def step(_, s=s, sub=sub, view_humidity=view_humidity, cm=cm):
                        return self._step(
                            s, raw, sub, view_humidity, fluxes[s.name], step_index,
                            end_seconds, cm, xp)[0]

                    def keep(_, sub=sub):
                        return sub["last"], sub["averaged"], sub["closure"]

                    if s.interval_steps is None:
                        result = step(None)
                    elif xp is np:
                        result = step(None) if on else keep(None)
                    else:
                        from jax import lax

                        result = lax.cond(on, step, keep, None)
                sub["last"], sub["averaged"], sub["closure"] = result
                subs[s.name] = sub
                produced[s.name] = sub["last"]

            writes = self._merge(raw, humidity, fluxes, produced, xp)
            interface_residual = self._account(
                writes, carry, subs, radiation, on_boundary, xp)

        writes[_RESIDUAL_FIELD] = _copy(interface_residual, xp)
        for s in self.surfaces:
            writes[s.closure_field] = (
                _copy(subs[s.name]["closure"], xp) if s.active else _scalar(np.nan, xp))
        new_carry = {
            "surfaces": {s.name: subs.get(s.name, {}) for s in self.surfaces},
            "interface_residual": interface_residual,
        }
        return writes, new_carry

    def _humidity(self, raw, xp):
        """Step 1: the surface specific humidity on the area dims."""
        hum_raw = {
            name: plan.apply(raw[name], xp=xp) for name, plan in self._hum_input_plans.items()
        }
        _, hum_out = self.compiled_humidity(hum_raw, xp=xp)
        return self._hum_to_area_plan.apply(hum_out[_HUMIDITY], xp=xp)

    def _bulk_fluxes(self, raw, humidity, xp):
        """Step 2 for the ``fluxes="bulk"`` surfaces, on the whole grid: the drag list
        run on the state, then ``bulk_fluxes`` from the lowest level and the state's
        ``surface_temperature``."""
        bulk = self._bulk
        owned = bulk.owned
        air = {name: _safe(plan.apply(raw[name], xp=xp), owned, xp)
               for name, plan in bulk.air_plans.items()}
        humidity = _safe(humidity, owned, xp)
        made = {}
        for cm, plans, owned_on, static in bulk.chain:
            inputs = dict(static)
            for name, plan in plans.items():
                inputs[name] = _safe(
                    plan.apply(made[name] if name in made else raw[name], xp=xp),
                    owned_on[name], xp)
            _, diagnostics = cm(inputs, xp=xp)
            made.update(diagnostics)
        coefficient = _safe(
            bulk.drag_plan.apply(made[_DRAG] if _DRAG in made else raw[_DRAG], xp=xp),
            owned, xp)
        temperature = air["air_temperature"]
        values = bulk_fluxes(
            lowest_level_wind_speed(air["northward_wind"], air["eastward_wind"], xp=xp,
                                    minimum=bulk.minimum_wind_speed),
            air[_TEMPERATURE], temperature, humidity, air["specific_humidity"],
            lowest_level_air_density(air["air_pressure"], temperature,
                                     gas_constant=bulk.gas_constant),
            bulk_coefficient=coefficient, latent_heat=bulk.latent_heat,
            heat_capacity=bulk.heat_capacity, liquid_density=bulk.liquid_density)
        return {_SENSIBLE: values["sensible_heat_flux"],
                _LATENT: values["latent_heat_flux"],
                _EVAPORATION: values["evaporation_rate"]}

    def _model_fluxes(self, s, state_fluxes, reported, xp):
        """Step 2 for a ``fluxes="model"`` surface: what it reported, and the state's for
        a flux it does not report (``evaporation_rate``)."""
        values = dict(state_fluxes)
        for name, (model_name, plan) in s.model_flux_plans.items():
            values[name] = plan.apply(reported[model_name], xp=xp)
        return self._owned_fluxes(s, values, xp)

    def _owned_fluxes(self, s, values, xp):
        """``values`` on the surface's cells, 0 off them."""
        if xp is np:
            for name, value in values.items():
                _check_finite_np(name, s.name, s.mask, value)
        return {name: xp.where(s.mask, value, 0.0) for name, value in values.items()}

    def _accumulate(self, s, raw, sub, radiation, stresses, humidity, fluxes, xp):
        """The surface's carry with this call added to its forcing and input sums."""
        averaged = {}
        for state_name, plan in s.averaged_input_plans.items():
            if state_name == _HUMIDITY:
                source = humidity
            elif state_name in _FLUX_UNITS:
                source = fluxes[state_name]
            else:
                source = raw[state_name]
            averaged[state_name] = sub["averaged"][state_name] + plan.apply(source, xp=xp)
        new = dict(sub)
        new["flux_sum"] = sub["flux_sum"] + (radiation - fluxes[_SENSIBLE] - fluxes[_LATENT])
        new["taux_sum"] = sub["taux_sum"] + stresses[0]
        new["tauy_sum"] = sub["tauy_sum"] + stresses[1]
        new["count"] = sub["count"] + 1
        new["averaged"] = averaged
        return new

    def _step(self, s, raw, sub, humidity, fluxes, step_index, end_seconds, cm, xp):
        """Run the surface model over its window: ``((last, emptied sums, closure),
        what the model returned)``. A ``fluxes="model"`` surface takes no forcing and no
        mean, so its sums are not read."""
        count = sub["count"]
        mean_forcing = {}
        if s.forcing_names:
            mean_forcing = {
                _NET: sub["flux_sum"] / count,
                _STRESSES[0]: sub["taux_sum"] / count,
                _STRESSES[1]: sub["tauy_sum"] / count,
            }
        if xp is np:
            for name in s.forcing_names:
                _check_finite_np(name, s.name, s.mask, mean_forcing[name])

        model_time = None
        middle = None
        if xp is np and step_index is not None:
            end = self.start_time + timedelta(
                seconds=(int(step_index) + 1) * self.timestep_seconds)
            start = end - timedelta(seconds=s.interval_seconds)
            middle = start + timedelta(seconds=s.interval_seconds / 2.0)
            model_time = start if cm.kind == "stepper" else end
        elif xp is not np and end_seconds is not None:
            model_time = (end_seconds - s.interval_seconds if cm.kind == "stepper"
                          else end_seconds)

        model_raw = {}
        for model_name in cm.inputs:
            state_name = s.reads_inv[model_name]
            if model_name in s.forcing_names:
                model_raw[model_name] = s.forcing_plans[model_name].apply(
                    xp.where(s.mask, mean_forcing[model_name], 0.0), xp=xp)
            elif model_name in s.prescribed:
                kind, source, units = s.prescribed[model_name]
                if kind == "callable":
                    model_raw[model_name] = self._call_prescribed(
                        s, model_name, source, units, middle, cm, xp)
                else:
                    model_raw[model_name] = _copy(source, xp)
            elif state_name == _AREA_TYPE:
                model_raw[model_name] = s.area_input.copy()
            elif state_name in sub["averaged"]:
                model_raw[model_name] = s.model_input_plans[model_name].apply(
                    sub["averaged"][state_name] / count, xp=xp)
            elif state_name == _HUMIDITY:
                model_raw[model_name] = s.model_input_plans[model_name].apply(humidity, xp=xp)
            elif state_name in _FLUX_UNITS:
                model_raw[model_name] = s.model_input_plans[model_name].apply(
                    fluxes[state_name], xp=xp)
            else:
                model_raw[model_name] = s.model_input_plans[model_name].apply(
                    raw[state_name], xp=xp)

        model_raw = {name: _safe(value, s.input_masks[name], xp)
                     for name, value in model_raw.items()}
        if cm.takes_timestep:
            diagnostics, outputs = cm(
                model_raw, timestep=s.interval_seconds, time=model_time, xp=xp)
        else:
            _, diagnostics = cm(model_raw, time=model_time, xp=xp)
            outputs = {}
        produced = dict(diagnostics)
        produced.update(outputs)

        last = {}
        for state_name, (model_name, plan) in s.last_plans.items():
            last[state_name] = plan.apply(produced[model_name], xp=xp)
        averaged = {
            name: xp.zeros(spec.shape, dtype=np.float64)
            for name, spec in s.averaged_specs.items()
        }
        closure = self._closure(s, cm, model_raw, produced, xp)
        return (last, averaged, closure), produced

    def _call_prescribed(self, s, model_name, source, units, middle, cm, xp):
        if xp is not np:
            raise CompileError(
                "SurfaceCoupler: surface {!r} has callable prescribed field {!r}, which "
                "cannot be traced with a non-NumPy array module".format(s.name, model_name))
        if middle is None:
            raise ValueError(
                "SurfaceCoupler.update requires step_index for callable prescribed field "
                "{!r}".format(model_name))
        value = np.asarray(source(middle, self._grid_state), dtype=np.float64)
        value = _plan(model_name, ArraySpec(units, ("lat", "lon"), value.shape),
                      cm.inputs[model_name], sympl.get_backend()).apply(value, xp=np)
        mask = s.input_masks[model_name]
        _check_finite_np(model_name, s.name, mask, value)
        return np.where(mask, value, 0.0)

    def _closure(self, s, cm, model_raw, produced, xp):
        """``_MultiSurface._closure``: the two-layer ocean's heat-budget residual of
        this step on the surface's cells; NaN for a model that has none."""
        if not s.has_closure:
            return _scalar(np.nan, xp)
        params = cm.component._params
        rho_c = params.sea_water_density * params.sea_water_heat_capacity
        before = {name: s.closure_before_plans[name].apply(model_raw[name], xp=xp)
                  for name in (_TEMPERATURE, _DEEP_TEMPERATURE)}
        after = {name: s.closure_after_plans[name].apply(produced[name], xp=xp)
                 for name in (_TEMPERATURE, _DEEP_TEMPERATURE)}
        storage = rho_c * (
            params.mixed_layer_depth * (after[_TEMPERATURE] - before[_TEMPERATURE])
            + params.deep_layer_depth
            * (after[_DEEP_TEMPERATURE] - before[_DEEP_TEMPERATURE])
        ) / s.interval_seconds
        supplied = s.closure_after_plans[_NET].apply(model_raw[_NET], xp=xp)
        for opt_name, src, plan in s.closure_supplied_plans:
            arr = produced[opt_name] if src == "produced" else model_raw[opt_name]
            supplied = supplied + plan.apply(arr, xp=xp)
        weights = xp.asarray(s.closure_weights)
        residual = xp.where(s.closure_mask, storage - supplied, 0.0)
        return _scalar(xp.sum(weights * residual) / xp.sum(weights), xp)

    def _merge(self, raw, humidity, fluxes, produced, xp):
        """Step 4: every field on its writer's cells, in list order; the humidity
        everywhere."""
        writes = {}
        if self._write_state_temperature:
            writes[_TEMPERATURE] = _copy(raw[_TEMPERATURE], xp)
        for s in self.active:
            for name, value in produced[s.name].items():
                if name not in writes:
                    if name in self._zero_based or name not in raw:
                        writes[name] = xp.asarray(self.initial_value(name))
                    else:
                        writes[name] = raw[name]
                mask = s.output_masks[name]
                writes[name] = (_copy(value, xp) if mask is None
                                else xp.where(mask, value, writes[name]))
        writes[_HUMIDITY] = self._hum_output_plan.apply(humidity, xp=xp)
        for name, plan in self._flux_output_plans.items():
            value = raw[name] if name in raw else xp.asarray(self.initial_value(name))
            for s in self.active:
                value = xp.where(s.output_masks[name],
                                 plan.apply(fluxes[s.name][name], xp=xp), value)
            writes[name] = value
        return writes

    def _account(self, writes, carry, subs, radiation, on_boundary, xp):
        """``_MultiSurface._account``: add the returned fluxes to each surface's sum;
        for a surface on its boundary set its residual and empty its forcing sums.
        Returns ``interface_residual``."""
        returned = radiation
        for name in _TURBULENT_FLUXES:
            returned = returned - self._flux_input_plans[name].apply(writes[name], xp=xp)
        any_stepped, all_stepped = False, True
        total = 0.0
        for s, on in zip(self.surfaces, on_boundary):
            if not s.active:
                continue
            sub = subs[s.name]
            returned_sum = sub["returned_flux_sum"] + returned
            difference = sub["flux_sum"] / sub["count"] - returned_sum / sub["count"]
            residual = xp.sum(s.weights * xp.where(s.mask, difference, 0.0))
            sums = {"flux_sum": sub["flux_sum"], "taux_sum": sub["taux_sum"],
                    "tauy_sum": sub["tauy_sum"], "returned_flux_sum": returned_sum,
                    "count": sub["count"]}
            if xp is np:
                if on:
                    sub["residual"] = _scalar(residual, xp)
                    sums = {name: np.zeros_like(value) for name, value in sums.items()}
                    sums["count"] = 0
                sub["stepped"] = bool(sub["stepped"] or on)
            else:
                sub["residual"] = xp.where(on, residual, sub["residual"])
                sums = {name: xp.where(on, xp.zeros_like(value), value)
                        for name, value in sums.items()}
                sub["stepped"] = xp.logical_or(sub["stepped"], on)
            sub.update(sums)
            any_stepped = xp.logical_or(any_stepped, on)
            all_stepped = xp.logical_and(all_stepped, sub["stepped"])
            total = total + sub["residual"]
        return _scalar(
            xp.where(xp.logical_and(any_stepped, all_stepped), total / self._total_weight,
                     carry["interface_residual"]), xp)
