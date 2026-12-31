"""JAX GCM builder pairing ``climt`` physics/surface steps with GFS dynamics.

This module is imported lazily by ``climt.build_gcm`` only when
``backend="jax"`` is requested and ``steppers`` is empty, keeping
``import climt`` free of JAX.
"""

from collections.abc import Mapping
import dataclasses

import jax.numpy as jnp
import numpy as np
import sympl
from gfs_dynamical_core.jax.dynamics import compute_pressure_diagnostics
from gfs_dynamical_core.jax.pure_step import gfs_setup, gfs_step, spectral_state_from_grid

from .column_model import (
    _attach_surface_raw,
    _check_duplicate_diagnostics,
    _collect_static_fields,
    _collect_initial_raw,
)
from .column_model_jax import (
    _JaxScanModel,
    _build_entry_static_inputs,
    _build_surface_static_inputs,
    _declared_dtypes,
    _update_state,
    collect_tendency_keys,
    extract_jax_params,
    initial_entry_cache,
    run_physics_step,
    update_surface,
    split_static_and_traced,
)
from .compile import (ArraySpec, CompileError, build_array_plan, check_jax_time,
                      tendency_units)
from .jax_support import require_x64
from .planet_time import seconds_since_epoch
from .random_pattern_jax import vertical_taper
from .schedule import _assign_label, translate
from .sppt import SPPT
from .sppt_jax import (
    ENTHALPY_TENDENCY,
    WATER_TENDENCY,
    initial_pattern,
    next_pattern,
    pattern_on_grid,
    perturb_tendencies,
    random_key as sppt_key,
)
from .surface_coupling import SurfaceCoupler
from .vorticity_noise import VorticityNoise
from .vorticity_noise_jax import (
    KINETIC_ENERGY_TENDENCY,
    add_wind_tendency,
    initial_streamfunction,
    next_streamfunction,
    random_key as vorticity_key,
)

__all__ = ("JaxGCM", "build_jax_gcm")

_A_COORD_NAME = "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels"
_B_COORD_NAME = "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels"

_PREPEND_TRACERS = (("specific_humidity", "kg/kg"),)
_TRACER_DIMS = ("tracer", "mid_levels", "lat", "lon")

_DYCORE_KEYS = frozenset({
    "adiabatic",
    "zero_negative_moisture",
    "topography_filter_factor",
    "number_of_damped_levels",
    "damping_timescale",
})

_GFS_OUT_FIELDS = (
    "air_temperature",
    "eastward_wind",
    "northward_wind",
    "surface_air_pressure",
    "air_pressure",
    "air_pressure_on_interface_levels",
)

_GFS_REQUIRED_INPUTS = (
    "eastward_wind",
    "northward_wind",
    "air_temperature",
    "surface_air_pressure",
    "surface_geopotential",
    _A_COORD_NAME,
    _B_COORD_NAME,
    "air_pressure",
    "air_pressure_on_interface_levels",
)

_GFS_BASE_TEND_NAMES = (
    "eastward_wind",
    "northward_wind",
    "air_temperature",
    "surface_air_pressure",
)


def _get_tracer_specs():
    props = sympl.get_tracer_input_properties(_PREPEND_TRACERS, _TRACER_DIMS)
    registered = sympl.get_tracer_names()
    ordered = []
    for name, _ in _PREPEND_TRACERS:
        if name not in registered:
            ordered.append(name)
    for name in registered:
        ordered.append(name)
    return tuple(ordered), props


def _validate_dycore_options(dycore):
    if dycore is None:
        return {}
    if not isinstance(dycore, Mapping):
        raise CompileError(
            "dycore must be a dict of GFSDynamicsJAX keyword arguments, got {}".format(
                type(dycore).__name__
            )
        )
    extra = sorted(set(dycore) - _DYCORE_KEYS)
    if extra:
        raise CompileError(
            "unsupported dycore option(s): {}; supported options: {}".format(
                ", ".join(repr(key) for key in extra),
                ", ".join(sorted(_DYCORE_KEYS)),
            )
        )
    return dict(dycore)


def _validate_gl_grid(state, tracer_names, backend):
    required = _GFS_REQUIRED_INPUTS + tracer_names
    missing = [name for name in required if name not in state]
    if missing:
        raise CompileError(
            "build_gcm state is missing required GFS field(s): {}".format(
                ", ".join(missing)
            )
        )
    t_dims = tuple(backend.get_dims(state["air_temperature"]))
    t_shape = tuple(backend.get_shape(state["air_temperature"]))
    for dim in ("mid_levels", "lat", "lon"):
        if dim not in t_dims:
            raise CompileError(
                "air_temperature must have dims containing 'mid_levels', 'lat', and 'lon'; "
                "got {}".format(t_dims)
            )
    n_lev = int(t_shape[t_dims.index("mid_levels")])
    n_lat = int(t_shape[t_dims.index("lat")])
    n_lon = int(t_shape[t_dims.index("lon")])
    if n_lev < 1 or n_lat < 1:
        raise CompileError(
            "build_gcm requires positive grid dimensions, got n_lev={}, n_lat={}, n_lon={}".format(
                n_lev, n_lat, n_lon
            )
        )
    if n_lon != 2 * n_lat - 1:
        raise CompileError(
            "build_gcm requires a Gauss-Legendre grid with n_lon == 2 * n_lat - 1 "
            "(for example, nx=79, ny=40 for T24), got n_lat={}, n_lon={}".format(
                n_lat, n_lon
            )
        )
    return n_lev, n_lat, n_lon


def _gfs_field_specs(n_lev, n_lat, n_lon, tracer_names, tracer_props):
    grid_3d = (n_lev, n_lat, n_lon)
    int_3d = (n_lev + 1, n_lat, n_lon)
    grid_2d = (n_lat, n_lon)
    int_1d = (n_lev + 1,)
    specs = {
        "eastward_wind": ArraySpec("m s^-1", ("mid_levels", "lat", "lon"), grid_3d),
        "northward_wind": ArraySpec("m s^-1", ("mid_levels", "lat", "lon"), grid_3d),
        "air_temperature": ArraySpec("K", ("mid_levels", "lat", "lon"), grid_3d),
        "surface_air_pressure": ArraySpec("Pa", ("lat", "lon"), grid_2d),
        "surface_geopotential": ArraySpec("m^2 s^-2", ("lat", "lon"), grid_2d),
        _A_COORD_NAME: ArraySpec("dimensionless", ("interface_levels",), int_1d),
        _B_COORD_NAME: ArraySpec("dimensionless", ("interface_levels",), int_1d),
        "air_pressure": ArraySpec("Pa", ("mid_levels", "lat", "lon"), grid_3d),
        "air_pressure_on_interface_levels": ArraySpec(
            "Pa", ("interface_levels", "lat", "lon"), int_3d
        ),
    }
    for name in tracer_names:
        specs[name] = ArraySpec(
            tracer_props[name]["units"], ("mid_levels", "lat", "lon"), grid_3d
        )
    return specs


def _build_gfs_plans(specs, gfs_specs, tendency_keys, tracer_names, backend):
    in_plans = {
        name: build_array_plan(
            name, specs[name], gfs_spec, backend, error_prefix="build_gcm"
        )
        for name, gfs_spec in gfs_specs.items()
    }
    out_plans = {
        name: build_array_plan(
            name, gfs_specs[name], specs[name], backend, error_prefix="build_gcm"
        )
        for name in _GFS_OUT_FIELDS + tracer_names
    }
    gfs_tend_names = set(_GFS_BASE_TEND_NAMES) | set(tracer_names)
    tend_plans = {}
    for name in tendency_keys:
        if name not in gfs_tend_names:
            continue
        from_spec = ArraySpec(
            tendency_units(specs[name].units), specs[name].dims, specs[name].shape
        )
        gfs_spec = gfs_specs[name]
        to_spec = ArraySpec(
            tendency_units(gfs_spec.units), gfs_spec.dims, gfs_spec.shape
        )
        tend_plans[name] = build_array_plan(
            name, from_spec, to_spec, backend, error_prefix="build_gcm"
        )
    return in_plans, out_plans, tend_plans


def _build_gfs_setup_grid(raw_np, in_plans, tracer_names):
    grid = {
        "eastward_wind": in_plans["eastward_wind"].apply(raw_np["eastward_wind"], xp=np),
        "northward_wind": in_plans["northward_wind"].apply(raw_np["northward_wind"], xp=np),
        "air_temperature": in_plans["air_temperature"].apply(
            raw_np["air_temperature"], xp=np
        ),
        "surface_air_pressure": in_plans["surface_air_pressure"].apply(
            raw_np["surface_air_pressure"], xp=np
        ),
        "surface_geopotential": in_plans["surface_geopotential"].apply(
            raw_np["surface_geopotential"], xp=np
        ),
        "a_coord": in_plans[_A_COORD_NAME].apply(raw_np[_A_COORD_NAME], xp=np),
        "b_coord": in_plans[_B_COORD_NAME].apply(raw_np[_B_COORD_NAME], xp=np),
        "tracers": np.stack(
            [in_plans[name].apply(raw_np[name], xp=np) for name in tracer_names],
            axis=0,
        ),
    }
    return grid


class JaxGCM(_JaxScanModel):
    """A GCM compiled to pure JAX ``lax.scan`` / ``lax.cond`` with GFS dynamics.

    See ``_JaxScanModel`` for the attributes and the run methods. The carry
    holds the dynamics' spectral state; ``run_function``'s function, called
    without a carry, rebuilds it from the state it is given.

    With noise, ``carry["stochastic"]`` holds for each of ``"sppt"`` and
    ``"vorticity_noise"`` its spectral ``pattern`` or ``streamfunction`` and its
    random ``key``, so a run continued from the carry or from a checkpoint repeats
    the uninterrupted one; ``reseed`` changes the keys.
    """

    def __init__(
        self,
        state,
        static_raw,
        specs,
        time,
        timestep,
        diagnostic_components,
        tendency_components,
        setup,
        initial_spec_state,
        tracer_names,
        gfs_in_plans,
        gfs_out_plans,
        gfs_tend_plans,
        surface=None,
        surface_labels=None,
        params=None,
        entry_static_inputs=None,
        surface_static_inputs=None,
        static_fields=None,
        static_specs=None,
        noises=None,
    ):
        self._init_run_state(state, static_raw, specs, time, timestep, params)
        self.static_fields = dict(static_fields or {})
        self.static_specs = dict(static_specs or {})
        self._diagnostic_components = list(diagnostic_components)
        self._tendency_components = list(tendency_components)
        self._all_entries = self._diagnostic_components + self._tendency_components
        self._gfs_setup = setup
        self._tracer_names = tuple(tracer_names)
        self._gfs_in_plans = gfs_in_plans
        self._gfs_out_plans = gfs_out_plans
        self._gfs_tend_plans = gfs_tend_plans
        self._gfs_stepped_names = frozenset(_GFS_OUT_FIELDS + self._tracer_names)
        self._surface = surface
        self._surface_labels = dict(surface_labels or {})
        self._entry_static_inputs = dict(entry_static_inputs or {})
        self._surface_static_inputs = dict(surface_static_inputs or {})
        self._dtypes = _declared_dtypes(self._all_entries)
        self._noises = dict(noises or {})
        self._tapers = {name: _taper(noise, setup.dyn_config)
                        for name, noise in self._noises.items()}
        self._carry = self._fresh_carry(initial_spec_state)

    def _spectral_state(self, state):
        """The dynamics' spectral state of the grid fields in ``state``."""
        grid = {
            name: self._gfs_in_plans[name].apply(state[name], xp=jnp)
            for name in ("eastward_wind", "northward_wind", "air_temperature",
                         "surface_air_pressure")
        }
        grid["tracers"] = jnp.stack(
            [self._gfs_in_plans[name].apply(state[name], xp=jnp) for name in self._tracer_names],
            axis=0,
        )
        return spectral_state_from_grid(grid, self._gfs_setup)

    def initial_carry(self, state=None):
        """A fresh carry at step 0, at ``self.time``, for ``state`` (default: the current ``self.state``).

        Its spectral state is built from ``state``'s grid fields, so the
        dynamics start from the same state as the physics. (The default is not
        the state the model was built with: after a ``run``, that would pair
        today's physics with the dynamics of the first day.)
        """
        return self._fresh_carry(self._spectral_state(self.state if state is None else state))

    def _fresh_carry(self, spec_state):
        return {
            "step_index": jnp.asarray(0, dtype=jnp.int32),
            "time_seconds": jnp.asarray(seconds_since_epoch(self.time), dtype=jnp.float64),
            "spec_state": spec_state,
            "cached": initial_entry_cache(self._all_entries, self.specs, dtypes=self._dtypes),
            "surface": self._surface.initial_carry(xp=jnp) if self._surface is not None else None,
            "stochastic": self._fresh_stochastic(),
        }

    def _fresh_stochastic(self):
        if not self._noises:
            return None
        carry = {}
        for name, noise in self._noises.items():
            pattern, random_key, initial, _ = _PATTERNS[name]
            key = random_key(noise.seed)
            carry[name] = {
                pattern: initial(noise, key, self._gfs_setup.trans_config, self._dt),
                "key": key,
            }
        return carry

    def reseed(self, carry, seed):
        """``carry`` with the random keys of ``seed`` and the patterns it has.

        A run continued from it parts from the others at its first step, without
        a jump in the patterns. With two noises, each gets its own key from ``seed``.
        For a carry without a member axis.
        """
        if carry["stochastic"] is None:
            raise ValueError("this model has no noise to reseed: build it with "
                             "stochastic=SPPT(...) or VorticityNoise(...)")
        return {**carry, "stochastic": {
            name: {**noise, "key": _PATTERNS[name][1](seed)}
            for name, noise in carry["stochastic"].items()}}

    def checkpoint(self):
        """As in ``_JaxScanModel``, with the settings of the noise."""
        return {**super().checkpoint(), "stochastic": _noise_settings(self._noises)}

    def restore(self, checkpoint):
        """Continue from ``checkpoint`` (from ``checkpoint()`` on a model built the
        same way), bit for bit. The noise's pattern and key are the checkpoint's, so
        the seed may differ; ``ValueError`` if another setting does."""
        # nothing said: written before climt had noise
        _check_noise_settings(checkpoint.get("stochastic", {}), _noise_settings(self._noises))
        super().restore(checkpoint)

    def _perturb(self, tendencies, grid, full_raw, carry, time_seconds):
        """The noise's step: ``(tendencies, its diagnostics, the next stochastic carry)``.

        SPPT multiplies what the physics made; the random wind is added to that.
        """
        trans_config = self._gfs_setup.trans_config
        dyn_config = self._gfs_setup.dyn_config
        carry = {name: dict(noise) for name, noise in carry.items()}
        for name, noise in self._noises.items():
            pattern, _, _, advance = _PATTERNS[name]
            carry[name][pattern] = advance(carry[name][pattern], noise, carry[name]["key"],
                                           time_seconds, trans_config, self._dt)
        interfaces = self._gfs_in_plans["air_pressure_on_interface_levels"].apply(
            full_raw["air_pressure_on_interface_levels"], xp=jnp)
        thickness = interfaces[:-1] - interfaces[1:]
        diagnostics = {}
        if "sppt" in self._noises:
            tendencies, added = perturb_tendencies(
                tendencies, self._noises["sppt"],
                pattern_on_grid(carry["sppt"]["pattern"], trans_config), self._tapers["sppt"],
                specific_humidity=grid["tracers"][self._tracer_names.index("specific_humidity")],
                layer_pressure_thickness=thickness,
                dt=self._dt, gravity=dyn_config.g, heat_capacity=dyn_config.cp,
            )
            diagnostics.update(added)
        if "vorticity_noise" in self._noises:
            winds = {name: self._gfs_in_plans[name].apply(full_raw[name], xp=jnp)
                     for name in ("eastward_wind", "northward_wind")}
            tendencies, added = add_wind_tendency(
                tendencies, self._noises["vorticity_noise"],
                carry["vorticity_noise"]["streamfunction"], self._tapers["vorticity_noise"],
                trans_config, layer_pressure_thickness=thickness,
                dt=self._dt, gravity=dyn_config.g, **winds,
            )
            diagnostics.update(added)
        return tendencies, diagnostics, carry

    def _step(self, state, params, carry):
        step_index = carry["step_index"]
        time_seconds = carry["time_seconds"]
        next_state, full_raw, tendencies, tendency_diagnostics, new_cached = run_physics_step(
            state,
            self._static_raw,
            params,
            carry["cached"],
            step_index,
            diagnostic_cs=self._diagnostic_components,
            tendency_cs=self._tendency_components,
            dt=self._dt,
            static_inputs=self._entry_static_inputs,
            time=time_seconds,
        )

        gfs_grid = {
            "air_temperature": self._gfs_in_plans["air_temperature"].apply(
                full_raw["air_temperature"], xp=jnp
            ),
            "surface_air_pressure": self._gfs_in_plans["surface_air_pressure"].apply(
                full_raw["surface_air_pressure"], xp=jnp
            ),
            "tracers": jnp.stack(
                [
                    self._gfs_in_plans[name].apply(full_raw[name], xp=jnp)
                    for name in self._tracer_names
                ],
                axis=0,
            ),
        }
        gfs_tends = {
            name: plan.apply(tendencies[name], xp=jnp)
            for name, plan in self._gfs_tend_plans.items()
            if name in tendencies
        }

        stochastic_carry = carry["stochastic"]
        stochastic_diagnostics = {}
        if self._noises:
            gfs_tends, stochastic_diagnostics, stochastic_carry = self._perturb(
                gfs_tends, gfs_grid, full_raw, stochastic_carry, time_seconds)

        next_spec, gfs_out = gfs_step(
            carry["spec_state"], gfs_grid, gfs_tends, self._gfs_setup
        )

        gfs_updates = {
            name: self._gfs_out_plans[name].apply(gfs_out[name], xp=jnp)
            for name in _GFS_OUT_FIELDS
        }
        for idx, name in enumerate(self._tracer_names):
            gfs_updates[name] = self._gfs_out_plans[name].apply(
                gfs_out["tracers"][idx], xp=jnp
            )
        _update_state(next_state, full_raw, gfs_updates)

        non_gfs_updates = {
            name: next_state[name] + value * self._dt
            for name, value in tendencies.items()
            if name not in self._gfs_stepped_names
        }
        if non_gfs_updates:
            _update_state(next_state, full_raw, non_gfs_updates)
        _update_state(next_state, full_raw, tendency_diagnostics)
        _update_state(next_state, full_raw, stochastic_diagnostics)

        surface_carry = carry["surface"]
        if self._surface is not None:
            writes, surface_carry = update_surface(
                full_raw,
                self._surface,
                surface_carry,
                step_index,
                time_seconds + self._dt,
                self._surface_labels,
                params,
                self._surface_static_inputs,
            )
            _update_state(next_state, full_raw, writes)

        next_carry = {
            "step_index": step_index + jnp.asarray(1, dtype=jnp.int32),
            "time_seconds": time_seconds + jnp.asarray(self._dt, dtype=jnp.float64),
            "spec_state": next_spec,
            "cached": new_cached,
            "surface": surface_carry,
            "stochastic": stochastic_carry,
        }
        return next_state, next_carry


#: For each noise: its name in the carry's entry, its key from a seed, its first and its
#: next pattern.
_PATTERNS = {
    "sppt": ("pattern", sppt_key, initial_pattern, next_pattern),
    "vorticity_noise": ("streamfunction", vorticity_key, initial_streamfunction,
                        next_streamfunction),
}


def _as_noises(stochastic):
    """``build_gcm``'s ``stochastic`` as ``{carry name: settings}``, SPPT first."""
    kinds = {SPPT: "sppt", VorticityNoise: "vorticity_noise"}
    given = () if stochastic is None else (
        tuple(stochastic) if isinstance(stochastic, (tuple, list)) else (stochastic,))
    types = [type(noise) for noise in given]
    if (stochastic is not None and not given) or len(set(types)) != len(types) or any(
            kind not in kinds for kind in types):
        raise CompileError(
            "stochastic must be a climt.SPPT, a climt.VorticityNoise, a tuple of one of each, or "
            "None, got {}".format(", ".join(kind.__name__ for kind in types) or "nothing in a "
                                  + type(stochastic).__name__))
    return {name: given[types.index(kind)] for kind, name in kinds.items() if kind in types}


def _noise_settings(noises):
    """``{class name: {setting: value}}`` of the noises, without their seeds, as plain values."""
    settings = {}
    for noise in noises.values():
        values = {field.name: getattr(noise, field.name) for field in dataclasses.fields(noise)}
        del values["seed"]
        settings[type(noise).__name__] = {
            name: tuple(value) if isinstance(value, (tuple, list)) else value
            for name, value in values.items()}
    return settings


def _check_noise_settings(saved, live):
    """``ValueError`` if a checkpoint's noise is not the model's, naming what differs."""
    for kind in sorted(set(saved) | set(live)):
        if (kind in saved) != (kind in live):
            raise ValueError(
                "the checkpoint was written by a model built {} stochastic={}(...), and this "
                "model was built {} it".format(*(
                    ("with", kind, "without") if kind in saved else ("without", kind, "with"))))
        differ = ["{}={!r} in the checkpoint, {!r} here".format(name, saved[kind].get(name), value)
                  for name, value in live[kind].items() if saved[kind].get(name) != value]
        if differ:
            raise ValueError("the checkpoint was written with other settings of {}: {}".format(
                kind, "; ".join(differ)))


def _taper(noise, dyn_config):
    """The noise's taper on the model levels of a column at ``reference_air_pressure``.

    One value per level, the same over mountains and whatever the state: the
    hybrid levels near the surface follow it, and those near the top keep
    their pressure.
    """
    surface = sympl.get_constant("reference_air_pressure", "Pa")
    column = compute_pressure_diagnostics(jnp.log(jnp.full((1, 1), float(surface))), dyn_config)
    return vertical_taper(noise, column.prs[:, 0, 0] / float(surface))


def build_jax_gcm(
    state,
    *,
    timestep,
    tendency_components=(),
    diagnostic_components=(),
    steppers=(),
    surface=None,
    dycore=None,
    stochastic=None,
):
    """Compile components and the JAX GFS dynamical core into a ``JaxGCM``."""
    if steppers:
        raise CompileError(
            "build_gcm does not accept steppers; wrap them in "
            "sympl.TimeDifferencingWrapper and pass them in tendency_components"
        )
    noises = _as_noises(stochastic)
    require_x64()
    dycore_options = _validate_dycore_options(dycore)
    dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
    if noises and dt < 1.0:
        # The noise is numbered by the model time in whole seconds.
        raise CompileError("stochastic needs a timestep of at least 1 s, got {} s: shorter steps "
                           "would share their noise".format(dt))
    backend = sympl.get_backend()

    tracer_names, tracer_props = _get_tracer_specs()
    n_lev, n_lat, n_lon = _validate_gl_grid(state, tracer_names, backend)
    gfs_specs = _gfs_field_specs(n_lev, n_lat, n_lon, tracer_names, tracer_props)

    seen_counts = {}
    diagnostic_cs = translate(
        diagnostic_components, "diagnostic_components", state, dt, seen_counts=seen_counts
    )
    tendency_cs = translate(
        tendency_components, "tendency_components", state, dt, seen_counts=seen_counts
    )
    all_entries = diagnostic_cs + tendency_cs
    _check_duplicate_diagnostics(all_entries)
    for entry in all_entries:
        check_jax_time(entry.component, state["time"])

    spectral_names = set(_GFS_BASE_TEND_NAMES) | set(tracer_names)
    gfs_pressure_names = {"air_pressure", "air_pressure_on_interface_levels"}
    gfs_owned_diag_names = spectral_names | gfs_pressure_names
    for entry in all_entries:
        bad = set(entry.compiled.diagnostics).intersection(gfs_owned_diag_names)
        if bad:
            raise CompileError(
                "{}: may not emit {} as diagnostics; these are owned by GFS "
                "(stepped spectrally or diagnosed from surface_air_pressure)".format(
                    entry.label, ", ".join(sorted(bad))
                )
            )
    for entry in tendency_cs:
        emitted = (
            entry.compiled.outputs if entry.time_differenced else entry.compiled.tendencies
        )
        bad = set(emitted).intersection(gfs_pressure_names)
        if bad:
            raise CompileError(
                "{}: may not emit tendencies for {}; these are diagnosed from "
                "surface_air_pressure by GFS".format(
                    entry.label, ", ".join(sorted(bad))
                )
            )

    raw_np, specs = _collect_initial_raw(all_entries, state, extra_names=tuple(gfs_specs))
    declared_dtypes = _declared_dtypes(all_entries)
    for name, dtype in declared_dtypes.items():
        if name in raw_np and name not in state:
            raw_np[name] = raw_np[name].astype(dtype, copy=False)

    raw_surface = None
    surface_labels = {}
    if surface is not None:
        raw_surface = SurfaceCoupler.build(surface, state, dt, xp=jnp, extra_specs=specs)
        _attach_surface_raw(raw_np, specs, raw_surface, backend)
        surface_labels = {
            s.name: _assign_label(s.model, seen_counts) for s in raw_surface.active}

    for noise, name, units in (
            ("sppt", WATER_TENDENCY, "kg m^-2 s^-1"), ("sppt", ENTHALPY_TENDENCY, "W m^-2"),
            ("vorticity_noise", KINETIC_ENERGY_TENDENCY, "W m^-2")):
        if noise in noises:
            raw_np[name] = np.zeros((n_lat, n_lon))
            specs[name] = ArraySpec(units, ("lat", "lon"), (n_lat, n_lon))

    tendency_keys = collect_tendency_keys(tendency_cs)
    gfs_in_plans, gfs_out_plans, gfs_tend_plans = _build_gfs_plans(
        specs, gfs_specs, tendency_keys, tracer_names, backend
    )
    gfs_setup_grid = _build_gfs_setup_grid(raw_np, gfs_in_plans, tracer_names)
    gfs_options = dict(dycore_options)
    gfs_options["tracer_names"] = tracer_names
    setup, initial_spec_state = gfs_setup(gfs_setup_grid, dt, gfs_options)

    params = extract_jax_params(all_entries, surfaces=[
        (surface_labels[s.name], s.model) for s in (raw_surface.active if raw_surface else ())
    ])
    entry_static_inputs = _build_entry_static_inputs(all_entries, raw_np)
    surface_static_inputs = _build_surface_static_inputs(raw_surface, raw_np)
    static_fields, static_specs = _collect_static_fields(state, raw_np, backend)
    traced_state, static_raw = split_static_and_traced(raw_np)

    return JaxGCM(
        traced_state,
        static_raw,
        specs,
        state["time"],
        timestep,
        diagnostic_cs,
        tendency_cs,
        setup,
        initial_spec_state,
        tracer_names,
        gfs_in_plans,
        gfs_out_plans,
        gfs_tend_plans,
        surface=raw_surface,
        surface_labels=surface_labels,
        params=params,
        entry_static_inputs=entry_static_inputs,
        surface_static_inputs=surface_static_inputs,
        static_fields=static_fields,
        static_specs=static_specs,
        noises=noises,
    )
