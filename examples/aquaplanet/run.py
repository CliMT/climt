"""Three-planet aquaplanet driver: single column and T24 GCM from one component list.

Usage::

    PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \\
        --planet {earth,titan,trappist1e} --mode {column,gcm} \\
        --days 30 --dt 30 --out debug_data/aquaplanet

Each run writes one ``climt.io`` store,
``<out>/<planet>_<mode>[_cork][_<boundary layer>][_seed<n>][_sppt<std>_n<n>][_vort<rate>_n<n>][_jax]/``,
through one ``OutputPlan`` (:func:`make_plan`): daily global and zonal means of
the profiles, daily global means of the surface fields and of the net downward
radiative flux at the top of the atmosphere, and a checkpoint every
``--checkpoint-every`` days and at the end. ``--maps-every`` adds maps on the
model's grid, which tell the day side from the night side. Read it with
``climt.io.open_run(path)``.

Repeating a command continues the run from its newest checkpoint, so a run that
was killed, or one given a larger ``--days``, picks up where it stopped. The JAX
models restore themselves from the plan's checkpoint (bit for bit). The numba
paths are plain sympl loops: the plan's checkpoint holds its own means and the
store's commit point, and this script saves the loop's state beside it
(``loop_state.pkl``); a resumed loop restarts Adams-Bashforth at first order,
so it continues the run but does not repeat it bit for bit.
"""
from __future__ import annotations

import argparse
from datetime import timedelta
import json
import os
from pathlib import Path
import pickle
import sys
import time

import numpy as np
from sympl import AdamsBashforth, TimeDifferencingWrapper, get_constant

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
MAIN_REPO_ROOT = (
    REPO_ROOT.parent.parent if REPO_ROOT.parent.name == ".worktrees" else REPO_ROOT
)
DEFAULT_OUT = str(MAIN_REPO_ROOT / "debug_data" / "aquaplanet")

from climt import SPPT, VorticityNoise, get_grid  # noqa: E402
from climt._core.condensibles import get_condensible_constants  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint,
    Derived,
    Every,
    GlobalMean,
    Max,
    Mean,
    Output,
    OutputPlan,
    ZonalMean,
    latest_checkpoint,
    open_run,
)
from examples.aquaplanet.planets import (  # noqa: E402
    BOUNDARY_LAYERS,
    CORK_RADIATION_NOTE,
    OCEAN_INTERVAL,
    PLANETS,
    RADIATION,
    RADIATION_INTERVAL,
    activate,
    check_boundary_layer,
    make_physics,
    make_state,
    make_surface,
    radiative_methane,
)

MODES = ("column", "gcm")
BACKENDS = ("numba", "jax")
PROFILE_FIELDS = (
    "air_temperature",
    "specific_humidity",
    "eastward_wind",
    "cloud_area_fraction_in_atmosphere_layer",
)
SCALAR_FIELDS = (
    "surface_temperature",
    "convective_precipitation_rate",
    "stratiform_precipitation_rate",
    "ocean_freezing_floor_heat_flux",
)
_TOA_FIELDS = (
    "downwelling_shortwave_flux_in_air",
    "upwelling_shortwave_flux_in_air",
    "downwelling_longwave_flux_in_air",
    "upwelling_longwave_flux_in_air",
)
DAY = timedelta(days=1)


def _validate_inputs(
    planet: str,
    mode: str,
    days: int,
    dt_minutes: float,
    radiation: str,
    backend: str,
) -> timedelta:
    if planet not in PLANETS:
        raise ValueError(f"Unknown planet {planet!r}; expected one of {tuple(PLANETS)}")
    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}; expected one of {MODES}")
    if radiation not in RADIATION:
        raise ValueError(
            f"Unknown radiation scheme {radiation!r}; expected one of {RADIATION}"
        )
    if backend not in BACKENDS:
        raise ValueError(
            f"Unknown backend {backend!r}; expected one of {BACKENDS}"
        )
    if backend == "jax" and radiation != "cork":
        raise ValueError(
            f"JAX backend requires --radiation cork (CORK clear-sky radiation); "
            f"got radiation={radiation!r}."
        )
    if days < 1:
        raise ValueError(f"days must be >= 1, got {days}")
    if dt_minutes <= 0:
        raise ValueError(f"dt_minutes must be positive, got {dt_minutes}")
    dt = timedelta(minutes=dt_minutes)
    for label, interval in (
        ("one day", DAY),
        ("the radiation interval (1 h)", RADIATION_INTERVAL),
        ("the ocean interval (1 h)", OCEAN_INTERVAL),
    ):
        if interval % dt != timedelta(0):
            raise ValueError(
                f"Time step {dt_minutes} min must divide {label} ({interval})"
            )
    return dt


def make_column_stepper(physics: list) -> tuple[AdamsBashforth, list]:
    """The column's time stepping: Adams-Bashforth on the tendencies, Steppers on their own.

    Returns ``(stepper, steppers)``. The physics list wraps two Steppers
    (``HuangCondensation`` and the boundary layer) in ``TimeDifferencingWrapper``
    because GFS takes only tendency components. In the column they step
    themselves, in list order, after the Adams-Bashforth step, as in climt's
    other column models. Left inside Adams-Bashforth, their tendencies,
    (x_implicit - x) / dt, are extrapolated by the order-3 weights and grow a
    2-dt mode in the lowest levels: TRAPPIST-1e's column reached
    q = -2 g/kg on day 32 at dt = 15 min.
    """
    steppers = [c._implicit for c in physics if isinstance(c, TimeDifferencingWrapper)]
    tendencies = [c for c in physics if not isinstance(c, TimeDifferencingWrapper)]
    return AdamsBashforth(*tendencies), steppers


def _make_jax_model(
    mode: str,
    p,
    grid: dict,
    physics: list,
    surface,
    dt: timedelta,
    seed: int = 0,
    stochastic=None,
):
    """``(initial state, built model)``. ``stochastic`` (GCM only) is ``build_gcm``'s.

    The GCM's state also has the temperature and humidity at 2 m and the wind at
    10 m. They are of the state each step starts from, with the drag that the
    boundary layer reported in the step before.
    """
    import jax

    jax.config.update("jax_enable_x64", True)
    from climt import (
        SurfaceLayerDiagnostics, build_column_model, build_gcm, get_default_state)

    if mode == "gcm":
        from gfs_dynamical_core.component_jax import GFSDynamicsJAX

        dycore = GFSDynamicsJAX(physics, number_of_damped_levels=3)
        state = make_state(p, grid, physics, surface, dycore=dycore, seed=seed)
        near_surface = SurfaceLayerDiagnostics(diagnostics=[])
        for name, field in get_default_state([near_surface], grid_state=grid).items():
            state.setdefault(name, field)
        state.update(surface.prime(state, recompute=True))
        model = build_gcm(
            state,
            timestep=dt,
            tendency_components=physics,
            diagnostic_components=[near_surface],
            surface=surface,
            dycore=dict(number_of_damped_levels=3),
            stochastic=stochastic,
            backend="jax",
        )
    else:
        state = make_state(p, grid, physics, surface)
        state.update(surface.prime(state, recompute=True))
        # Match make_column_stepper: keep wrapped Steppers out of Adams-Bashforth.
        steppers = [c._implicit for c in physics if isinstance(c, TimeDifferencingWrapper)]
        tendencies = [c for c in physics if not isinstance(c, TimeDifferencingWrapper)]
        model = build_column_model(
            state,
            timestep=dt,
            tendency_components=tendencies,
            steppers=steppers,
            surface=surface,
            backend="jax",
        )
    return state, model


def _toa_net_downward_flux(
    xp,
    downwelling_shortwave_flux_in_air,
    upwelling_shortwave_flux_in_air,
    downwelling_longwave_flux_in_air,
    upwelling_longwave_flux_in_air,
):
    """Net downward radiative flux at the model top, W m^-2.

    The fluxes are on ``(interface_levels, lat, lon)``, the state's order in both
    backends, and the last interface is the model top.
    """
    return (
        downwelling_shortwave_flux_in_air[-1] - upwelling_shortwave_flux_in_air[-1]
    ) + (downwelling_longwave_flux_in_air[-1] - upwelling_longwave_flux_in_air[-1])


TOA_NET_FLUX = Derived(
    "toa_net_downward_radiative_flux",
    "W m^-2",
    ("lat", "lon"),
    _TOA_FIELDS,
    _toa_net_downward_flux,
)
OUTGOING_LONGWAVE = Derived(
    "toa_outgoing_longwave_flux",
    "W m^-2",
    ("lat", "lon"),
    ("upwelling_longwave_flux_in_air",),
    lambda xp, upwelling_longwave_flux_in_air: upwelling_longwave_flux_in_air[-1],
)
GLOBAL_MEANS = "time_mean_1d_global_mean"
ZONAL_MEANS = "time_mean_1d_zonal_mean"
MAPS = "time_mean_maps"
MAXIMA = "time_max_maps"
MAP_FIELDS = (
    "air_temperature",
    "specific_humidity",
    "cloud_area_fraction_in_atmosphere_layer",
    "air_pressure",
    "latitude",
    "longitude",
    "surface_temperature",
    "surface_upward_latent_heat_flux",
    "surface_upward_sensible_heat_flux",
    "convective_precipitation_rate",
    "stratiform_precipitation_rate",
)
LOOP_STATE = "loop_state.pkl"


def _convective_depth() -> Derived:
    """YSU's depth where the surface's flux of buoyancy is upward, 0 elsewhere.

    Only there is ``boundary_layer_height`` the depth of a mixed layer. Vapour is
    lighter than air, so over a slightly cooler sea evaporation alone can drive one.
    """
    vapour = (
        (get_constant("gas_constant_of_vapor_phase", "J/kg/K")
         / get_constant("gas_constant_of_dry_air", "J/kg/K") - 1.0)
        * get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        / get_condensible_constants().Lv      # what YSUBoundaryLayer makes the flux of vapour with
    )

    def depth(xp, boundary_layer_height, air_temperature,
              surface_upward_sensible_heat_flux, surface_upward_latent_heat_flux):
        buoyancy = (surface_upward_sensible_heat_flux
                    + vapour * air_temperature[0] * surface_upward_latent_heat_flux)
        return xp.where(buoyancy > 0, boundary_layer_height, 0.0)

    return Derived("convective_boundary_layer_height", "m", ("lat", "lon"),
                   ("boundary_layer_height", "air_temperature",
                    "surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux"), depth)


def make_plan(run_dir, checkpoint_every: int, maps_every: int = 0,
              boundary_layer: str = "louis") -> OutputPlan:
    """The run's output: one plan, the same for both backends and both modes.

    The global means also average ``air_pressure``, the pressure of each model
    level for the figure, and the zonal means average ``latitude``, the
    latitude of each row. ``checkpoint_every`` is in days; 0 writes no
    checkpoint, so the run cannot be continued.

    ``maps_every`` (days; 0 for none) adds means on the model's own grid. They
    are opt-in because a run can only be continued with the outputs it began
    with. YSU's depth of the boundary layer is among them; ``StableBoundaryLayer``
    has none. A mean hides a layer that is deep for an hour, so for YSU a second
    output has the largest depth of any step in the same periods: over all steps,
    and over those with an upward flux of buoyancy (0 where there is none).
    """
    daily_mean = Mean(Every(days=1))
    outputs = [
        Output(
            GLOBAL_MEANS,
            PROFILE_FIELDS + ("air_pressure",) + SCALAR_FIELDS + (TOA_NET_FLUX,),
            [GlobalMean(), daily_mean],
        ),
        Output(
            ZONAL_MEANS,
            PROFILE_FIELDS + ("air_pressure", "latitude"),
            [ZonalMean(), daily_mean],
        ),
    ]
    if maps_every:
        depth = () if boundary_layer == "louis" else ("boundary_layer_height",)
        outputs.append(Output(
            MAPS, MAP_FIELDS + depth + (OUTGOING_LONGWAVE, TOA_NET_FLUX),
            [Mean(Every(days=maps_every))]))
        if depth:
            outputs.append(Output(MAXIMA, depth + (_convective_depth(),), [Max(Every(days=maps_every))]))
    if checkpoint_every:
        outputs.append(Checkpoint(Every(days=checkpoint_every)))
    return OutputPlan(run_dir, outputs, resume="latest")


def _save_loop_state(run_dir: Path, state: dict) -> None:
    """Put the sympl loop's state beside the plan's newest checkpoint, if the
    plan has just written one at ``state["time"]``."""
    newest = latest_checkpoint(run_dir)
    if newest is None or (newest / LOOP_STATE).is_file():
        return
    with open(newest / "checkpoint.pkl", "rb") as f:
        if pickle.load(f)["time"] != state["time"]:
            return
    tmp = newest / (LOOP_STATE + ".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(dict(state), f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, newest / LOOP_STATE)


def _loop_state_to_resume(run_dir: Path) -> dict | None:
    """The loop state saved with the checkpoint the plan will resume from, or None."""
    newest = latest_checkpoint(run_dir)
    if newest is None:
        return None
    path = newest / LOOP_STATE
    if not path.is_file():
        raise RuntimeError(
            f"{newest} holds the plan's checkpoint but not {LOOP_STATE}, the sympl "
            f"loop's state; delete that directory to continue from the checkpoint before it"
        )
    with open(path, "rb") as f:
        return pickle.load(f)


def _write_attributes(run_dir: Path, attrs: dict) -> None:
    """What the store does not record (planet, radiation, tables), in
    ``attributes.json``; written once, by the run that creates the store."""
    run_dir.mkdir(parents=True, exist_ok=True)
    path = run_dir / "attributes.json"
    if path.exists():
        return
    tmp = run_dir / "attributes.json.tmp"
    tmp.write_text(json.dumps(attrs, indent=1))
    os.replace(tmp, path)


_GUARDS = ("air_temperature", "surface_temperature", "eastward_wind")


def _check_finite(fields: dict, label: str, when: str, dt_minutes: float) -> None:
    for name in _GUARDS:
        if not np.all(np.isfinite(np.asarray(fields[name]))):
            raise FloatingPointError(
                f"{label} went non-finite {when} (dt={dt_minutes} min, field={name})"
            )


def _report(run_dir: Path, label: str, day: int, days: int, t0: float) -> None:
    """Print the newest daily global means from the store."""
    ds = open_run(run_dir)[GLOBAL_MEANS].isel(time=-1)
    print(
        f"[{label}] day {day:4d}/{days} "
        f"Ts={float(ds['surface_temperature']):6.2f} K "
        f"TOA={float(ds['toa_net_downward_radiative_flux']):+7.2f} W/m2 "
        f"floor={float(ds['ocean_freezing_floor_heat_flux']):6.2f} W/m2 "
        f"[{time.time() - t0:.1f} s]",
        flush=True,
    )


def _run_numba(plan, run_dir, label, mode, p, grid, physics, surface, dt, dt_minutes,
               days, report_every, seed) -> None:
    """Step a sympl loop and hand every post-step state to ``plan.monitor``."""
    # The only difference between column and GCM is the grid and the stepper.
    # GFS takes the whole list; in the column the wrapped Steppers step themselves.
    if mode == "gcm":
        from gfs_dynamical_core import GFSDynamicalCore

        stepper, steppers = GFSDynamicalCore(physics, number_of_damped_levels=3), []
    else:
        stepper, steppers = make_column_stepper(physics)

    state = make_state(p, grid, physics, surface, dycore=stepper if mode == "gcm" else None,
                       seed=seed)
    state.update(surface.prime(state, recompute=True))
    if "ocean_freezing_floor_heat_flux" not in state:
        # The ocean reports its floor heat when it first steps, at the end of
        # its first coupling interval; until then it has added none. The plan
        # binds to the fields of the first state it is given.
        floor = state["surface_temperature"].copy(deep=True)
        floor.values[...] = 0.0
        floor.attrs["units"] = "W m^-2"
        state["ocean_freezing_floor_heat_flux"] = floor
    start = state["time"]
    end = start + days * DAY
    saved = _loop_state_to_resume(run_dir)
    if saved is not None:
        # The plan resumes from the same checkpoint at its first store. Fresh
        # components on the saved state: the surface keeps the saved fluxes
        # (checkpoints fall on its coupling boundaries) and Adams-Bashforth
        # restarts at first order.
        state = saved
        state.update(surface.prime(state))
        print(f"[{label}] continuing from {state['time']}", flush=True)

    monitor = plan.monitor(dt)
    t0 = time.time()
    for _ in range((end - state["time"]) // dt):
        radiative_methane(state)
        diagnostics, new_state = stepper(state, dt)
        state.update(new_state)
        state.update(diagnostics)
        for component in steppers:
            diagnostics, new_state = component(state, dt)
            state.update(new_state)
            state.update(diagnostics)
        state["time"] += dt
        state.update(surface(state))
        elapsed = state["time"] - start
        _check_finite(
            {name: state[name].values for name in _GUARDS},
            label, f"on day {elapsed // DAY + 1} at {state['time']}", dt_minutes,
        )
        monitor.store(state)
        if elapsed % DAY == timedelta(0):
            _save_loop_state(run_dir, state)
            day = elapsed // DAY
            if day % report_every == 0 or day == 1 or day == days:
                _report(run_dir, label, day, days, t0)
    plan.close()
    _save_loop_state(run_dir, state)


def _run_jax(plan, run_dir, label, mode, p, grid, physics, surface, dt, dt_minutes,
             days, report_every, seed, stochastic=None) -> None:
    """Run the built JAX model day by day with ``run_until``."""
    _, model = _make_jax_model(mode, p, grid, physics, surface, dt, seed, stochastic)
    start = model.time
    end = start + days * DAY
    # No steps: with a checkpoint in the store this restores the model from it.
    model.run_until(start, outputs=plan)
    if model.time != start:
        print(f"[{label}] continuing from {model.time}", flush=True)
    t0 = time.time()
    while model.time < end:
        target = min(model.time - (model.time - start) % DAY + DAY, end)
        model.run_until(target, outputs=plan)
        day = (model.time - start) // DAY
        # A blow-up is seen at the end of the day, after that day's means are
        # committed: the means propagate NaN, so the bad day shows NaN.
        _check_finite(model.state, label, f"on day {day}", dt_minutes)
        if day % report_every == 0 or day == 1 or day == days:
            _report(run_dir, label, day, days, t0)
    plan.close()


def run(
    planet: str,
    mode: str,
    days: int | None = None,
    dt_minutes: float | None = None,
    out: str = DEFAULT_OUT,
    nx: int | None = None,
    ny: int = 40,
    nz: int = 25,
    report_every: int = 10,
    radiation: str = "socrates",
    checkpoint_every: int = 30,
    backend: str = "numba",
    boundary_layer: str = "louis",
    maps_every: int = 0,
    seed: int = 0,
    sppt: float = 0.0,
    sppt_seed: int = 0,
    vorticity_noise: float = 0.0,
    noise_seed: int = 0,
) -> str:
    """Run one planet in column or GCM mode until day ``days``; return the store's path.

    The store is
    ``<out>/<planet>_<mode>[_cork][_<boundary layer>][_seed<n>][_sppt<std>_n<n>][_vort<rate>_n<n>][_jax]``
    (see :func:`make_plan`); the default boundary layer and seed are not named there.
    ``sppt`` (JAX GCM only) is the standard deviation of SPPT's random factor on the
    physics tendencies, 0 for none, and ``sppt_seed`` the seed of its noise.
    ``vorticity_noise`` (JAX GCM only) is the kinetic energy that a random wind without
    divergence gives the air (``climt.VorticityNoise``), m^2 s^-3, 0 for none, and
    ``noise_seed`` its seed. The two may be combined.
    ``seed`` (GCM only) draws other random winds for the start: runs that differ in
    nothing else show how much a difference between two runs can owe to chance.
    Every day's means are committed when the day ends, so a crash or a kill
    keeps the days before it. A blow-up stops the run with
    ``FloatingPointError``: the numba loop checks every step, so the day it
    blows up is not committed; the JAX models are checked at the end of each
    day, after that day is committed, and its means show NaN (the means
    propagate NaN). A checkpoint is written every
    ``checkpoint_every`` days (0: none) and at the end; calling ``run`` again
    with the same arguments continues from the newest one, and does nothing
    if the run has reached ``days``. Without a checkpoint, a store that holds
    output is refused (delete it to start again).
    """
    if planet in PLANETS:
        if days is None:
            days = PLANETS[planet].days
        if dt_minutes is None:
            dt_minutes = PLANETS[planet].timestep_minutes
    dt = _validate_inputs(planet, mode, days, dt_minutes, radiation, backend)
    if checkpoint_every < 0:
        raise ValueError(f"checkpoint_every must be >= 0, got {checkpoint_every}")
    if maps_every < 0:
        raise ValueError(f"maps_every must be >= 0, got {maps_every}")
    if seed and mode == "column":
        raise ValueError("a column has no random start: seed is for mode='gcm'")
    for name, value in (("sppt", sppt), ("vorticity_noise", vorticity_noise)):
        if value and (mode != "gcm" or backend != "jax"):
            raise ValueError(f"{name} is for mode='gcm' with backend='jax', not mode={mode!r} "
                             f"with backend={backend!r}")
    noises = ()
    if sppt:
        noises += (SPPT(standard_deviation=sppt, seed=sppt_seed),)
    elif sppt_seed:
        raise ValueError("sppt_seed is the seed of SPPT's noise: it needs sppt > 0")
    if vorticity_noise:
        noises += (VorticityNoise(energy_input_rate=vorticity_noise, seed=noise_seed),)
    elif noise_seed:
        raise ValueError("noise_seed is the seed of the random wind: it needs vorticity_noise > 0")
    check_boundary_layer(PLANETS[planet], radiation, boundary_layer)
    if nx is None:
        nx = 2 * ny - 1 if backend == "jax" else 80

    p = activate(planet, radiation=radiation)
    physics = make_physics(p, radiation=radiation, boundary_layer=boundary_layer)
    surface = make_surface(p)
    grid = (
        get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=p.surface_pressure)
        if mode == "gcm"
        else get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=p.surface_pressure)
    )

    suffix = "_cork" if radiation == "cork" else ""
    if boundary_layer != "louis":
        suffix += f"_{boundary_layer}"
    if seed:
        suffix += f"_seed{seed}"
    if sppt:
        suffix += f"_sppt{sppt:g}_n{sppt_seed}"
    if vorticity_noise:
        suffix += f"_vort{vorticity_noise:g}_n{noise_seed}"
    backend_suffix = "_jax" if backend == "jax" else ""
    label = f"{planet}_{mode}{suffix}{backend_suffix}"
    run_dir = Path(out) / label
    attrs = dict(
        planet=planet,
        mode=mode,
        radiation=radiation,
        backend=backend,
        boundary_layer=boundary_layer,
        seed=seed,
        sppt=float(sppt),
        sppt_seed=sppt_seed,
        vorticity_noise=float(vorticity_noise),
        noise_seed=noise_seed,
        dt_minutes=float(dt_minutes),
        stellar_irradiance=float(p.stellar_irradiance),
        surface_pressure=float(p.surface_pressure),
        floor_temperature=float(p.floor),
    )
    if radiation == "cork":
        attrs.update(
            cork_sw_table=p.cork_sw_table,
            cork_lw_table=p.cork_lw_table,
            radiation_note=CORK_RADIATION_NOTE,
        )
    else:
        attrs.update(sw_file=p.sw_file, lw_file=p.lw_file)
    _write_attributes(run_dir, attrs)

    plan = make_plan(run_dir, checkpoint_every, maps_every, boundary_layer)
    arguments = (plan, run_dir, label, mode, p, grid, physics, surface, dt, dt_minutes,
                 days, report_every, seed)
    if backend == "jax":
        _run_jax(*arguments, stochastic=noises or None)
    else:
        _run_numba(*arguments)
    print(f"wrote {run_dir}", flush=True)
    return str(run_dir)


def main(argv: list[str] | None = None) -> str:
    """The command line; returns the run's store path."""
    parser = argparse.ArgumentParser(
        description="Run Earth, Titan, or TRAPPIST-1e aquaplanet in column or GCM mode."
    )
    parser.add_argument("--planet", required=True, choices=tuple(PLANETS))
    parser.add_argument("--mode", required=True, choices=MODES)
    parser.add_argument("--days", type=int, default=None)
    parser.add_argument("--dt", type=float, default=None, dest="dt_minutes")
    parser.add_argument("--radiation", default="socrates", choices=RADIATION)
    parser.add_argument("--backend", default="numba", choices=BACKENDS)
    parser.add_argument("--boundary-layer", default="louis", choices=BOUNDARY_LAYERS)
    parser.add_argument("--out", default=DEFAULT_OUT)
    parser.add_argument("--nx", type=int, default=None)
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--nz", type=int, default=25)
    parser.add_argument("--report-every", type=int, default=10)
    parser.add_argument("--checkpoint-every", type=int, default=30)
    parser.add_argument("--maps-every", type=int, default=0,
                        help="days in each mean on the model's grid (default 0: no maps)")
    parser.add_argument("--seed", type=int, default=0,
                        help="of the random winds a GCM starts with")
    parser.add_argument("--sppt", type=float, default=0.0, metavar="STD",
                        help="standard deviation of SPPT's random factor on the physics "
                             "tendencies (default 0: off; JAX GCM only)")
    parser.add_argument("--sppt-seed", type=int, default=0, metavar="N",
                        help="of SPPT's noise")
    parser.add_argument("--vorticity-noise", type=float, default=0.0, metavar="RATE",
                        help="kinetic energy that a random wind without divergence gives the "
                             "air, m^2 s^-3 (climt.VorticityNoise, whose default is 1e-5; "
                             "default 0: off; JAX GCM only)")
    parser.add_argument("--noise-seed", type=int, default=0, metavar="N",
                        help="of the random wind")
    args = parser.parse_args(argv)
    return run(
        planet=args.planet,
        mode=args.mode,
        days=args.days,
        dt_minutes=args.dt_minutes,
        out=args.out,
        nx=args.nx,
        ny=args.ny,
        nz=args.nz,
        report_every=args.report_every,
        radiation=args.radiation,
        checkpoint_every=args.checkpoint_every,
        backend=args.backend,
        boundary_layer=args.boundary_layer,
        maps_every=args.maps_every,
        seed=args.seed,
        sppt=args.sppt,
        sppt_seed=args.sppt_seed,
        vorticity_noise=args.vorticity_noise,
        noise_seed=args.noise_seed,
    )


if __name__ == "__main__":
    main()
