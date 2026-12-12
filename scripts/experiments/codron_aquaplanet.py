"""Aquaplanet comparison: pure slab ocean against the Codron two-layer ocean.

Task 7 of docs/superpowers/plans/2026-12-12-codron-ocean.md.

The atmosphere is ``GFSDynamicalCore`` with ``GrayLongwaveRadiation``
(``Frierson06LongwaveOpticalDepth``), prescribed constant equinoctial
shortwave forcing (transparent atmosphere), Emanuel convection, grid-scale
condensation and ``SimpleBoundaryLayer`` (bulk surface fluxes). The shortwave
forcing is zero-obliquity diurnal-mean equinox insolation
``(1 - alpha) * (1361 / pi) * cos(lat)`` with effective planetary albedo
``alpha = 0.28`` (~245 W m^-2 global mean), written into
``downwelling_shortwave_flux_in_air`` and ``upwelling_shortwave_flux_in_air``
uniformly across interface levels so both the surface forcing accumulator and
TOA energy budget see the exact same net shortwave flux. The ocean is
``CodronOcean`` stepped by its own ``build_column_model`` once per coupling
interval, forced by the means of the atmosphere's surface heat flux and wind
stress over that interval (``SurfaceForcingAccumulator``). The slab arm is the
same class with all four transport flags off.

Calendar: a model year is 360 days and a model month 30 days (there is no
seasonal cycle).

Resolution: 96 x 48 (T30, about 3.75 deg, the paper's latitude spacing),
dt = 600 s, gray longwave every step (configurable via ``--radiation-every``),
ocean coupling every hour. The smoke test (2026-12-12, single arm) measured
9.4–9.6 s per model day at 96 x 48 (~28 h / 1.17 days per 30-year arm, ~2.35
days total for both arms run sequentially), compared to 13.2 s/day at 128 x 62
and 29.2 s/day for RRTMG at 96 x 48.

Restart: ``--restart latest`` resumes from the newest checkpoint in the
output directory, or starts from the initial conditions if there is none, so
the same command can be repeated after any interruption. A checkpoint holds
the whole sympl state, the ocean model's state and the running means. The
GFS core advances with a one-step IMEX Runge-Kutta scheme and transforms its
grid fields to spectral space on every call, and checkpoints fall on coupling
and radiation boundaries, so a restarted run repeats a continuous one
exactly: a run stopped by SIGTERM after day 2 and resumed matched a
continuous 3-day run bit for bit in every field (same thread counts). SIGTERM or SIGINT writes a checkpoint
at the end of the current model day and exits.

Outputs, under --output (default debug_data/codron_aquaplanet/<ocean>/):
- run.log: progress every --log-every-days (default 30: every model month):
  date, s per model day, global-mean Ts and Td, ocean energy-closure error;
  the climt-fortran extensions must be importable (PYTHONPATH to fortran/);
- zonal_means/zm_dNNNNN.nc: means over each --mean-every-days period
  (default 30) of zonal means, ending on model day NNNNN;
- annual_2d/year_NNN.nc: 2-D means over each 360-day model year;
- checkpoints/ckpt_dNNNNN.pkl: written every --checkpoint-every-days
  (default 360) and at the end of the run; the newest --keep-checkpoints
  are kept.

Example::

    JAX_PLATFORMS=cpu conda run -n climt python \\
        scripts/experiments/codron_aquaplanet.py --ocean codron --years 30 \\
        --restart latest
"""
import argparse
import glob
import logging
import math
import os
import pickle
import signal
import sys
import time as wallclock
from datetime import timedelta

import numpy as np

OUTPUT_ROOT = "/Users/joymonteiro/github/climt/debug_data/codron_aquaplanet"
DAYS_PER_YEAR = 360
DAYS_PER_MONTH = 30
SOLAR_CONSTANT = 1361.0
DEFAULT_PLANETARY_ALBEDO = 0.28
# Energy closure of one ocean coupling step: |Σ A ρc (Hs ΔTs + Hd ΔTd) − dt Σ A F|
# is bounded by CLOSURE_ULPS · eps · Σ A ρc (Hs|Ts| + Hd|Td|). Each ΔT is the
# difference of ~290 K values updated by a handful of rounded operations per
# sub-step (Ekman, GM, diffusion, surface flux, convective adjustment), so a
# worst-case, fully correlated round-off is a few eps of the heat content; 16
# leaves headroom for one sub-step per coupling step. At 128 x 62 this bound is
# ~4e11 J, while a 1 W m^-2 leak through one cell for one hour is ~2e14 J.
CLOSURE_ULPS = 16.0
EPS = np.finfo(float).eps

LOG = logging.getLogger("codron_aquaplanet")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--ocean", choices=("slab", "codron"), required=True)
    p.add_argument("--years", type=float, default=30.0)
    p.add_argument("--days", type=int, default=None,
                   help="Total model days; overrides --years.")
    p.add_argument("--nx", type=int, default=96)
    p.add_argument("--ny", type=int, default=48)
    p.add_argument("--timestep", type=float, default=600.0, help="seconds")
    p.add_argument("--coupling-steps", type=int, default=6)
    p.add_argument("--radiation-every", type=int, default=1)
    p.add_argument("--albedo", type=float, default=DEFAULT_PLANETARY_ALBEDO,
                   help="Effective planetary albedo for constant equinoctial SW.")
    p.add_argument("--output", default=None,
                   help="Default: {}/<ocean>".format(OUTPUT_ROOT))
    p.add_argument("--restart", default=None,
                   help="'latest' (newest checkpoint in --output, else start "
                        "fresh) or the path of a checkpoint.")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--checkpoint-every-days", type=int, default=DAYS_PER_YEAR)
    p.add_argument("--keep-checkpoints", type=int, default=2)
    p.add_argument("--mean-every-days", type=int, default=DAYS_PER_MONTH)
    p.add_argument("--log-every-days", type=int, default=DAYS_PER_MONTH)
    args = p.parse_args(argv)
    if args.output is None:
        args.output = os.path.join(OUTPUT_ROOT, args.ocean)
    args.output = os.path.abspath(args.output)
    if args.days is None:
        args.days = int(round(args.years * DAYS_PER_YEAR))
    steps_per_day = 86400.0 / args.timestep
    if not steps_per_day.is_integer():
        p.error("--timestep must divide one day")
    args.steps_per_day = int(steps_per_day)
    for name in ("coupling_steps", "radiation_every"):
        if args.steps_per_day % getattr(args, name):
            p.error("--{} must divide the {} steps of a day".format(
                name.replace("_", "-"), args.steps_per_day))
    return args


# ---------------------------------------------------------------------------
# Model construction
# ---------------------------------------------------------------------------

def build_components(args):
    import climt
    from gfs_dynamical_core import GFSDynamicalCore
    from sympl import TimeDifferencingWrapper, UpdateFrequencyWrapper

    dt = timedelta(seconds=args.timestep)
    lw_radiation = climt.GrayLongwaveRadiation()
    if args.radiation_every > 1:
        lw_radiation = UpdateFrequencyWrapper(
            lw_radiation, args.radiation_every * dt)
    dycore = GFSDynamicalCore(
        [
            lw_radiation,
            climt.EmanuelConvection(),
            TimeDifferencingWrapper(climt.GridScaleCondensation()),
            TimeDifferencingWrapper(climt.SimpleBoundaryLayer(surface_fluxes="bulk")),
        ],
        number_of_damped_levels=5,
    )
    if args.ocean == "codron":
        ocean = climt.CodronOcean()
    else:
        ocean = climt.CodronOcean(ekman=False, gent_mcwilliams=False,
                                  diffusion=False, convective_adjustment=False)
    return (dycore, ocean, climt.Frierson06LongwaveOpticalDepth(),
            climt.SurfaceLayerDiagnostics())


def initial_state(args, dycore, ocean, lw_optical_depth):
    import climt
    from climt._core.util import calculate_q_sat
    from sympl import DataArray, get_constant

    state = climt.get_default_state([dycore, ocean],
                                    grid_state=climt.get_grid(nx=args.nx, ny=args.ny))
    lat = np.radians(state["latitude"].values)
    # Prescribed constant zero-obliquity diurnal-mean equinox SW forcing
    # (transparent atmosphere): net SW = (1 - alpha) * (S0 / pi) * cos(lat)
    # uniformly from TOA to surface (~245 W m^-2 global mean at alpha = 0.28).
    p_int = state["air_pressure_on_interface_levels"]
    sw_down_2d = (SOLAR_CONSTANT / math.pi) * np.cos(lat)
    sw_up_2d = args.albedo * sw_down_2d
    sw_down = np.broadcast_to(sw_down_2d[np.newaxis, :, :], p_int.shape).copy()
    sw_up = np.broadcast_to(sw_up_2d[np.newaxis, :, :], p_int.shape).copy()
    state["downwelling_shortwave_flux_in_air"] = DataArray(
        sw_down, dims=p_int.dims, attrs={"units": "W m^-2"})
    state["upwelling_shortwave_flux_in_air"] = DataArray(
        sw_up, dims=p_int.dims, attrs={"units": "W m^-2"})

    ts = 300.0 - 40.0 * np.sin(lat) ** 2
    state["surface_temperature"].values[:] = ts
    state["deep_ocean_temperature"].values[:] = (2.0 / 3.0) * ts + (1.0 / 3.0) * 271.35
    rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
    rv = get_constant("gas_constant_of_vapor_phase", "J/kg/degK")
    state["surface_specific_humidity"].values[:] = calculate_q_sat(
        ts, state["surface_air_pressure"].values, rd, rv)
    rng = np.random.default_rng(args.seed)
    u = state["eastward_wind"]
    u.values[:] = u.values + 1e-2 * rng.standard_normal(u.shape)
    state.update(lw_optical_depth(state))
    return state


def build_ocean_model(state, ocean, args):
    import climt
    return climt.build_column_model(
        state, timestep=timedelta(seconds=args.coupling_steps * args.timestep),
        steppers=[ocean])


def cell_area(state):
    """Cell areas (m^2) in the state's (lat, lon) order, as the ocean uses them."""
    from sympl import get_constant
    from climt._components.codron_ocean.geometry import build_ocean_grid, to_model_order
    grid = build_ocean_grid(np.asarray(state["latitude"].values, dtype=float),
                            np.asarray(state["longitude"].values, dtype=float),
                            np.asarray(state["area_type"].values).astype(str),
                            get_constant("planetary_radius", "m"),
                            get_constant("planetary_rotation_rate", "s^-1"))
    return np.ascontiguousarray(to_model_order(grid.area, grid)), \
        np.ascontiguousarray(to_model_order(grid.sea, grid)) > 0


# ---------------------------------------------------------------------------
# Running means
# ---------------------------------------------------------------------------

# Fields sampled after every atmosphere step: name -> function(state) -> 2-D.
def _precip(state, dt):
    conv = state["convective_precipitation_rate"].to_units("mm day^-1").values
    amount = state["precipitation_amount"].to_units("kg m^-2").values
    return conv + amount / dt * 86400.0


STEP_FIELDS = (
    ("precipitation_rate", "mm day^-1"),
    ("convective_precipitation_rate", "mm day^-1"),
    ("air_temperature_at_2m", "degK"),
    ("specific_humidity_at_2m", "kg/kg"),
    ("eastward_wind_at_10m", "m s^-1"),
    ("northward_wind_at_10m", "m s^-1"),
    ("surface_upward_latent_heat_flux", "W m^-2"),
    ("surface_upward_sensible_heat_flux", "W m^-2"),
    ("toa_net_downward_radiative_flux", "W m^-2"),
    ("toa_outgoing_longwave_flux", "W m^-2"),
)

# Fields sampled after every ocean step (from the ocean model's state).
COUPLING_FIELDS = (
    ("surface_temperature", "degK"),
    ("deep_ocean_temperature", "degK"),
    ("surface_net_downward_heat_flux", "W m^-2"),
    ("surface_downward_eastward_stress", "N m^-2"),
    ("surface_downward_northward_stress", "N m^-2"),
    ("ocean_heat_convergence_from_ekman", "W m^-2"),
    ("ocean_heat_convergence_from_gent_mcwilliams", "W m^-2"),
    ("ocean_heat_convergence_from_diffusion", "W m^-2"),
    ("ocean_upward_mass_flux", "kg m^-2 s^-1"),
)
UNITS = dict(STEP_FIELDS + COUPLING_FIELDS + (
    ("ocean_heat_storage_rate", "W m^-2"),))


def step_values(state, dt):
    toa = -1  # interface index of the model top (index 0 is the surface)
    sw_dn = state["downwelling_shortwave_flux_in_air"].to_units("W m^-2").values
    sw_up = state["upwelling_shortwave_flux_in_air"].to_units("W m^-2").values
    lw_up = state["upwelling_longwave_flux_in_air"].to_units("W m^-2").values
    lw_dn = state["downwelling_longwave_flux_in_air"].to_units("W m^-2").values
    out = {
        "precipitation_rate": _precip(state, dt),
        "toa_net_downward_radiative_flux":
            sw_dn[toa] - sw_up[toa] + lw_dn[toa] - lw_up[toa],
        "toa_outgoing_longwave_flux": lw_up[toa],
    }
    for name, units in STEP_FIELDS:
        if name not in out:
            out[name] = state[name].to_units(units).values
    return out


class RunningMean(object):
    """Sum of 2-D fields over a period; the sums travel in the checkpoint."""

    def __init__(self):
        self.reset()

    def reset(self, start_day=None, snapshot=None):
        self.sums = {}
        self.counts = {}
        self.start_day = start_day
        self.snapshot = snapshot   # (Ts, Td) at the start of the period

    def add(self, values):
        for name, value in values.items():
            if name in self.sums:
                self.sums[name] += value
                self.counts[name] += 1
            else:
                self.sums[name] = np.array(value, dtype=float)
                self.counts[name] = 1

    def means(self):
        return {name: self.sums[name] / self.counts[name] for name in self.sums}


def storage_rate(snapshot, ts, td, seconds, params):
    rho, c, hs, hd = params
    return rho * c * (hs * (ts - snapshot[0]) + hd * (td - snapshot[1])) / seconds


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------

def _atomic(path, write):
    tmp = path + ".tmp"
    write(tmp)
    os.replace(tmp, path)


def write_means(path, means, lat_deg, row_area, zonal, attrs):
    import xarray as xr
    data = {}
    for name, value in means.items():
        if zonal:
            data[name] = (("lat",), value.mean(axis=-1), {"units": UNITS[name]})
        else:
            data[name] = (("lat", "lon"), value, {"units": UNITS[name]})
    ds = xr.Dataset(data, coords={"lat": ("lat", lat_deg[:, 0],
                                          {"units": "degrees_north"})})
    ds["row_area"] = (("lat",), row_area, {"units": "m^2",
                                           "long_name": "total area of each latitude row"})
    ds.attrs.update(attrs)
    _atomic(path, lambda tmp: ds.to_netcdf(tmp))


def checkpoint_path(output, day):
    return os.path.join(output, "checkpoints", "ckpt_d{:05d}.pkl".format(day))


def list_checkpoints(output):
    return sorted(glob.glob(os.path.join(output, "checkpoints", "ckpt_d*.pkl")))


def save_checkpoint(args, day, step, state, ocean_model, means):
    path = checkpoint_path(args.output, day)
    payload = {
        "day": day, "step": step, "ocean": args.ocean,
        "nx": args.nx, "ny": args.ny, "timestep": args.timestep,
        "coupling_steps": args.coupling_steps,
        "radiation_every": args.radiation_every,
        "albedo": args.albedo,
        "radiation": "gray_lw_const_sw",
        "state": dict(state),
        "ocean_state": {k: np.array(v) for k, v in ocean_model.state.items()},
        "ocean_time": ocean_model.time,
        "means": means,
    }

    def write(tmp):
        with open(tmp, "wb") as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)
    _atomic(path, write)
    for old in list_checkpoints(args.output)[:-args.keep_checkpoints]:
        os.remove(old)
    return path


def load_checkpoint(path, args):
    with open(path, "rb") as f:
        payload = pickle.load(f)
    for key in ("ocean", "nx", "ny", "timestep", "coupling_steps",
                "radiation_every", "albedo"):
        if payload.get(key) != getattr(args, key):
            raise SystemExit("checkpoint {} has {}={!r}, but this run has {!r}".format(
                path, key, payload.get(key), getattr(args, key)))
    if payload.get("radiation") != "gray_lw_const_sw":
        raise SystemExit("checkpoint {} has radiation={!r}, expected 'gray_lw_const_sw'".format(
            path, payload.get("radiation")))
    return payload


# ---------------------------------------------------------------------------
# Main loop
# ---------------------------------------------------------------------------

class StopRequested(object):
    def __init__(self):
        self.flag = False
        signal.signal(signal.SIGTERM, self._handle)
        signal.signal(signal.SIGINT, self._handle)

    def _handle(self, signum, frame):
        LOG.info("signal %d received: checkpointing at the end of this model day", signum)
        self.flag = True


def setup_logging(output):
    os.makedirs(output, exist_ok=True)
    fmt = logging.Formatter("%(asctime)s %(message)s", "%Y-%m-%d %H:%M:%S")
    LOG.setLevel(logging.INFO)
    LOG.propagate = False
    for handler in (logging.FileHandler(os.path.join(output, "run.log")),
                    logging.StreamHandler(sys.stderr)):
        handler.setFormatter(fmt)
        LOG.addHandler(handler)


def model_date(day):
    year, rest = divmod(day, DAYS_PER_YEAR)
    month, mday = divmod(rest, DAYS_PER_MONTH)
    return "Y{:02d}-M{:02d}-D{:02d} (day {})".format(year + 1, month + 1, mday + 1, day)


def run(args):
    for sub in ("checkpoints", "zonal_means", "annual_2d"):
        os.makedirs(os.path.join(args.output, sub), exist_ok=True)
    setup_logging(args.output)
    import climt
    from climt._components.codron_ocean.coupling import SurfaceForcingAccumulator

    LOG.info("start: %s", " ".join(sys.argv))
    LOG.info("climt from %s; pid %d; NUMBA_NUM_THREADS=%s OMP_NUM_THREADS=%s",
             climt.__file__, os.getpid(), os.environ.get("NUMBA_NUM_THREADS"),
             os.environ.get("OMP_NUM_THREADS"))

    dycore, ocean, lw_optical_depth, surface_layer = build_components(args)
    restart_path = None
    if args.restart == "latest":
        found = list_checkpoints(args.output)
        restart_path = found[-1] if found else None
        if restart_path is None:
            LOG.info("--restart latest: no checkpoint in %s, starting from the "
                     "initial conditions", args.output)
    elif args.restart is not None:
        restart_path = args.restart
    elif list_checkpoints(args.output):
        raise SystemExit("{} already holds checkpoints; pass --restart latest or "
                         "use a fresh --output".format(args.output))

    if restart_path is None:
        state = initial_state(args, dycore, ocean, lw_optical_depth)
        day, step = 0, 0
        saved = None
    else:
        saved = load_checkpoint(restart_path, args)
        state = saved["state"]
        day, step = saved["day"], saved["step"]
        LOG.info("restarting from %s at %s", restart_path, model_date(day))

    ocean_model = build_ocean_model(state, ocean, args)
    if saved is not None:
        for name, value in saved["ocean_state"].items():
            ocean_model.state[name] = value
        ocean_model.time = saved["ocean_time"]

    p = ocean._params
    params = (p.sea_water_density, p.sea_water_heat_capacity,
              p.mixed_layer_depth, p.deep_layer_depth)
    rho_c = p.sea_water_density * p.sea_water_heat_capacity
    area, sea = cell_area(state)
    lat_deg = np.asarray(state["latitude"].values, dtype=float)
    row_area = area.sum(axis=1)
    total_area = area.sum()
    dt = args.timestep
    coupling_dt = args.coupling_steps * dt
    accumulator = SurfaceForcingAccumulator()

    def ocean_temps():
        return (np.array(ocean_model.state["surface_temperature"]),
                np.array(ocean_model.state["deep_ocean_temperature"]))

    if saved is not None and saved["means"] is not None:
        means = saved["means"]
    else:
        snap = ocean_temps()
        means = {"period": RunningMean(), "year": RunningMean(),
                 "log": {"start_wall": None, "start_day": day, "max_closure": 0.0}}
        means["period"].reset(day, snap)
        means["year"].reset(day, snap)
    means["log"]["start_wall"] = wallclock.time()
    means["log"]["start_day"] = day

    attrs = {"ocean": args.ocean, "nx": args.nx, "ny": args.ny,
             "timestep_s": dt, "coupling_s": coupling_dt,
             "radiation": "gray_lw_const_sw",
             "planetary_albedo": args.albedo,
             "sea_water_density": p.sea_water_density,
             "sea_water_heat_capacity": p.sea_water_heat_capacity,
             "mixed_layer_depth": p.mixed_layer_depth,
             "deep_layer_depth": p.deep_layer_depth,
             "planetary_radius": float(np.sqrt(total_area / (4 * np.pi)))}

    stop = StopRequested()
    target_steps = args.days * args.steps_per_day
    model_dt = timedelta(seconds=dt)
    if step >= target_steps:
        LOG.info("run already complete at %s", model_date(day))
        return

    while step < target_steps:
        if step % args.radiation_every == 0:
            state.update(lw_optical_depth(state))
        diagnostics, state = dycore(state, model_dt)
        state.update(diagnostics)
        state["time"] = state["time"] + model_dt
        state.update(surface_layer(state))
        accumulator.add(state)
        values = step_values(state, dt)
        means["period"].add(values)
        means["year"].add(values)
        step += 1

        if step % args.coupling_steps:
            continue

        # ---- ocean step --------------------------------------------------
        forcing = accumulator.mean()
        accumulator.reset()
        for name, value in forcing.items():
            ocean_model.state[name][...] = value
        ocean_model.state["surface_air_pressure"][...] = \
            state["surface_air_pressure"].to_units("Pa").values
        ts0, td0 = ocean_temps()
        ocean_model.step()
        ts1, td1 = ocean_temps()
        heat_change = np.sum(area * rho_c * (p.mixed_layer_depth * (ts1 - ts0)
                                              + p.deep_layer_depth * (td1 - td0)))
        heat_input = coupling_dt * np.sum(
            area * sea * forcing["surface_net_downward_heat_flux"])
        scale = np.sum(area * rho_c * (p.mixed_layer_depth * np.abs(ts0)
                                       + p.deep_layer_depth * np.abs(td0)))
        closure = abs(heat_change - heat_input) / (EPS * scale)
        means["log"]["max_closure"] = max(means["log"]["max_closure"], closure)
        if not closure <= CLOSURE_ULPS or not np.all(np.isfinite(ts1)):
            raise RuntimeError(
                "ocean energy closure failed at step {}: |ΔH − dt ΣAF| = {:.3e} J "
                "= {:.1f} eps x heat content (bound {})".format(
                    step, abs(heat_change - heat_input), closure, CLOSURE_ULPS))
        for name in ("surface_temperature", "deep_ocean_temperature",
                     "surface_specific_humidity"):
            state[name].values[...] = ocean_model.state[name]
        coupled = {name: np.array(ocean_model.state[name]) for name, _ in COUPLING_FIELDS}
        means["period"].add(coupled)
        means["year"].add(coupled)

        if step % args.steps_per_day:
            continue   # a stop request waits for the end of the model day

        # ---- end of a model day ------------------------------------------
        day += 1
        for key, length, zonal, folder, name in (
                ("period", args.mean_every_days, True, "zonal_means",
                 "zm_d{:05d}.nc".format(day)),
                ("year", DAYS_PER_YEAR, False, "annual_2d",
                 "year_{:03d}.nc".format(day // DAYS_PER_YEAR))):
            mean = means[key]
            if (day - mean.start_day) < length:
                continue
            out = mean.means()
            out["ocean_heat_storage_rate"] = storage_rate(
                mean.snapshot, ts1, td1, (day - mean.start_day) * 86400.0, params)
            period_attrs = dict(attrs, start_day=mean.start_day, end_day=day)
            write_means(os.path.join(args.output, folder, name), out, lat_deg,
                        row_area, zonal, period_attrs)
            mean.reset(day, (ts1.copy(), td1.copy()))

        if day % args.log_every_days == 0 or step == target_steps:
            log = means["log"]
            elapsed_days = day - log["start_day"]
            spd = (wallclock.time() - log["start_wall"]) / max(elapsed_days, 1)
            LOG.info("%s  %.1f s/model-day  Ts=%.3f K  Td=%.3f K  "
                     "closure max %.2f eps (bound %g)  done %.1f%%",
                     model_date(day), spd, np.sum(area * ts1) / total_area,
                     np.sum(area * td1) / total_area, log["max_closure"],
                     CLOSURE_ULPS, 100.0 * step / target_steps)
            log["start_wall"], log["start_day"], log["max_closure"] = \
                wallclock.time(), day, 0.0

        if day % args.checkpoint_every_days == 0 or step == target_steps or stop.flag:
            path = save_checkpoint(args, day, step, state, ocean_model, means)
            LOG.info("checkpoint %s", path)
            if stop.flag:
                LOG.info("stopped by signal at %s", model_date(day))
                return

    LOG.info("run complete at %s", model_date(day))


def main(argv=None):
    run(parse_args(argv))


if __name__ == "__main__":
    main()
