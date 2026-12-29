"""Offline Newton tuning of SimCloud's qcl_val on radiation states saved by an AMIP run.

The ocean-ladder atmosphere has one cloud knob, SimCloud's qcl_val (g/kg, the largest
in-cloud condensate). It is tuned so that the AMIP run's annual net cloud radiative
effect (CRE) over ice-free ocean 45S-45N matches CERES EBAF. Instead of a GCM run per
value, this script reruns only SimCloud and RRTMG, on the states the run saved::

    python examples/simcloud_test/amip_runs.py --out-dir RUN --save-radiation-states RUN/radiation_states
    python scripts/experiments/tune_simcloud_offline.py --states RUN/radiation_states --qcl 0.18

What a sample holds (RadiationStateSaver in the driver). RRTMG at a step reads the clouds
SimCloud diagnosed one model step earlier, so a sample at time t holds SimCloud's inputs
as SimCloud saw them at t - 10 min (simcloud_inputs), RRTMG's inputs as RRTMG saw them at t
(radiation_inputs) and the TOA fluxes of that RRTMG call (run_toa_fluxes). offline_cre runs
SimCloud(qcl_val) on the first, puts its five cloud fields into the second, and seeds
NumPy with seed_base + sample_index before each RRTMG call, as the run did; so at the
run's qcl_val and seed_base it reproduces the run's fluxes. SimCloud's critical humidity is the
run's, unless --linear-a-surf, --linear-a-top or --linear-power gives another (to tune qcl_val
for the values fit_simcloud_cloud_amounts.py found, before the check run).

Net CRE: the all-sky minus the clear-sky net downward flux at the top interface, with
net = downwelling SW - upwelling SW - upwelling LW, averaged over the mask with cos(latitude)
weights, then over the samples with equal weight (the samples cycle through the hours of
the day and cover model months 2-13 evenly, so this is the annual mean).

The command line prints and writes to debug_data/ocean_ladder/tuning.json:
  - the sampling check: the offline CRE at qcl0 against the run's own CRE at the samples
    (equal to round-off when qcl0 is the run's qcl_val) and against the run's every-step
    mean over the window from its daily_means.nc, when found (the error of sampling);
  - the slope dCRE/dqcl, a central difference between qcl0 (1 - 0.1) and qcl0 (1 + 0.1);
  - the CERES target and the Newton value qcl0 + (target - CRE(qcl0)) / slope.
One Newton step assumes CRE is linear in qcl_val up to the new value; the check run of
the plan's Task 9 tests that.
"""
import argparse
import contextlib
import glob
import importlib.util
import json
import os
import sys
from collections import namedtuple
from datetime import datetime, timedelta

import netCDF4
import numpy as np
from sympl import DataArray, get_constant, set_constant

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tune_simcloud_earth import DEFAULT_CERES_DIR, load_ceres_climatology  # noqa: E402

OUTPUT_PATH = os.path.join(REPO, "debug_data", "ocean_ladder", "tuning.json")
MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
SLOPE_STEP = 0.1          # the slope from qcl0 (1 -+ SLOPE_STEP)
TARGET_LATITUDE = 45.0    # degrees; the mask is sea within this latitude

Sample = namedtuple("Sample", "index time simcloud_inputs radiation_inputs run_toa_fluxes")


def _load_driver():
    """The AMIP driver module, for its SimCloud and RRTMG settings. Loaded on import, as it
    sets the thread-count variables (setdefault) that numba reads when it starts its threads."""
    path = os.path.join(REPO, "examples", "simcloud_test", "amip_runs.py")
    spec = importlib.util.spec_from_file_location("amip_runs", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


amip_runs = _load_driver()


# ---- reading the samples --------------------------------------------------------

def sample_files(states_dir):
    """The monthly files, radiation_states_YYYY-MM.nc, in time order."""
    files = sorted(glob.glob(os.path.join(states_dir, "radiation_states_*.nc")))
    if not files:
        raise SystemExit(f"no radiation_states_*.nc in {states_dir}")
    return files


def run_attributes(states_dir):
    """The run's settings recorded in the files: qcl_val, seed_base, solar_constant, window, ...
    Raises ValueError if the files disagree on the settings that must be one run's."""
    files = sample_files(states_dir)
    with netCDF4.Dataset(files[0]) as nc:
        attributes = {name: nc.getncattr(name) for name in nc.ncattrs()}
    for path in files[1:]:
        with netCDF4.Dataset(path) as nc:
            critical_humidity = [name for name in amip_runs.CRITICAL_HUMIDITY if name in attributes]
            for name in ("qcl_val", "seed_base", "solar_constant", "every_hours", "run_output_directory",
                         *critical_humidity):
                if nc.getncattr(name) != attributes[name]:
                    raise ValueError(f"{path}: {name} = {nc.getncattr(name)!r}, but "
                                     f"{files[0]} has {attributes[name]!r}")
    return attributes


def run_critical_humidity(attributes):
    """The run's linear_a_surf, linear_a_top and linear_power. States saved before the driver
    had options for them (23 December 2026) do not say: those runs used SimCloud's defaults."""
    defaults = amip_runs.critical_humidity_of(amip_runs.SimCloud())
    return {name: float(attributes.get(name, value)) for name, value in defaults.items()}


def saved_geography(states_dir):
    """{'latitude', 'longitude', 'area_type'}: (lat, lon) arrays of the run's grid."""
    with netCDF4.Dataset(sample_files(states_dir)[0]) as nc:
        nc.set_auto_mask(False)
        return {name: np.asarray(nc[name][:]) for name in ("latitude", "longitude", "area_type")}


#: Names written by runs before a rename, and the name each has now.
_RENAMED = {"zenith_angle": "solar_zenith_angle"}


def _fields(group, i):
    return {_RENAMED.get(name, name): DataArray(np.asarray(var[i]), dims=var.dimensions[1:],
                                                attrs={"units": var.units})
            for name, var in group.variables.items()}


def iter_samples(states_dir):
    """Every Sample of the directory, as sympl states (the inputs carry their 'time')."""
    step = timedelta(seconds=float(run_attributes(states_dir)["model_time_step_seconds"]))
    for path in sample_files(states_dir):
        with netCDF4.Dataset(path) as nc:
            nc.set_auto_mask(False)
            times = netCDF4.num2date(nc["time"][:], nc["time"].units,
                                     only_use_cftime_datetimes=False, only_use_python_datetimes=True)
            for i, time in enumerate(times):
                simcloud_inputs = _fields(nc["simcloud_inputs"], i)
                radiation_inputs = _fields(nc["radiation_inputs"], i)
                simcloud_inputs["time"] = time - step
                radiation_inputs["time"] = time
                yield Sample(int(nc["sample_index"][i]), time, simcloud_inputs, radiation_inputs,
                             {name: field.values for name, field in _fields(nc["run_toa_fluxes"], i).items()})


# ---- CRE ------------------------------------------------------------------------

def net_cre(fluxes):
    """All-sky minus clear-sky net downward TOA flux (W m-2), from top-interface fluxes."""
    def net(sky):
        return (fluxes["downwelling_shortwave_flux_in_air" + sky] - fluxes["upwelling_shortwave_flux_in_air" + sky]
                - fluxes["upwelling_longwave_flux_in_air" + sky])
    return net("") - net("_assuming_clear_sky")


def masked_mean(field, mask, latitude):
    """Mean of `field` over `mask`, weighted by cos(latitude)."""
    weights = np.where(mask, np.cos(np.radians(latitude)), 0.0)
    return float((weights * field).sum() / weights.sum())


def target_mask(state):
    """The tuning region: sea (area_type == 'sea') within 45 degrees of the equator."""
    area_type = np.asarray(state["area_type"]).astype(str)
    latitude = np.asarray(state["latitude"], dtype=np.float64)
    return (area_type == "sea") & (np.abs(latitude) <= TARGET_LATITUDE)


def run_cre(states_dir, mask):
    """The run's own net CRE at the samples, averaged as offline_cre does."""
    latitude = saved_geography(states_dir)["latitude"]
    return float(np.mean([masked_mean(net_cre(sample.run_toa_fluxes), mask, latitude)
                          for sample in iter_samples(states_dir)]))


@contextlib.contextmanager
def _solar_constant(value):
    """sympl's stellar_irradiance set to `value` (RRTMG reads it when built), then restored."""
    saved = get_constant("stellar_irradiance", "W m^-2")
    set_constant("stellar_irradiance", value=value, units="W m^-2")
    try:
        yield
    finally:
        set_constant("stellar_irradiance", value=saved, units="W m^-2")


def offline_cre(states_dir, qcl_val, mask, seed_base=0, critical_humidity=None):
    """Annual net CRE (W m-2) over `mask` with SimCloud's qcl_val set to `qcl_val` (g/kg)
    and the run's critical humidity, updated with the dict `critical_humidity`.

    SimCloud, RRTMGShortwave and RRTMGLongwave are built as the driver builds them. Per
    sample: SimCloud on simcloud_inputs, its diagnostics over radiation_inputs, then
    np.random.seed(seed_base + sample_index) before each RRTMG call, so the McICA
    subcolumns depend only on the sample. Mean over samples of the masked mean of net_cre.
    """
    attributes = run_attributes(states_dir)
    if float(attributes["solar_constant"]) != amip_runs.SOLAR_CONSTANT:
        raise SystemExit("the run's solar constant differs from the driver's SOLAR_CONSTANT")
    with _solar_constant(amip_runs.SOLAR_CONSTANT):
        simcloud = amip_runs.build_simcloud(
            qcl_val, {**run_critical_humidity(attributes), **(critical_humidity or {})})
        shortwave, longwave = amip_runs.rrtmg_components()
    latitude = saved_geography(states_dir)["latitude"]
    per_sample = []
    for sample in iter_samples(states_dir):
        state = dict(sample.radiation_inputs)
        state.update(simcloud(sample.simcloud_inputs))
        fluxes = {}
        for component in (shortwave, longwave):
            np.random.seed(seed_base + sample.index)
            _, diagnostics = component(state)
            for name, field in diagnostics.items():
                if name.endswith(("flux_in_air", "flux_in_air_assuming_clear_sky")):
                    fluxes[name] = np.asarray(field.to_units("W m^-2").values)[-1]
        per_sample.append(masked_mean(net_cre(fluxes), mask, latitude))
    return float(np.mean(per_sample))


def daily_mean_cre(run_dir, window_start, window_end, mask, latitude):
    """The run's every-step mean net CRE over the days of [window_start, window_end), from
    its daily_means.nc (float32): clear-sky minus all-sky upwelling SW plus LW at TOA (the
    downwelling SW is the same for both). None if the file is missing."""
    path = os.path.join(run_dir, "daily_means.nc")
    if not os.path.isfile(path):
        return None
    with netCDF4.Dataset(path) as nc:
        nc.set_auto_mask(False)
        times = netCDF4.num2date(nc["time"][:], nc["time"].units,
                                 only_use_cftime_datetimes=False, only_use_python_datetimes=True)
        days = [i for i, t in enumerate(times) if window_start <= t < window_end]
        if not days:
            return None

        def mean(name):
            return np.asarray(nc[name][days], dtype=np.float64).mean(axis=0)
        cre = (mean("toa_sw_up_clear") - mean("toa_sw_up")) + (mean("toa_lw_up_clear") - mean("toa_lw_up"))
    return masked_mean(cre, mask, latitude)


# ---- CERES ------------------------------------------------------------------------

def cell_edges(centres, first, last):
    """Lower and upper edges of the cells around `centres` (either monotonic order):
    midway between neighbours, and `first` and `last` at the low and high ends."""
    centres = np.asarray(centres, dtype=np.float64)
    order = np.argsort(centres)
    ascending = centres[order]
    edges = np.concatenate([[first], 0.5 * (ascending[1:] + ascending[:-1]), [last]])
    lower, upper = np.empty_like(centres), np.empty_like(centres)
    lower[order], upper[order] = edges[:-1], edges[1:]
    return lower, upper


def _overlap(lo, hi, src_lo, src_hi):
    return np.clip(np.minimum(hi[:, None], src_hi[None, :]) - np.maximum(lo[:, None], src_lo[None, :]), 0.0, None)


def area_average_onto(field, src_lat, src_lon, lat, lon):
    """Conservative (cell-area-weighted box) average of `field` (src_lat, src_lon) onto the
    cells of the (lat, lon) grid, 1-D centres in degrees. Cells are bounded midway between
    centres (the poles at the ends); the area shared by a source and a target cell is
    d(sin latitude) x d(longitude), with longitude periodic. NaN source cells are left out."""
    def lat_edges(centres):
        return [np.sin(np.radians(edge)) for edge in cell_edges(centres, -90.0, 90.0)]

    def lon_edges(centres):
        centres = np.asarray(centres, dtype=np.float64)
        step = (centres[-1] - centres[0]) / (centres.size - 1)
        return cell_edges(centres, centres.min() - 0.5 * abs(step), centres.max() + 0.5 * abs(step))

    w_lat = _overlap(*lat_edges(lat), *lat_edges(src_lat))
    (west, east), (src_west, src_east) = lon_edges(lon), lon_edges(src_lon)
    w_lon = sum(_overlap(west, east, src_west + shift, src_east + shift) for shift in (-360.0, 0.0, 360.0))
    valid = np.isfinite(field)
    return (w_lat @ np.where(valid, field, 0.0) @ w_lon.T) / (w_lat @ valid.astype(np.float64) @ w_lon.T)


def ceres_target(mask, lat, lon, ceres_dir=DEFAULT_CERES_DIR):
    """CERES EBAF net CRE (W m-2): the 12 monthly means weighted by month length, averaged
    onto the model's cells (area_average_onto), then the cos(latitude)-weighted mean over
    `mask`. `lat`, `lon`: the model's (lat, lon) arrays of a regular lat-lon grid."""
    ceres = load_ceres_climatology(ceres_dir)
    annual = np.tensordot(MONTH_DAYS / MONTH_DAYS.sum(), ceres["cre_net_mon"], axes=(0, 0))
    lat, lon = np.asarray(lat, dtype=np.float64), np.asarray(lon, dtype=np.float64)
    on_model = area_average_onto(annual, ceres["lat"], ceres["lon"], lat[:, 0], lon[0, :])
    return masked_mean(on_model, mask, lat)


def newton_step(qcl0, cre0, slope, target):
    """The qcl_val where the line through (qcl0, cre0) with `slope` reaches `target`."""
    return qcl0 + (target - cre0) / slope


# ---- command line -----------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--states", required=True, help="directory written by amip_runs.py --save-radiation-states")
    parser.add_argument("--qcl", type=float, required=True, help="qcl0, g/kg (normally the run's qcl_val)")
    parser.add_argument("--ceres-dir", default=str(DEFAULT_CERES_DIR), help="CERES EBAF climatology")
    amip_runs.add_critical_humidity_options(parser, "the run's own values")
    args = parser.parse_args()
    given = amip_runs.critical_humidity_options(parser, args)

    attributes = run_attributes(args.states)
    critical = {**run_critical_humidity(attributes), **given}
    geography = saved_geography(args.states)
    mask = target_mask(geography)
    latitude = geography["latitude"]
    n_samples = 0
    for path in sample_files(args.states):
        with netCDF4.Dataset(path) as nc:
            n_samples += len(nc.dimensions["sample"])
    print(f"{n_samples} samples in {args.states}; run qcl_val {attributes['qcl_val']:g} g/kg, "
          f"window {attributes['window_start']} to {attributes['window_end']}; "
          f"mask: {int(mask.sum())} sea cells within {TARGET_LATITUDE:g} degrees", flush=True)
    print("critical humidity: " + ", ".join(f"{name} {value:g}" for name, value in critical.items())
          + (" (not the run's: the offline CRE at the run's qcl_val differs from the run's)"
             if critical != run_critical_humidity(attributes) else " (the run's)"), flush=True)

    q0 = args.qcl
    cre0 = offline_cre(args.states, q0, mask, critical_humidity=critical)
    at_samples = run_cre(args.states, mask)
    every_step = daily_mean_cre(attributes["run_output_directory"], datetime.fromisoformat(attributes["window_start"]),
                                datetime.fromisoformat(attributes["window_end"]), mask, latitude)
    print(f"sampling check: offline CRE at qcl0 = {q0:g}: {cre0:.4f} W m-2; run at the samples: {at_samples:.4f} "
          f"(difference {cre0 - at_samples:+.2e}); run's every-step mean over the window: "
          + (f"{every_step:.4f} (difference {at_samples - every_step:+.3f})" if every_step is not None
             else "no daily_means.nc found"), flush=True)

    cre_low = offline_cre(args.states, q0 * (1 - SLOPE_STEP), mask, critical_humidity=critical)
    cre_high = offline_cre(args.states, q0 * (1 + SLOPE_STEP), mask, critical_humidity=critical)
    slope = (cre_high - cre_low) / (2 * SLOPE_STEP * q0)
    print(f"slope: CRE {cre_low:.4f} at {q0 * (1 - SLOPE_STEP):g}, {cre_high:.4f} at {q0 * (1 + SLOPE_STEP):g} "
          f"-> {slope:.3f} W m-2 per g/kg", flush=True)

    target = ceres_target(mask, latitude, geography["longitude"], args.ceres_dir)
    q1 = newton_step(q0, cre0, slope, target)
    print(f"CERES target {target:.4f} W m-2 -> Newton value qcl_val = {q1:.5g} g/kg", flush=True)

    result = {
        "states": os.path.abspath(args.states), "n_samples": n_samples, "run_attributes": attributes,
        "critical_humidity": critical,
        "mask_cells": int(mask.sum()), "qcl0": q0, "cre_offline_qcl0": cre0, "cre_run_at_samples": at_samples,
        "cre_run_every_step_window": every_step, "cre_offline_low": cre_low, "cre_offline_high": cre_high,
        "slope_per_g_per_kg": slope, "ceres_target": target, "ceres_dir": str(args.ceres_dir), "qcl_newton": q1,
    }
    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
    with open(OUTPUT_PATH, "w") as f:
        json.dump(result, f, indent=1, default=lambda value: value.item() if hasattr(value, "item") else str(value))
    print(f"-> {OUTPUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
