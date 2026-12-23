"""Fit SimCloud's critical humidity to observed cloud amounts, on states saved by an AMIP run.

A layer is cloudy in SimCloud above the relative humidity 1 - 1/a, with a = linear_a_surf at the
surface, tending to linear_a_top aloft at a rate set by linear_power. These three set how much
cloud there is; qcl_val sets how much water the clouds hold, so fit these first::

    python examples/simcloud_test/amip_runs.py --out-dir RUN --save-radiation-states RUN/radiation_states
    python scripts/experiments/fit_simcloud_cloud_amounts.py --states RUN/radiation_states --goccp-dir GOCCP
    python scripts/experiments/tune_simcloud_offline.py --states RUN/radiation_states --qcl 0.07 \
        --linear-a-surf ... --linear-a-top ... --linear-power ...

It reruns SimCloud alone on the saved humidity and temperature (no radiation, no GCM), and
minimises the score S of cloud_scheme_screen.py: the RMS over high, mid and low cloud of the RMSE
of the cloud amount against CALIPSO-GOCCP, 60S-60N, with the model's amounts made lidar-like.
GOCCP is weighted to the calendar months of the samples used.

The samples cycle through the hours of the day, 24 / every_hours per day. --every takes one in N
of them; keep N coprime to that number, so that the subset still covers all of these hours.

The states are held fixed, so the fit leaves out how the new clouds change the humidity. Check it
with a run (amip_runs.py --linear-a-surf ... ) and repeat the fit on its states if the amounts
differ. The command line prints, and writes to debug_data/ocean_ladder/cloud_amounts.json, the
score and the amounts at the run's values and at the fitted ones, and a warning for a value that
ends at its bound: then this formula cannot reach the observed amounts.

A right mean amount is not yet a right map. So it also gives, per band, the correlation of the
model's map with GOCCP's, and the RMSE of a uniform cover at GOCCP's mean: a fit whose RMSE is no
smaller than that has the amount but not the pattern. The three values also trade off against each
other; start from others (--linear-a-surf ...) to see which are determined.
"""
import argparse
import json
import os
import sys
from math import gcd

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cloud_scheme_screen as screen  # noqa: E402
import tune_simcloud_offline as offline  # noqa: E402

OUTPUT_PATH = os.path.join(offline.REPO, "debug_data", "ocean_ladder", "cloud_amounts.json")
#: Search range of each. a = 1.25 is a critical humidity of 0.2, a = 200 one of 0.995.
BOUNDS = {"linear_a_surf": (1.25, 200.0), "linear_a_top": (1.25, 200.0), "linear_power": (0.5, 60.0)}
LIQUID = "mass_content_of_cloud_liquid_water_in_atmosphere_layer"
ICE = "mass_content_of_cloud_ice_in_atmosphere_layer"
FRACTION = "cloud_area_fraction_in_atmosphere_layer"


def load_samples(states_dir, every=1):
    """SimCloud's inputs at one in `every` samples, and their times."""
    inputs, times = [], []
    for sample in offline.iter_samples(states_dir):
        if sample.index % every == 0:
            inputs.append(sample.simcloud_inputs)
            times.append(sample.time)
    if not inputs:
        raise SystemExit(f"no samples in {states_dir}")
    return inputs, times


def cloud_amounts(inputs, qcl_val, critical_humidity):
    """Mean lidar-like {'high', 'mid', 'low'} amounts, (lat, lon), over the samples."""
    simcloud = offline.amip_runs.build_simcloud(qcl_val, critical_humidity)
    total = None
    for state in inputs:
        clouds = simcloud(state)
        amounts = screen.lidar_amounts(
            *(np.asarray(clouds[name].values, dtype=np.float64) for name in (FRACTION, LIQUID, ICE)),
            state["air_pressure"].to_units("Pa").values)
        total = amounts if total is None else {band: total[band] + amounts[band] for band in total}
    return {band: value / len(inputs) for band, value in total.items()}


def map_correlation(a, b, latitude, mask):
    """Correlation of two (lat, lon) maps over `mask`, weighted by cos(latitude); nan if one is uniform."""
    a, b = (x - screen.area_mean(x, latitude, mask) for x in (a, b))
    norm = np.sqrt(screen.area_mean(a ** 2, latitude, mask) * screen.area_mean(b ** 2, latitude, mask))
    return screen.area_mean(a * b, latitude, mask) / norm if norm > 0 else float("nan")


def fit(inputs, qcl_val, start, goccp, latitude, names=tuple(BOUNDS), max_evaluations=150, report=None):
    """(the fitted critical humidity, its score, evaluations): Nelder-Mead on the logarithms of
    `names`, from `start`, within BOUNDS; the other values stay at `start`."""
    names = tuple(names)
    lower, upper = np.log([BOUNDS[name] for name in names]).T

    def values(x):
        return {**start, **{name: float(v) for name, v in zip(names, np.exp(np.clip(x, lower, upper)))}}

    def objective(x):
        s = screen.score(screen.amount_rmse(cloud_amounts(inputs, qcl_val, values(x)), goccp, latitude))
        if report is not None:
            report(values(x), s)
        return s

    x0 = np.clip(np.log([start[name] for name in names]), lower, upper)
    # Steps of a factor of 2, inwards where that would leave the range.
    simplex = np.vstack([x0] + [
        x0 + np.eye(len(names))[i] * (-np.log(2.0) if x0[i] - np.log(2.0) > lower[i] else np.log(2.0))
        for i in range(len(names))])
    result = minimize(objective, x0, method="Nelder-Mead", bounds=list(zip(lower, upper)),
                      options={"initial_simplex": simplex, "xatol": 0.01, "fatol": 1e-5,
                               "maxfev": max_evaluations})
    return values(result.x), float(result.fun), int(result.nfev)


def at_bounds(critical_humidity, names=tuple(BOUNDS)):
    """The names whose value is within 2 % of an end of its range."""
    return [name for name in names
            if min(abs(np.log(critical_humidity[name] / end)) for end in BOUNDS[name]) < 0.02]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--states", required=True, help="directory written by amip_runs.py --save-radiation-states")
    parser.add_argument("--goccp-dir", required=True, help="the 12 GOCCP climatologies (cloud_scheme_screen.py)")
    parser.add_argument("--every", type=int, default=7, metavar="N", help="use one in N samples (default 7)")
    parser.add_argument("--fit", nargs="+", choices=tuple(BOUNDS), default=list(BOUNDS), metavar="NAME",
                        help="which of linear_a_surf, linear_a_top, linear_power to fit (default: all three)")
    parser.add_argument("--max-evaluations", type=int, default=150)
    parser.add_argument("--json", default=OUTPUT_PATH, help="write the result here")
    offline.amip_runs.add_critical_humidity_options(parser, "the run's own values. Given: where the fit starts")
    args = parser.parse_args()

    attributes = offline.run_attributes(args.states)
    per_day = 24 // int(attributes["every_hours"])
    if args.every < 1 or gcd(args.every, per_day) != 1:
        parser.error(f"--every must be positive and coprime to the {per_day} samples per day")
    run_values = offline.run_critical_humidity(attributes)
    start = {**run_values, **offline.amip_runs.critical_humidity_options(parser, args)}
    qcl_val = float(attributes["qcl_val"])
    geography = offline.saved_geography(args.states)
    latitude, longitude = (np.asarray(geography[name], dtype=np.float64) for name in ("latitude", "longitude"))

    inputs, times = load_samples(args.states, args.every)
    months = screen.month_weights([t.timetuple().tm_yday - 1 for t in times])
    goccp = screen.load_goccp(args.goccp_dir, months, latitude, longitude)
    print(f"{len(inputs)} samples, {times[0]} to {times[-1]}; run qcl_val {qcl_val:g} g/kg", flush=True)

    def summary(critical_humidity):
        amounts = cloud_amounts(inputs, qcl_val, critical_humidity)
        rmse = screen.amount_rmse(amounts, goccp, latitude)
        return {"critical_humidity": critical_humidity, "score": screen.score(rmse), "rmse_60": rmse,
                "amounts_60": {band: [screen.area_mean(amounts[band], latitude, band60),
                                      screen.area_mean(goccp[band], latitude, band60)] for band in amounts},
                "map_correlation_60": {band: map_correlation(amounts[band], goccp[band], latitude, band60)
                                       for band in amounts}}

    band60 = np.abs(latitude) <= 60
    uniform = screen.amount_rmse({band: np.full_like(latitude, screen.area_mean(goccp[band], latitude, band60))
                                  for band in ("high", "mid", "low")}, goccp, latitude)

    def show(tag, r):
        print(f"{tag}: " + ", ".join(f"{name} {value:.4g}" for name, value in r["critical_humidity"].items())
              + f"\n  S = {r['score']:.4f}; RMSE " + "  ".join(f"{b} {v:.3f}" for b, v in r["rmse_60"].items())
              + "\n  amounts 60S-60N, model | GOCCP: "
              + "  ".join(f"{b} {m:.2f} | {o:.2f}" for b, (m, o) in r["amounts_60"].items())
              + "\n  correlation with GOCCP's map: "
              + "  ".join(f"{b} {v:.2f}" for b, v in r["map_correlation_60"].items()), flush=True)

    before = summary(run_values)
    print("RMSE of a uniform cover at GOCCP's mean: " + "  ".join(f"{b} {v:.3f}" for b, v in uniform.items()),
          flush=True)
    show("run", before)
    fitted, _, evaluations = fit(
        inputs, qcl_val, start, goccp, latitude, args.fit, args.max_evaluations,
        report=lambda values, s: print("  " + " ".join(f"{v:8.3f}" for v in values.values()) + f"  S {s:.5f}",
                                       flush=True))
    after = summary(fitted)
    show(f"fitted ({evaluations} evaluations)", after)
    stuck = at_bounds(fitted, args.fit)
    if stuck:
        print(f"WARNING: {', '.join(stuck)} ended at the end of its range: this formula cannot reach "
              "the observed amounts", flush=True)
    no_pattern = [band for band, value in after["rmse_60"].items() if value >= 0.95 * uniform[band]]
    if no_pattern:
        print(f"WARNING: {', '.join(no_pattern)} cloud is no closer to GOCCP than a uniform cover (within 5 %)",
              flush=True)
    if evaluations >= args.max_evaluations:
        print("WARNING: stopped at --max-evaluations, not converged", flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.json)), exist_ok=True)
    with open(args.json, "w") as f:
        json.dump({"states": os.path.abspath(args.states), "samples": len(inputs), "every": args.every,
                   "qcl_val": qcl_val, "fitted_names": args.fit, "evaluations": evaluations,
                   "at_bounds": stuck, "rmse_60_uniform_cover": uniform, "run": before, "fitted": after}, f, indent=1)
    print(f"-> {args.json}", flush=True)


if __name__ == "__main__":
    main()
