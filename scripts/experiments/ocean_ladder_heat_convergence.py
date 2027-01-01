"""E4's prescribed heat convergence from E3 (plan Task 10, issue #49; spec section 4.4).

Reads ``ocean_mixed_layer_heat_convergence`` from a run's ``daily_means.nc``
over model years A to B (inclusive; model year 1 is the calendar year of the
run's first day) and writes its monthly climatology, dims (month=12, lat, lon)
on the model grid, as a file that ``MonthlyClimatology`` reads and that
``amip_runs.py --ocean slab-fixed --heat-convergence FILE`` accepts.

Each calendar month is the mean over every model step in that month of the
chosen years: daily means are weighted by their ``n_steps``. Every chosen year
must be complete.

It prints the area-weighted global mean over sea of the annual mean
(the months weighted by their lengths in a 365-day year). In a slab with this
convergence that number is the heat the mixed layer loses to the deep layer,
reported as the deep uptake. If the run itself had a prescribed convergence
(``--heat-convergence``, the heat sink of ``ocean_ladder_heat_sink.py``), the
file includes it, so the slab needs no second one; its mean is printed apart.

Example::

    python scripts/experiments/ocean_ladder_heat_convergence.py \\
        --run debug_data/ocean_ladder/E3 --years 21 30 --out e4_q.nc
"""
import argparse
import calendar
import json
import os

import numpy as np
import xarray as xr

VARIABLE = "ocean_mixed_layer_heat_convergence"
MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=float)


def model_grid(run_dir):
    """1-D latitude and longitude (degrees) of the run's grid, from latest_state.nc."""
    with xr.open_dataset(os.path.join(run_dir, "latest_state.nc"), decode_timedelta=False) as ds:
        lat = np.asarray(ds["latitude"].values, dtype=float)
        lon = np.asarray(ds["longitude"].values, dtype=float)
    lat = lat.reshape(-1, lat.shape[-2], lat.shape[-1])[0] if lat.ndim > 2 else lat
    lon = lon.reshape(-1, lon.shape[-2], lon.shape[-1])[0] if lon.ndim > 2 else lon
    if lat.ndim == 2:
        lat, lon = lat[:, 0], lon[0, :]
    return lat, lon


def sea_mask(run_dir):
    """(lat, lon) boolean, True on sea cells, from amip_geography.nc."""
    with xr.open_dataset(os.path.join(run_dir, "amip_geography.nc")) as ds:
        return np.asarray(ds["area_type"].values).astype(str) == "sea"


def cell_weights(lat, nlon):
    """(lat, lon) area weights of a Gaussian grid with latitudes ``lat`` (degrees)."""
    nodes, weights = np.polynomial.legendre.leggauss(lat.size)
    order = np.argsort(np.sin(np.radians(lat)))
    if not np.allclose(np.sort(np.sin(np.radians(lat))), nodes, atol=1e-6):
        raise ValueError("the run's latitudes are not a Gaussian grid")
    w = np.empty(lat.size)
    w[order] = weights
    return np.repeat(w[:, None], nlon, axis=1)


def monthly_climatology(run_dir, first, last, variable=VARIABLE):
    """(12, lat, lon) climatology of ``variable`` over model years first..last, and its units."""
    with xr.open_dataset(os.path.join(run_dir, "daily_means.nc")) as ds:
        times = ds["time"].values.astype("datetime64[D]")
        field = np.asarray(ds[variable].values, dtype=float)
        n_steps = np.asarray(ds["n_steps"].values, dtype=float)
        units = ds[variable].attrs.get("units", "W m^-2")
    years = times.astype("datetime64[Y]").astype(int) + 1970
    model_year = years - years[0] + 1
    months = times.astype("datetime64[M]").astype(int) % 12

    take = (model_year >= first) & (model_year <= last)
    for year in range(first, last + 1):
        calendar_year = years[0] + year - 1
        n_days = int(np.count_nonzero(model_year == year))
        full = 366 if calendar.isleap(calendar_year) else 365
        if n_days != full:
            raise SystemExit("model year {} ({}) has {} daily means, not {}".format(
                year, calendar_year, n_days, full))

    clim = np.empty((12,) + field.shape[1:])
    for m in range(12):
        sel = take & (months == m)
        w = n_steps[sel]
        clim[m] = np.tensordot(w, field[sel], axes=1) / w.sum()
    return clim, units


def sea_annual_mean(clim, sea, weights):
    """Area-weighted mean over sea of the month-length-weighted annual mean."""
    annual = np.tensordot(MONTH_DAYS, clim, axes=1) / MONTH_DAYS.sum()
    w = np.where(sea, weights, 0.0)
    return float(np.sum(w * np.where(sea, annual, 0.0)) / np.sum(w))


def prescribed_convergence(run_dir):
    """(12, lat, lon) convergence the run was given with --heat-convergence, or None."""
    path = os.path.join(run_dir, "run_config.json")
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        source = json.load(f).get("heat_convergence")
    if source is None:
        return None
    with xr.open_dataset(source) as ds:
        return np.asarray(ds[VARIABLE].transpose("month", "lat", "lon").values, dtype=float)


def write(path, clim, lat, lon, units, run_dir, first, last):
    xr.Dataset(
        {VARIABLE: (("month", "lat", "lon"), clim, {"units": units})},
        coords={"month": np.arange(1, 13), "lat": lat, "lon": lon},
        attrs={"source_run": os.path.abspath(run_dir),
               "model_years": "{}-{}".format(first, last),
               "description": "monthly climatology of daily-mean " + VARIABLE},
    ).to_netcdf(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run", required=True, help="the run's output folder (E3)")
    parser.add_argument("--years", nargs=2, type=int, required=True, metavar=("A", "B"),
                        help="model years, inclusive (year 1 = the run's first calendar year)")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    first, last = args.years
    if not 1 <= first <= last:
        raise SystemExit("--years needs 1 <= A <= B")

    clim, units = monthly_climatology(args.run, first, last)
    lat, lon = model_grid(args.run)
    sea = sea_mask(args.run)
    if not np.all(np.isfinite(clim[:, sea])):
        raise SystemExit("{} is not finite on some sea cells".format(VARIABLE))
    write(args.out, clim, lat, lon, units, args.run, first, last)
    weights = cell_weights(lat, lon.size)
    mean = sea_annual_mean(clim, sea, weights)
    print("wrote {} (model years {}-{})".format(args.out, first, last))
    total = "global mean over sea of the annual-mean {} = {:.4f} {}".format(VARIABLE, mean, units)
    given = prescribed_convergence(args.run)
    if given is None:
        print(total + " (deep uptake, spec 4.4)")
    else:
        sink = sea_annual_mean(given, sea, weights)
        print(total)
        print("  prescribed heat convergence of that run = {:.4f} {}".format(sink, units))
        print("  the rest = {:.4f} {} (deep uptake, spec 4.4)".format(mean - sink, units))
    return mean


if __name__ == "__main__":
    main()
