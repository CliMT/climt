"""The AMIP-diagnosed q-flux: the monthly heat convergence that keeps observed SST a steady state of the slab.

It is the forcing of the ocean ladder's slab with the AMIP-diagnosed q-flux
(JoyMonteiro/climt-paper-tasks#60). The slab's mixed layer obeys
rho c Hs dT/dt = F + Q, with F the net downward surface flux over sea. Putting in
the observed SST and the AMIP run's flux, month by month,

    Q_m = rho c Hs (T_obs(end of month m) - T_obs(start of month m)) / L_m - F_m

- F_m: the AMIP run's monthly-mean net downward surface flux, SW down - SW up + LW down
  - LW up - sensible - latent (a run with observed SST has no net field), over model
  years A to B, with daily means weighted by their n_steps, as in
  ``ocean_ladder_heat_convergence.py``.
- T_obs at the month boundaries: the SST curve the AMIP run saw, i.e. ``DataOcean``'s
  mid-month reconstruction of the same SST file, on the model grid, at the first instant
  of each month of a 365-day year.
- L_m: the month's length in a 365-day year, as ``MonthlyClimatology`` uses.
- rho, c: the registry's ``density_of_sea_water`` and ``heat_capacity_of_sea_water``;
  Hs: ``CodronOcean``'s mixed-layer depth (50 m), as in the slab runs.

The run must have observed SST (``--ocean data``): from a slab run the file would look
fine and be wrong. The global mean is kept (Joy, 19 Dec 2026), so the observed SST is a
steady state at the month boundaries (not within a month), and minus that mean, the
annual-mean net flux over sea, is reported as the implied ocean heat uptake; that the two
cancel holds by construction and checks nothing. The file has the format of
``ocean_ladder_heat_convergence.py``: ``ocean_mixed_layer_heat_convergence``
(month=12, lat, lon), 0 on land; give it to
``amip_runs.py --ocean slab-fixed --heat-convergence FILE``, with no heat sink.

The SST check, always run, compares the run's monthly-mean ``surface_temperature`` over
sea with the monthly means of the SST curve over the same calendar years, and stops if
they differ by more than ``--sst-tolerance``. It counts leap days as DataOcean does: the
curve's day of the year runs from 1 January, so in a leap year it is one day ahead from
1 March (up to 0.22 K in a May mean on Earth's SST). The q-flux itself is for a 365-day
year, as ``MonthlyClimatology`` applies it. It catches an ``--sst`` file that is not the run's
(``run_config.json`` does not record it).

``--check`` also steps one column per sea cell through a 365-day year, with F + Q through
``MonthlyClimatology``'s reconstruction, and prints the largest difference from the curve
at the month boundaries. It tests the time handling only: Q contains -F, so F cancels,
and a wrong flux (wrong sign, or none) passes it.

Example::

    python scripts/experiments/ocean_ladder_amip_qflux.py \\
        --run debug_data/ocean_ladder/E1 --years 2 11 --out amip_qflux.nc --check
"""
import argparse
import calendar
import json
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ocean_ladder_heat_convergence import (  # noqa: E402
    MONTH_DAYS, VARIABLE, cell_weights, model_grid, monthly_climatology, sea_annual_mean, sea_mask)
from ocean_ladder_heat_sink import FREEZING_FLOOR, NET_FLUX  # noqa: E402

DAY = 86400.0
MONTH_STARTS = np.concatenate([[0.0], np.cumsum(MONTH_DAYS)])   # day of year, 13 boundaries


def net_flux_climatology(run, first, last):
    """(12, lat, lon) net downward surface flux, W m-2, over model years first..last."""
    return sum(sign * monthly_climatology(run, first, last, name)[0] for name, sign in NET_FLUX.items())


def mid_month_sst(sst_path, lat, lon):
    """(12, lat, lon) DataOcean's mid-month SST values on the model grid."""
    from climt import DataOcean
    lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
    mid = DataOcean(sst_dataset=sst_path, compute_fluxes=False).fields_on_grid(lat2, lon2)
    return mid.reshape((12,) + lat2.shape)


def sst_curve(mid, days, wrap=True):
    """(len(days), lat, lon) DataOcean's SST curve at the given days of the year (from 0).
    ``wrap`` takes day 365 as day 0 (a month boundary); without it a leap year's last day,
    365 to 366, is evaluated as DataOcean does."""
    from climt._components.data_ocean._sst_interpolation import interp_weights
    days = np.asarray(days, dtype=float)
    m0, m1, frac = interp_weights(np.mod(days, 365.0) if wrap else days)
    return (1.0 - frac)[:, None, None] * mid[m0] + frac[:, None, None] * mid[m1]


def curve_monthly_means(mid, years, samples_per_day=24):
    """(12, lat, lon) the SST curve's mean over each month, averaged over the calendar ``years``
    with months weighted by their days, as the run saw it: DataOcean counts the day of the
    year from 1 January, so in a leap year the curve runs one day ahead from 1 March."""
    total, days = np.zeros_like(mid), np.zeros(12)
    for year in years:
        lengths = MONTH_DAYS + (np.arange(12) == 1) * calendar.isleap(year)
        starts = np.concatenate([[0.0], np.cumsum(lengths)])
        for m in range(12):
            n = int(lengths[m]) * samples_per_day
            doy = starts[m] + (np.arange(n) + 0.5) / samples_per_day
            total[m] += lengths[m] * sst_curve(mid, doy, wrap=False).mean(0)
            days[m] += lengths[m]
    return total / days[:, None, None]


def first_calendar_year(run):
    """The calendar year of the run's first daily mean (its model year 1)."""
    with xr.open_dataset(os.path.join(run, "daily_means.nc")) as ds:
        return int(ds["time"].values[0].astype("datetime64[Y]").astype(int) + 1970)


def slab_heat_capacity():
    """rho c Hs of the slab runs, J m-2 K-1."""
    from sympl import get_constant
    from climt import CodronOcean
    hs = CodronOcean()._params.mixed_layer_depth
    rho = get_constant("density_of_sea_water", "kg m^-3")
    return rho * get_constant("heat_capacity_of_sea_water", "J kg^-1 K^-1") * hs


def qflux(t_bounds, flux, heat_capacity):
    """Q_m, (12, lat, lon), W m-2."""
    return heat_capacity * np.diff(t_bounds, axis=0) / (MONTH_DAYS * DAY)[:, None, None] - flux


def column_check(t_bounds, flux, q, heat_capacity, steps_per_day=24):
    """Largest |T - T_obs| at the month boundaries after a year of rho c Hs dT/dt = F + Q,
    with F + Q interpolated in time as MonthlyClimatology does. F cancels: see the docstring."""
    from climt._components.data_ocean._sst_interpolation import _DAYS, interp_weights, mid_month_values
    mid = mid_month_values(flux + q, month_lengths=_DAYS)
    t = t_bounds[0].copy()
    worst, dt = 0.0, DAY / steps_per_day
    for k in range(365 * steps_per_day):
        m0, m1, frac = interp_weights(np.array((k + 0.5) / steps_per_day))
        t = t + dt * ((1.0 - frac) * mid[m0] + frac * mid[m1]) / heat_capacity
        day = (k + 1) / steps_per_day
        if day in MONTH_STARTS:
            worst = max(worst, float(np.max(np.abs(t - t_bounds[int(np.searchsorted(MONTH_STARTS, day))]))))
    return worst


def write(path, q, lat, lon, run, first, last, sst_path):
    xr.Dataset(
        {VARIABLE: (("month", "lat", "lon"), q, {"units": "W m^-2"})},
        coords={"month": np.arange(1, 13), "lat": lat, "lon": lon},
        attrs={"source_run": os.path.abspath(run),
               "model_years": "{}-{}".format(first, last),
               "sst_file": os.path.abspath(sst_path),
               "description": "AMIP-diagnosed q-flux: rho c Hs times the month's change of the observed "
                              "SST curve, minus the AMIP run's monthly-mean net downward surface flux; "
                              "0 on land"},
    ).to_netcdf(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run", required=True, help="the AMIP run's output folder (--ocean data)")
    parser.add_argument("--years", nargs=2, type=int, required=True, metavar=("A", "B"),
                        help="model years, inclusive (year 1 = the run's first calendar year)")
    parser.add_argument("--out", required=True)
    parser.add_argument("--sst", default=None,
                        help="the SST file the run was forced with (default: amip_runs.py's)")
    parser.add_argument("--sst-tolerance", type=float, default=0.01, metavar="K",
                        help="largest allowed |run's monthly SST - the curve's| over sea (default 0.01 K)")
    parser.add_argument("--check", action="store_true", help="also run the one-column check")
    args = parser.parse_args(argv)
    first, last = args.years
    if not 1 <= first <= last:
        raise SystemExit("--years needs 1 <= A <= B")
    with open(os.path.join(args.run, "run_config.json")) as f:
        ocean = json.load(f)["ocean"]
    if ocean != "data":
        raise SystemExit("the q-flux comes from a run with observed SST (--ocean data), "
                         "but {} has --ocean {}".format(args.run, ocean))

    if args.sst is None:
        from ocean_ladder_start_state import _driver
        args.sst = _driver().SST_PATH
    lat, lon = model_grid(args.run)
    sea = sea_mask(args.run)
    mid = mid_month_sst(args.sst, lat, lon)
    run_sst, _ = monthly_climatology(args.run, first, last, "surface_temperature")
    start = first_calendar_year(args.run)
    curve = curve_monthly_means(mid, range(start + first - 1, start + last))
    sst_error = float(np.max(np.abs(run_sst - curve)[:, sea]))
    print("SST check: max |run's monthly-mean SST - the curve's| over sea = {:.4f} K".format(sst_error))
    if not sst_error <= args.sst_tolerance:
        raise SystemExit("the run's SST is not the curve of {} (off by {:.3f} K > {} K): "
                         "give the run's SST file with --sst".format(args.sst, sst_error, args.sst_tolerance))

    flux = net_flux_climatology(args.run, first, last)
    t_bounds = sst_curve(mid, MONTH_STARTS)
    heat_capacity = slab_heat_capacity()
    q = np.where(sea, qflux(t_bounds, flux, heat_capacity), 0.0)
    if not np.all(np.isfinite(q)):
        raise SystemExit("the q-flux is not finite on some sea cells")
    write(args.out, q, lat, lon, args.run, first, last, args.sst)

    weights = cell_weights(lat, lon.size)
    f_mean, q_mean = sea_annual_mean(flux, sea, weights), sea_annual_mean(q, sea, weights)
    coldest = mid.min(axis=0)          # the curve is piecewise linear: its minimum is a mid-month value
    print("wrote {} (model years {}-{}; rho c Hs = {:.4g} J m-2 K-1)".format(args.out, first, last, heat_capacity))
    print("global mean over sea of the annual mean: Q = {:.4f} W m-2, net surface flux F = {:.4f} "
          "(implied ocean heat uptake is -Q)".format(q_mean, f_mean))
    print("Q on sea: {:.1f} to {:.1f} W m-2".format(q[:, sea].min(), q[:, sea].max()))
    near = int((sea & (coldest <= FREEZING_FLOOR + 0.5)).sum())
    below = int((sea & (coldest < FREEZING_FLOOR)).sum())
    dip = max(0.0, float(FREEZING_FLOOR - coldest[sea].min()))
    print("sea cells whose SST curve comes within 0.5 K of the {} K floor: {}; dips below it: {} "
          "(by up to {:.2f} K)".format(FREEZING_FLOOR, near, below, dip))
    if args.check:
        print("one-column check (time handling only): max |T - T_obs| at the month boundaries = {:.2e} K".format(
            column_check(t_bounds[:, sea], flux[:, sea], q[:, sea], heat_capacity)))
    return q


if __name__ == "__main__":
    main()
