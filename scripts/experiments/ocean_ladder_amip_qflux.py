"""E5's q-flux: the monthly heat convergence that keeps observed SST a steady state of the slab (issue #60).

The slab's mixed layer obeys rho c Hs dT/dt = F + Q, with F the net downward surface
flux over sea. Putting in the observed SST and the AMIP run's (E1's) flux, month by month,

    Q_m = rho c Hs (T_obs(end of month m) - T_obs(start of month m)) / L_m - F_m

- F_m: the AMIP run's monthly-mean net downward surface flux, SW down - SW up + LW down
  - LW up - sensible - latent (a data-ocean run has no net field), over model years A to B,
  with daily means weighted by their n_steps, as in ``ocean_ladder_heat_convergence.py``.
- T_obs at the month boundaries: the SST curve the AMIP run saw, i.e. ``DataOcean``'s
  mid-month reconstruction of the same SST file, on the model grid, at the first instant
  of each month of a 365-day year.
- L_m: the month's length in a 365-day year, as ``MonthlyClimatology`` uses.
- rho, c: the registry's ``density_of_sea_water`` and ``heat_capacity_of_sea_water``;
  Hs: ``CodronOcean``'s mixed-layer depth (50 m), as in the slab runs.

The global mean is kept (Joy, 19 Dec 2026), so the observed SST is a steady state and
that mean, minus the annual-mean net flux over sea, is reported as the implied ocean
heat uptake. The file has the format of ``ocean_ladder_heat_convergence.py``:
``ocean_mixed_layer_heat_convergence`` (month=12, lat, lon), 0 on land; give it to
``amip_runs.py --ocean slab-fixed --heat-convergence FILE``, with no heat sink.

``--check`` also steps one column per sea cell through a 365-day year, with F and Q both
through ``MonthlyClimatology``'s reconstruction, and prints the largest difference from
the observed SST at the month boundaries (round-off if the file is right).

Example::

    python scripts/experiments/ocean_ladder_amip_qflux.py \\
        --run debug_data/ocean_ladder/E1 --years 2 11 --out e5_qflux.nc --check
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ocean_ladder_heat_convergence import (  # noqa: E402
    MONTH_DAYS, cell_weights, model_grid, monthly_climatology, sea_annual_mean, sea_mask, write)
from ocean_ladder_heat_sink import NET_FLUX  # noqa: E402

DAY = 86400.0
MONTH_STARTS = np.concatenate([[0.0], np.cumsum(MONTH_DAYS)])   # day of year, 13 boundaries


def net_flux_climatology(run, first, last):
    """(12, lat, lon) net downward surface flux, W m-2, over model years first..last."""
    return sum(sign * monthly_climatology(run, first, last, name)[0] for name, sign in NET_FLUX.items())


def boundary_sst(sst_path, lat, lon):
    """(13, lat, lon) DataOcean's SST curve at the 13 month boundaries of a 365-day year."""
    from climt import DataOcean
    from climt._components.data_ocean._sst_interpolation import interp_weights
    lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
    mid = DataOcean(sst_dataset=sst_path, compute_fluxes=False).fields_on_grid(lat2, lon2)
    m0, m1, frac = interp_weights(np.mod(MONTH_STARTS, 365.0))
    out = (1.0 - frac)[:, None] * mid[m0] + frac[:, None] * mid[m1]
    return out.reshape((13,) + lat2.shape)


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
    with F and Q interpolated in time as MonthlyClimatology does."""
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run", required=True, help="the AMIP run's output folder (E1)")
    parser.add_argument("--years", nargs=2, type=int, required=True, metavar=("A", "B"),
                        help="model years, inclusive (year 1 = the run's first calendar year)")
    parser.add_argument("--out", required=True)
    parser.add_argument("--sst", default=None,
                        help="the SST file the run was forced with (default: amip_runs.py's)")
    parser.add_argument("--check", action="store_true", help="also run the one-column check")
    args = parser.parse_args(argv)
    first, last = args.years
    if not 1 <= first <= last:
        raise SystemExit("--years needs 1 <= A <= B")

    if args.sst is None:
        from ocean_ladder_start_state import _driver
        args.sst = _driver().SST_PATH
    lat, lon = model_grid(args.run)
    sea = sea_mask(args.run)
    flux = net_flux_climatology(args.run, first, last)
    t_bounds = boundary_sst(args.sst, lat, lon)
    heat_capacity = slab_heat_capacity()
    q = np.where(sea, qflux(t_bounds, flux, heat_capacity), 0.0)
    if not np.all(np.isfinite(q)):
        raise SystemExit("the q-flux is not finite on some sea cells")
    write(args.out, q, lat, lon, "W m^-2", args.run, first, last)

    weights = cell_weights(lat, lon.size)
    f_mean, q_mean = sea_annual_mean(flux, sea, weights), sea_annual_mean(q, sea, weights)
    print("wrote {} (model years {}-{}; rho c Hs = {:.4g} J m-2 K-1)".format(args.out, first, last, heat_capacity))
    print("global mean over sea of the annual mean: Q = {:.4f} W m-2, net surface flux F = {:.4f}, "
          "Q + F = {:.2e} (implied ocean heat uptake is -Q)".format(q_mean, f_mean, q_mean + f_mean))
    print("Q on sea: {:.1f} to {:.1f} W m-2; sea cells whose observed SST reaches {:.2f} K or less: {}".format(
        q[:, sea].min(), q[:, sea].max(), 271.35 + 0.5, int((sea & (t_bounds.min(0) <= 271.85)).sum())))
    if args.check:
        print("one-column check: max |T - T_obs| at the month boundaries = {:.2e} K".format(
            column_check(t_bounds[:, sea], flux[:, sea], q[:, sea], heat_capacity)))
    return q


if __name__ == "__main__":
    main()
