"""The constant heat sink of the ocean ladder's slab and Codron runs, from the AMIP run (spec 4.4).

The frozen atmosphere gives the observed ocean more heat than it takes back:
about 24 W m^-2 over the ice-free sea in the control year April 2005 to March
2006. A two-layer ocean under it would warm until the extra longwave loss
balanced that, so the slab and Codron runs lose the same heat as a constant
flux. It is a flux correction, and every result of those runs says so.

The sink is one number: the area-weighted mean over the ice-free sea, and over
the chosen model years, of the AMIP run's net downward surface flux
(SW down - SW up + LW down - LW up - sensible - latent). Ice-free sea is the sea
whose coldest climatological month is at least ``--margin`` K (default 0.5)
above the oceans' freezing floor, 271.35 K. The rest of the sea gets no sink:
there the floor would only put the heat back.

It writes ``ocean_mixed_layer_heat_convergence`` = -sink on those cells and 0
elsewhere, the same in all 12 months, in the file format of
``ocean_ladder_heat_convergence.py``. Give it to the plain slab and the Codron
run (``amip_runs.py --ocean slab|codron --heat-convergence FILE``). Don't add it
to a slab-fixed run: the convergence of a Codron run with the sink, and a
q-flux diagnosed from the AMIP run, already hold it.

Example::

    python scripts/experiments/ocean_ladder_heat_sink.py \\
        --run debug_data/ocean_ladder/E1 --years 2 11 --out heat_sink.nc
"""
import argparse
import json
import os

import numpy as np
import xarray as xr
from ocean_ladder_heat_convergence import (
    MONTH_DAYS, VARIABLE, cell_weights, model_grid, monthly_climatology, sea_mask)

FREEZING_FLOOR = 271.35     # K, minimum_temperature in amip_runs.build_ocean
NET_FLUX = {"surface_sw_down": 1.0, "surface_sw_up": -1.0, "surface_lw_down": 1.0,
            "surface_lw_up": -1.0, "sensible_heat_flux": -1.0, "latent_heat_flux": -1.0}


def annual_mean(clim):
    """(lat, lon) mean of a (12, lat, lon) climatology, months weighted by their lengths."""
    return np.tensordot(MONTH_DAYS, clim, axes=1) / MONTH_DAYS.sum()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run", required=True, help="the AMIP run's output folder")
    parser.add_argument("--years", nargs=2, type=int, required=True, metavar=("A", "B"),
                        help="model years, inclusive (year 1 = the run's first calendar year)")
    parser.add_argument("--margin", type=float, default=0.5, metavar="K",
                        help="ice-free: the coldest month is this far above 271.35 K (default 0.5)")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    first, last = args.years
    if not 1 <= first <= last:
        raise SystemExit("--years needs 1 <= A <= B")
    with open(os.path.join(args.run, "run_config.json")) as f:
        ocean = json.load(f)["ocean"]
    if ocean != "data":
        raise SystemExit("the sink comes from a run with observed SST (--ocean data), "
                         "but {} has --ocean {}".format(args.run, ocean))

    net = sum(sign * monthly_climatology(args.run, first, last, name)[0]
              for name, sign in NET_FLUX.items())
    sst, _ = monthly_climatology(args.run, first, last, "surface_temperature")
    lat, lon = model_grid(args.run)
    weights = cell_weights(lat, lon.size)
    sea = sea_mask(args.run)
    ice_free = sea & (sst.min(axis=0) >= FREEZING_FLOOR + args.margin)

    gain = annual_mean(net)

    def mean_over(cells):
        return float(np.sum((weights * gain)[cells]) / np.sum(weights[cells])) if cells.any() else 0.0

    def globe(cells):
        return float(np.sum(weights[cells]) / np.sum(weights))

    sink = mean_over(ice_free)
    field = np.repeat(np.where(ice_free, -sink, 0.0)[None], 12, axis=0)
    xr.Dataset(
        {VARIABLE: (("month", "lat", "lon"), field, {"units": "W m^-2"})},
        coords={"month": np.arange(1, 13), "lat": lat, "lon": lon},
        attrs={"source_run": os.path.abspath(args.run),
               "model_years": "{}-{}".format(first, last),
               "heat_sink": sink,
               "description": "flux correction: constant heat sink over the ice-free sea"},
    ).to_netcdf(args.out)

    rest = sea & ~ice_free
    print("wrote {} (model years {}-{})".format(args.out, first, last))
    print("heat sink {:.4f} W m^-2 over the ice-free sea ({:.1%} of the globe), {:.4f} in the global mean".format(
        sink, globe(ice_free), sink * globe(ice_free)))
    print("the rest of the sea ({:.1%} of the globe) gains {:.4f} W m^-2 and gets no sink".format(
        globe(rest), mean_over(rest)))
    return sink


if __name__ == "__main__":
    main()
