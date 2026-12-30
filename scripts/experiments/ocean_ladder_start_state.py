"""Start files for the ocean-ladder runs E2–E4 (plan Task 6, issue #44).

Reads the AMIP run's (E1's) checkpoint dated 1 January of its second model year,
adds ``deep_ocean_temperature`` and writes a one-entry checkpoint file that
``examples/simcloud_test/amip_runs.py --start-from`` accepts.

The deep layer is either

- the rule (default): (2/3) x annual-mean observed SST + (1/3) x 271.35 K; or
- ``--steady-state``: the annual deep-layer temperature at which the Codron
  (Case 7b) transports into the deep layer balance over a year, with the mixed
  layer held at the observed monthly SST and the stress at E1's year-1 monthly
  means (``climt._components.codron_ocean.offline.deep_steady_state``). It is
  clipped to [271.35 K, annual-mean observed SST]; the clipped-cell counts are
  printed. If the solve does not converge the script exits non-zero.

The observed SST is the ``DataOcean`` source (the file E1 is forced with),
monthly means bilinearly interpolated to the model's points. Land cells keep
the deep value of the rule (the ocean never reads them).

Two options exist only to check the script on a short run: ``--entry-time``
picks another checkpoint entry, and ``--repeat-stress`` uses the mean stress of
all daily means for every month when year 1 is incomplete.

Example::

    python scripts/experiments/ocean_ladder_start_state.py \\
        --amip-run debug_data/ocean_ladder/E1 --out start_steady.nc --steady-state
"""
import argparse
import datetime
import importlib.util
import os
import sys

import numpy as np
import xarray as xr

FLOOR = 271.35   # K, the freezing floor of every ocean-ladder run
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _driver():
    """The AMIP driver module, for its checkpoint reader/writer and SST path."""
    path = os.path.join(REPO, "examples", "simcloud_test", "amip_runs.py")
    spec = importlib.util.spec_from_file_location("amip_runs", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_entry(path, when):
    """The checkpoint entry of ``path`` whose restart_time is ``when`` (a state dict)."""
    from sympl import DataArray
    with xr.open_dataset(path, decode_timedelta=False) as ds:
        times = [str(t) for t in ds["restart_time"].values]
        if str(when) not in times:
            raise SystemExit("{} has no entry dated {} (it has {})".format(
                path, when, ", ".join(times)))
        entry = ds.isel(checkpoint=times.index(str(when))).load()
    state = {name: DataArray(da.values, dims=da.dims, attrs=da.attrs)
             for name, da in entry.data_vars.items() if name != "restart_time"}
    state["time"] = when
    return state


def observed_monthly_sst(sst_path, lat, lon):
    """(12, *lat.shape) observed monthly SST (K) at the model's points."""
    from scipy.interpolate import RegularGridInterpolator
    from climt import DataOcean
    source = DataOcean(sst_dataset=sst_path)
    points = np.c_[lat.ravel(), np.mod(lon.ravel(), 360.0)]
    out = []
    for month in source._filled:
        interp = RegularGridInterpolator((source._src_lat, source._src_lon), month,
                                         bounds_error=False, fill_value=None)
        out.append(interp(points).reshape(lat.shape))
    return np.array(out)


def monthly_stress(daily_path, first_year, repeat):
    """(12, lat, lon) monthly means of E1's (eastward, northward) wind stress in year 1."""
    with xr.open_dataset(daily_path) as ds:
        # Runs before the 2026-12-19 rename wrote the stress as *_wind_stress.
        east, north = (("surface_downward_eastward_stress", "surface_downward_northward_stress")
                       if "surface_downward_eastward_stress" in ds
                       else ("eastward_wind_stress", "northward_wind_stress"))
        tx, ty = ds[east].load(), ds[north].load()
    year1 = tx["time"].dt.year == first_year
    months = tx["time"].dt.month
    have = sorted(set(int(m) for m in months[year1].values))
    if have == list(range(1, 13)):
        return tuple(np.array([f.where(year1 & (months == m), drop=True).mean("time").values
                               for m in range(1, 13)]) for f in (tx, ty))
    if not repeat:
        raise SystemExit("{} holds months {} of year {}; the steady state needs all 12 "
                         "(--repeat-stress is for checks only)".format(
                             daily_path, have, first_year))
    return tuple(np.repeat(f.mean("time").values[None], 12, axis=0) for f in (tx, ty))


def steady_deep(state, t_obs, tau_x, tau_y, guess):
    """``deep_steady_state`` on the model grid; returns (lat, lon) model order."""
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from sympl import get_constant
    from climt import CodronOcean
    from climt._components.codron_ocean.geometry import (
        build_ocean_grid, to_model_order, to_ocean_order)
    from climt._components.codron_ocean.kernels_jax import grid_to_jax, split_parameters
    from climt._components.codron_ocean.offline import deep_steady_state

    grid = build_ocean_grid(state["latitude"].values, state["longitude"].values,
                            np.asarray(state["area_type"].values).astype(str),
                            get_constant("planetary_radius", "m"),
                            get_constant("planetary_rotation_rate", "s^-1"))
    sea = np.asarray(state["area_type"].values).astype(str) == "sea"
    switches, numbers = split_parameters(CodronOcean(minimum_temperature=FLOOR)._params)

    def ocean(x):   # (..., lat, lon) model order -> ocean order, land set finite
        x = np.where(sea, x, 0.0)
        return jnp.asarray(np.stack([to_ocean_order(m, grid) for m in x])
                           if x.ndim == 3 else to_ocean_order(x, grid))

    td = deep_steady_state(ocean(t_obs), ocean(tau_x), ocean(tau_y), grid_to_jax(grid),
                           numbers, switches, ocean(guess))
    return to_model_order(np.asarray(td), grid)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--amip-run", required=True, help="E1's output folder")
    p.add_argument("--out", required=True)
    p.add_argument("--steady-state", action="store_true")
    p.add_argument("--entry-time", default=None,
                   help="checkpoint entry to use (ISO time); default 1 January of year 2")
    p.add_argument("--repeat-stress", action="store_true",
                   help="checks only: use the mean stress of all days for every month")
    args = p.parse_args(argv)

    driver = _driver()
    checkpoints = os.path.join(args.amip_run, "checkpoints.nc")
    daily = os.path.join(args.amip_run, "daily_means.nc")
    with xr.open_dataset(daily) as ds:
        first_year = int(ds["time"].dt.year[0])
    when = (datetime.datetime.fromisoformat(args.entry_time) if args.entry_time
            else datetime.datetime(first_year + 1, 1, 1))
    state = read_entry(checkpoints, when)

    lat, lon = state["latitude"].values, state["longitude"].values
    sea = np.asarray(state["area_type"].values).astype(str) == "sea"
    t_obs = observed_monthly_sst(driver.SST_PATH, lat, lon)
    annual = t_obs.mean(axis=0)
    rule = (2.0 / 3.0) * annual + (1.0 / 3.0) * FLOOR
    deep = rule
    if args.steady_state:
        tau_x, tau_y = monthly_stress(daily, first_year, args.repeat_stress)
        try:
            solved = steady_deep(state, t_obs, tau_x, tau_y, rule)
        except RuntimeError as error:
            print("steady state failed: {}".format(error), file=sys.stderr)
            return 1
        low, high = sea & (solved < FLOOR), sea & (solved > annual)
        print("steady state: {} sea cells; clipped {} below {} K and {} above the "
              "annual-mean observed SST".format(int(sea.sum()), int(low.sum()), FLOOR,
                                                int(high.sum())))
        deep = np.where(sea, np.clip(solved, FLOOR, annual), rule)

    from sympl import DataArray
    reference = state["surface_temperature"]
    state["deep_ocean_temperature"] = DataArray(
        np.asarray(deep, dtype=float), dims=reference.dims, attrs={"units": "degK"})
    if os.path.exists(args.out):
        os.remove(args.out)
    driver.save_checkpoint(state, 0, args.out)
    print("wrote {} from {} ({}), deep layer: {}".format(
        args.out, checkpoints, when, "steady state" if args.steady_state else "rule"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
