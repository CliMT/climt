"""Three-planet aquaplanet driver: single column and T24 GCM from one component list.

Usage::

    PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \\
        --planet {earth,titan,trappist1e} --mode {column,gcm} \\
        --days 30 --dt 30 --out debug_data/aquaplanet
"""
from __future__ import annotations

import argparse
from datetime import timedelta
import os
from pathlib import Path
import sys
import time

import numpy as np
import xarray as xr
from sympl import AdamsBashforth, TimeDifferencingWrapper

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
MAIN_REPO_ROOT = (
    REPO_ROOT.parent.parent if REPO_ROOT.parent.name == ".worktrees" else REPO_ROOT
)
DEFAULT_OUT = str(MAIN_REPO_ROOT / "debug_data" / "aquaplanet")

from climt import get_grid  # noqa: E402
from examples.aquaplanet.planets import (  # noqa: E402
    CORK_RADIATION_NOTE,
    OCEAN_INTERVAL,
    PLANETS,
    RADIATION,
    RADIATION_INTERVAL,
    activate,
    make_physics,
    make_state,
    make_surface,
    radiative_methane,
)

MODES = ("column", "gcm")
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
DAY = timedelta(days=1)


def _validate_inputs(
    planet: str, mode: str, days: int, dt_minutes: float, radiation: str
) -> timedelta:
    if planet not in PLANETS:
        raise ValueError(f"Unknown planet {planet!r}; expected one of {tuple(PLANETS)}")
    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}; expected one of {MODES}")
    if radiation not in RADIATION:
        raise ValueError(
            f"Unknown radiation scheme {radiation!r}; expected one of {RADIATION}"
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
    (``HuangCondensation``, ``StableBoundaryLayer``) in ``TimeDifferencingWrapper``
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


def _toa_net_flux(state: dict) -> np.ndarray:
    """Net downward radiative flux at TOA (top interface), W m^-2."""
    sw_down = np.asarray(state["downwelling_shortwave_flux_in_air"].values)[-1]
    sw_up = np.asarray(state["upwelling_shortwave_flux_in_air"].values)[-1]
    lw_down = np.asarray(state["downwelling_longwave_flux_in_air"].values)[-1]
    lw_up = np.asarray(state["upwelling_longwave_flux_in_air"].values)[-1]
    return (sw_down - sw_up) + (lw_down - lw_up)


def _field_in_units(state: dict, name: str, units: str | None = None) -> np.ndarray:
    field = state[name]
    if units is not None and hasattr(field, "to_units"):
        return np.asarray(field.to_units(units).values, dtype=float)
    return np.asarray(field.values, dtype=float)


def _zonal_and_global(arr: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (zonal_mean, area_weighted_global_mean) over horizontal axes (lat, lon)."""
    if arr.ndim == 3:
        zonal = arr.mean(axis=2)  # (nz, ny)
        global_mean = zonal @ weights  # (nz,)
        return zonal, global_mean
    zonal = arr.mean(axis=1)  # (ny,)
    global_mean = np.asarray(float(zonal @ weights))
    return zonal, global_mean


def run(
    planet: str,
    mode: str,
    days: int | None = None,
    dt_minutes: float | None = None,
    out: str = DEFAULT_OUT,
    nx: int = 80,
    ny: int = 40,
    nz: int = 25,
    report_every: int = 10,
    radiation: str = "socrates",
    checkpoint_every: int = 30,
) -> str:
    """Run one planet in column or GCM mode and write daily means to netCDF.

    The file is rewritten every ``checkpoint_every`` days (0 turns this off) and
    when the run goes non-finite, with the days completed so far
    (attribute ``days_completed``), so a crash or a kill keeps them.
    """
    if planet in PLANETS:
        if days is None:
            days = PLANETS[planet].days
        if dt_minutes is None:
            dt_minutes = PLANETS[planet].timestep_minutes
    dt = _validate_inputs(planet, mode, days, dt_minutes, radiation)
    steps_per_day = int(DAY // dt)

    p = activate(planet, radiation=radiation)
    physics = make_physics(p, radiation=radiation)
    surface = make_surface(p)

    # The only difference between column and GCM is the grid and the stepper.
    # GFS takes the whole list; in the column the wrapped Steppers step themselves.
    if mode == "gcm":
        from gfs_dynamical_core import GFSDynamicalCore
        grid = get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=p.surface_pressure)
        stepper, steppers = GFSDynamicalCore(physics, number_of_damped_levels=3), []
    else:
        grid = get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=p.surface_pressure)
        stepper, steppers = make_column_stepper(physics)

    state = make_state(
        p, grid, physics, surface, dycore=stepper if mode == "gcm" else None
    )
    state.update(surface.prime(state, recompute=True))

    lat = np.asarray(state["latitude"].values[:, 0], dtype=float)
    p_hpa = np.asarray(state["air_pressure"].values, dtype=float).mean(axis=(1, 2)) / 100.0
    weights = np.cos(np.radians(lat))
    weights = weights / weights.sum()

    global_profiles = {name: np.zeros((days, nz), dtype=float) for name in PROFILE_FIELDS}
    zonal_profiles = (
        {name: np.zeros((days, nz, len(lat)), dtype=float) for name in PROFILE_FIELDS}
        if mode == "gcm"
        else {}
    )
    scalars = {
        name: np.zeros((days,), dtype=float)
        for name in SCALAR_FIELDS + ("toa_net_flux",)
    }

    os.makedirs(out, exist_ok=True)
    suffix = "_cork" if radiation == "cork" else ""
    out_path = os.path.join(out, f"{planet}_{mode}{suffix}.nc")

    def _write(n_done: int) -> None:
        """Write the daily means of the first ``n_done`` days to ``out_path``."""
        coords = {
            "day": np.arange(1, n_done + 1, dtype=int),
            "pressure": ("pressure", p_hpa, {"units": "hPa"}),
        }
        if mode == "gcm":
            coords["lat"] = ("lat", lat, {"units": "degrees_north"})

        data_vars = {}
        profile_units = {
            "air_temperature": "K",
            "specific_humidity": "kg/kg",
            "eastward_wind": "m s^-1",
            "cloud_area_fraction_in_atmosphere_layer": "1",
        }
        scalar_units = {
            "surface_temperature": "K",
            "toa_net_flux": "W m^-2",
            "convective_precipitation_rate": "m s^-1",
            "stratiform_precipitation_rate": "m s^-1",
            "ocean_freezing_floor_heat_flux": "W m^-2",
        }
        for name in PROFILE_FIELDS:
            data_vars[name] = (("day", "pressure"), global_profiles[name][:n_done], {"units": profile_units[name]})
            if mode == "gcm":
                data_vars[f"{name}_zonal_mean"] = (
                    ("day", "pressure", "lat"),
                    zonal_profiles[name][:n_done],
                    {"units": profile_units[name]},
                )
        for name, arr in scalars.items():
            data_vars[name] = (("day",), arr[:n_done], {"units": scalar_units[name]})

        ds = xr.Dataset(data_vars, coords=coords)
        attrs = dict(
            planet=planet,
            mode=mode,
            radiation=radiation,
            dt_minutes=float(dt_minutes),
            days=int(days),
            days_completed=int(n_done),
            stellar_irradiance=float(p.stellar_irradiance),
            surface_pressure=float(p.surface_pressure),
            floor_temperature=float(p.floor),
        )
        if radiation == "cork":
            attrs["cork_sw_table"] = p.cork_sw_table
            attrs["cork_lw_table"] = p.cork_lw_table
            attrs["radiation_note"] = CORK_RADIATION_NOTE
        else:
            attrs["sw_file"] = p.sw_file
            attrs["lw_file"] = p.lw_file
        ds.attrs.update(attrs)

        # Write to a temporary file and rename, so a crash mid-write never leaves a
        # truncated file in place of the last good checkpoint.
        tmp_path = out_path + ".tmp"
        ds.to_netcdf(tmp_path)
        os.replace(tmp_path, out_path)

    t0 = time.time()
    days_done = 0
    try:
        for day in range(days):
            prof_g_sum = {name: np.zeros(nz, dtype=float) for name in PROFILE_FIELDS}
            prof_z_sum = (
                {name: np.zeros((nz, len(lat)), dtype=float) for name in PROFILE_FIELDS}
                if mode == "gcm"
                else {}
            )
            scal_sum = {name: 0.0 for name in scalars}

            for step in range(steps_per_day):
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

                if not (
                    np.all(np.isfinite(state["air_temperature"].values))
                    and np.all(np.isfinite(state["surface_temperature"].values))
                    and np.all(np.isfinite(state["eastward_wind"].values))
                ):
                    raise FloatingPointError(
                        f"{planet} ({mode}) went non-finite on day {day + 1}, step {step + 1} "
                        f"(dt={dt_minutes} min)"
                    )

                for name in PROFILE_FIELDS:
                    arr = _field_in_units(state, name)
                    zonal, gmean = _zonal_and_global(arr, weights)
                    prof_g_sum[name] += gmean / steps_per_day
                    if mode == "gcm":
                        prof_z_sum[name] += zonal / steps_per_day

                for name in SCALAR_FIELDS:
                    if name in state:
                        units = "m s^-1" if "precipitation_rate" in name else None
                        arr = _field_in_units(state, name, units=units)
                        _, gmean = _zonal_and_global(arr, weights)
                        scal_sum[name] += float(gmean) / steps_per_day
                _, toa_gmean = _zonal_and_global(_toa_net_flux(state), weights)
                scal_sum["toa_net_flux"] += float(toa_gmean) / steps_per_day

            for name in PROFILE_FIELDS:
                global_profiles[name][day] = prof_g_sum[name]
                if mode == "gcm":
                    zonal_profiles[name][day] = prof_z_sum[name]
            for name in scalars:
                scalars[name][day] = scal_sum[name]
            days_done = day + 1

            if checkpoint_every and (day + 1) % checkpoint_every == 0 and day < days - 1:
                _write(day + 1)

            if (day + 1) % report_every == 0 or day == 0 or day == days - 1:
                elapsed = time.time() - t0
                print(
                    f"[{planet} {mode}] day {day + 1:4d}/{days} "
                    f"Ts={scalars['surface_temperature'][day]:6.2f} K "
                    f"TOA={scalars['toa_net_flux'][day]:+7.2f} W/m2 "
                    f"floor={scalars['ocean_freezing_floor_heat_flux'][day]:6.2f} W/m2 "
                    f"[{elapsed:.1f} s]",
                    flush=True,
                )
    except BaseException:
        # A blow-up shows up as FloatingPointError here, or first as an error from
        # a component (CoupledSurface refuses non-finite fluxes): keep the days done.
        if days_done:
            _write(days_done)
        raise

    _write(days)
    print(f"wrote {out_path}", flush=True)
    return out_path


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Run Earth, Titan, or TRAPPIST-1e aquaplanet in column or GCM mode."
    )
    parser.add_argument("--planet", required=True, choices=tuple(PLANETS))
    parser.add_argument("--mode", required=True, choices=MODES)
    parser.add_argument("--days", type=int, default=None)
    parser.add_argument("--dt", type=float, default=None, dest="dt_minutes")
    parser.add_argument("--radiation", default="socrates", choices=RADIATION)
    parser.add_argument("--out", default=DEFAULT_OUT)
    parser.add_argument("--nx", type=int, default=80)
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--nz", type=int, default=25)
    parser.add_argument("--report-every", type=int, default=10)
    parser.add_argument("--checkpoint-every", type=int, default=30)
    args = parser.parse_args(argv)
    run(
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
    )


if __name__ == "__main__":
    main()
