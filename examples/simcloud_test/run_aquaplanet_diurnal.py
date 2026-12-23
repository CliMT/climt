"""RRTMG's per-column loop runs multi-threaded via OpenMP inside climt itself
(see CLIMT_OPENMP_CHANGES.md). Thread counts (OpenMP, MKL/BLAS, numexpr, numba)
default to 8 and are set at the top of this file, before numpy is imported:
left alone, MKL grabs every core on the box (~9800% CPU in htop for a single
run). Override any of them by setting the env var before launching.
"""
import os

# Thread counts, default 8 (override by setting them before launching). They are
# read when numpy/MKL, climt's OpenMP RRTMG and numba load, so they are set here,
# before any of those are imported. No LD_PRELOAD is needed: see
# ../../CLIMT_OPENMP_CHANGES.md ("Runtime requirements", 2026-11-18).
for _key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "8")
os.environ.setdefault("NUMBA_NUM_THREADS", os.environ["OMP_NUM_THREADS"])  # SimCloud's numba kernel

import argparse
import datetime
import time as walltime
from datetime import timedelta

import numpy as np
import xarray as xr
from sympl import (NetCDFMonitor, TimeDifferencingWrapper, UpdateFrequencyWrapper, DataArray,
                    set_constant, TendencyComponent)
from climt import (SimplePhysics, SlabSurface, RRTMGLongwave, RRTMGShortwave,
                    EmanuelConvection, Instellation, get_grid, get_default_state)
from gfs_dynamical_core import GFSDynamicalCore

from climt import SimCloud, LagrangianPressureTendency, DiagnosticAsTendency


class InstellationDiagnostic(TendencyComponent):
    """
    climt's Instellation (real zenith angle from state['time']/latitude/
    longitude -- actual obliquity, orbital seasonal cycle, and Earth
    rotation for a real diurnal cycle) wrapped as a zero-tendency
    TendencyComponent, so it can sit directly in GFSDynamicalCore's
    component list instead of a fixed solar_zenith_angle set once at init.
    """

    input_properties = {}
    diagnostic_properties = {}
    tendency_properties = {}

    def __init__(self, instellation_instance=None, **kwargs):
        self._instellation = instellation_instance or Instellation(**kwargs)
        self.input_properties = self._instellation.input_properties
        self.diagnostic_properties = self._instellation.diagnostic_properties
        self.tendency_properties = {}
        super(InstellationDiagnostic, self).__init__()

    def array_call(self, state):
        """Runs the wrapped Instellation and returns (empty tendencies, its solar_zenith_angle diagnostic)."""
        diagnostics = self._instellation.array_call(state)
        return {}, diagnostics

HERE = os.path.dirname(__file__)
OUT_DIR = os.path.join(HERE, 'aquaplanet_diurnal_run_output')
os.makedirs(OUT_DIR, exist_ok=True)

MODEL_TIME_STEP = timedelta(minutes=10)
STEPS_PER_DAY = int(86400 / MODEL_TIME_STEP.total_seconds())
RADIATION_STEP = timedelta(hours=1)

# Exploratory-run checkpointing, per PI guidance: for a long (10-20yr) run
# whose purpose is just to see what the configuration does, don't store the
# dense diagnostic time series at all -- only periodic, kept (not
# overwritten) full-state snapshots, frequent enough to resume from if it
# crashes. Switch --dense-output on for a run meant to actually be analyzed.
CHECKPOINT_INTERVAL_DAYS = 182  # ~6 months
STEPS_PER_CHECKPOINT = CHECKPOINT_INTERVAL_DAYS * STEPS_PER_DAY

STORE_INTERVAL = timedelta(hours=12)
STEPS_PER_STORE = int(STORE_INTERVAL.total_seconds() / MODEL_TIME_STEP.total_seconds())

STORE_DTYPE = np.float32

STORE_FIELDS = [
    'air_temperature', 'air_pressure', 'eastward_wind', 'northward_wind',
    'air_pressure_on_interface_levels', 'surface_air_pressure',
    'specific_humidity', 'surface_temperature', 'solar_zenith_angle',
    'air_temperature_tendency_from_convection',
    'convective_precipitation_rate', 'stratiform_precipitation_rate',
    'surface_upward_latent_heat_flux', 'surface_upward_sensible_heat_flux',
    'cloud_area_fraction_in_atmosphere_layer',
    'mass_content_of_cloud_liquid_water_in_atmosphere_layer',
    'mass_content_of_cloud_ice_in_atmosphere_layer',
    # radiative fluxes + heating rates, all-sky and clear-sky -- lets us
    # compute cloud radiative effect (CRE) = all-sky minus clear-sky
    'upwelling_shortwave_flux_in_air', 'downwelling_shortwave_flux_in_air',
    'upwelling_shortwave_flux_in_air_assuming_clear_sky',
    'downwelling_shortwave_flux_in_air_assuming_clear_sky',
    'upwelling_longwave_flux_in_air', 'downwelling_longwave_flux_in_air',
    'upwelling_longwave_flux_in_air_assuming_clear_sky',
    'downwelling_longwave_flux_in_air_assuming_clear_sky',
    'air_temperature_tendency_from_shortwave',
    'air_temperature_tendency_from_shortwave_assuming_clear_sky',
    'air_temperature_tendency_from_longwave',
    'air_temperature_tendency_from_longwave_assuming_clear_sky',
]

OUT_PATH = os.path.join(OUT_DIR, 'aquaplanet_diurnal.nc')
CHECKPOINT_PATH = os.path.join(OUT_DIR, 'checkpoints.nc')


def _downcast_for_storage(state, names):
    snapshot = {'time': state['time']}
    for name in names:
        if name not in state:
            continue
        da = state[name]
        snapshot[name] = DataArray(da.values.astype(STORE_DTYPE), dims=da.dims, attrs=da.attrs)
    return snapshot


def save_checkpoint(state, day):
    """Single, growing file -- each call appends a new 'checkpoint' slice
    (indexed by day) instead of writing a separate file, so a long
    exploratory run still accumulates its full resumable history (per PI
    guidance: multiple kept snapshots, not just the latest) without
    scattering it across dozens of files. Rewrites the whole file each time
    (read existing + concat + write); cheap at this scale -- a 20yr run at
    the 182-day interval below is only ~40 checkpoints total -- and avoids
    the fragility of netCDF4 unlimited-dimension appends via xarray."""
    data_vars = {}
    for k, v in state.items():
        if not isinstance(v, DataArray):
            continue
        if v.values.dtype.kind == 'S':
            v = DataArray(v.values.astype(str), dims=v.dims, attrs=v.attrs)
        data_vars[k] = v.expand_dims(checkpoint=[day])
    new_ds = xr.Dataset(data_vars)
    new_ds = new_ds.assign_coords(restart_time=('checkpoint', [str(state['time'])]))

    if os.path.isfile(CHECKPOINT_PATH):
        with xr.open_dataset(CHECKPOINT_PATH, decode_timedelta=False) as existing:
            existing = existing.load()
        combined = xr.concat([existing, new_ds], dim='checkpoint')
    else:
        combined = new_ds

    tmp_path = CHECKPOINT_PATH + '.tmp'
    combined.to_netcdf(tmp_path)
    os.replace(tmp_path, CHECKPOINT_PATH)
    return CHECKPOINT_PATH


def load_checkpoint(day=None):
    """Loads the latest checkpoint by default, or a specific `day` if given
    (any day previously passed to save_checkpoint -- all of them are kept)."""
    ds = xr.open_dataset(CHECKPOINT_PATH, decode_timedelta=False)
    idx = -1 if day is None else list(ds['checkpoint'].values).index(day)
    picked_day = int(ds['checkpoint'].values[idx])
    slice_ds = ds.isel(checkpoint=idx)
    state = {name: DataArray(da.values, dims=da.dims, attrs=da.attrs)
             for name, da in slice_ds.data_vars.items()}
    state['time'] = datetime.datetime.fromisoformat(str(slice_ds['restart_time'].values))
    ds.close()
    return state, picked_day


def find_latest_checkpoint():
    if not os.path.isfile(CHECKPOINT_PATH):
        return None, -1
    with xr.open_dataset(CHECKPOINT_PATH, decode_timedelta=False) as ds:
        day = int(ds['checkpoint'].values[-1])
    return CHECKPOINT_PATH, day


def build_dycore(nx, ny):
    simple_physics = TimeDifferencingWrapper(SimplePhysics())
    slab_surface = SlabSurface()
    convection = EmanuelConvection()
    omega = DiagnosticAsTendency(LagrangianPressureTendency(ny=ny, nx=nx))
    cloud = DiagnosticAsTendency(SimCloud())
    instellation = UpdateFrequencyWrapper(InstellationDiagnostic(), RADIATION_STEP)
    # RRTMG's per-column loop is parallelized via OpenMP inside climt itself
    # (see CLIMT_OPENMP_CHANGES.md) -- controlled entirely at runtime via the
    # OMP_NUM_THREADS environment variable, nothing to wire up
    # here. Replaces the old ColumnParallelComponent multiprocessing wrapper.
    radiation_sw = UpdateFrequencyWrapper(RRTMGShortwave(mcica=True), RADIATION_STEP)
    radiation_lw = UpdateFrequencyWrapper(RRTMGLongwave(mcica=True), RADIATION_STEP)

    dycore = GFSDynamicalCore(
        [simple_physics, slab_surface, instellation, radiation_sw, radiation_lw, convection, omega, cloud],
        number_of_damped_levels=5)
    return dycore


def fresh_state(dycore, grid):
    state = get_default_state([dycore], grid_state=grid)

    latitudes = state['latitude'].values
    lat_rad = np.radians(latitudes)

    state['eastward_wind'].values[:] = np.random.randn(*state['eastward_wind'].shape)
    state['ocean_mixed_layer_thickness'].values[:] = 25.0
    state['surface_temperature'].values[:] = 290.0 - 40.0 * np.sin(lat_rad) ** 2

    return state


def run(days, nx, ny, restart=False, dense_output=False):
    set_constant('stellar_irradiance', value=1367, units='W m^-2')
    grid = get_grid(nx=nx, ny=ny)
    dycore = build_dycore(nx, ny)
    _run(dycore, grid, days, restart, dense_output)


def _run(dycore, grid, days, restart, dense_output):
    if restart:
        path, day_offset = find_latest_checkpoint()
        if path is None:
            raise SystemExit(f"--restart given but no {CHECKPOINT_PATH} found")
        state, day_offset = load_checkpoint()
        print(f"Resuming from {path} (day {day_offset}), advancing {days} more days", flush=True)
    else:
        state = fresh_state(dycore, grid)
        day_offset = 0
        for f in [CHECKPOINT_PATH, OUT_PATH]:
            if os.path.isfile(f):
                os.remove(f)

    monitor = NetCDFMonitor(OUT_PATH, store_names=STORE_FIELDS, write_on_store=True) if dense_output else None

    t0 = walltime.time()
    num_steps = days * STEPS_PER_DAY

    for i in range(num_steps):
        diag, state = dycore(state, MODEL_TIME_STEP)
        state.update(diag)
        state['time'] += MODEL_TIME_STEP

        if monitor is not None and (i + 1) % STEPS_PER_STORE == 0:
            monitor.store(_downcast_for_storage(state, STORE_FIELDS))

        if (i + 1) % STEPS_PER_CHECKPOINT == 0:
            day = day_offset + (i + 1) // STEPS_PER_DAY
            path = save_checkpoint(state, day)
            print(f"  saved checkpoint -> {path}", flush=True)

        if (i + 1) % STEPS_PER_DAY == 0:
            day = day_offset + (i + 1) // STEPS_PER_DAY
            u = state['eastward_wind'].values
            q = state['specific_humidity'].values
            ts = state['surface_temperature'].values
            cf = state['cloud_area_fraction_in_atmosphere_layer'].values
            elapsed = walltime.time() - t0
            print(f"  day {day:4d}: max_u={u.max():.2f} m/s  max_q={q.max()*1000:.3f} g/kg  "
                  f"Ts=[{ts.min():.1f},{ts.max():.1f}] K  mean_cf={cf.mean():.4f}  "
                  f"({elapsed:.0f}s)", flush=True)

    final_day = day_offset + num_steps // STEPS_PER_DAY
    path = save_checkpoint(state, final_day)
    print(f"Done: {days} days -> final checkpoint {path}"
          + (f", dense output -> {OUT_PATH}" if dense_output else ""), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--days', type=int, default=720)
    parser.add_argument('--nx', type=int, default=64, help="T21-equivalent default")
    parser.add_argument('--ny', type=int, default=32, help="T21-equivalent default")
    parser.add_argument('--restart', action='store_true')
    parser.add_argument('--smoke-test', action='store_true',
                         help="tiny run on a small grid, just to check the component stack works")
    parser.add_argument('--dense-output', action='store_true',
                         help="also write the dense 12h diagnostic time series. Off by default "
                              "for the exploratory long-run phase -- see checkpoints instead.")
    args = parser.parse_args()

    if args.smoke_test:
        args.days = 1
        args.nx = 32
        args.ny = 16

    run(args.days, args.nx, args.ny, restart=args.restart, dense_output=args.dense_output)
