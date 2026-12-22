"""Earth AMIP on JAX: observed SST, bucket land, land ice, topography and clouds.

Usage::

    PYTHONPATH=$PWD conda run -n climt-dev python examples/amip/run.py \\
        --years 1 --nz 28 --out debug_data/amip [--resume]

One compiled ``climt.build_gcm`` model at 95x48, 10 minute steps. In order:
``KeplerInstellation``, ``LagrangianPressureTendency`` (omega), ``SimCloud``,
``CorkCloudOptics``, CORK shortwave and longwave (hourly),
``HuangCondensation``, ``EmanuelConvectionPython``, ``StableBoundaryLayer``
(``surface_fluxes="external"``), the dynamics, then the surfaces: ``DataOcean``
on the sea (bulk fluxes), ``BucketHydrology`` on land and ``LandIceSurface`` on
Antarctica and Greenland (their own fluxes).

Gases: the CO2 of CORK's longwave is ``settings.GAS_MOLE_FRACTIONS``'s. CORK's
Earth tables have no O3, CH4 or N2O (nor CFCs), and the shortwave's CO2 is fixed
at 376 ppm, so changing CO2 changes the longwave only.

The run is written to one ``climt.io`` store, ``<out>/amip_nz<nz>``: daily
global and zonal means, monthly mean maps, and a checkpoint every 30 days.
``--resume`` continues from the newest checkpoint, bit for bit. Building a
model loads climt's Earth profile and sets the solar constant and the
reference pressure, all of which are global. There is no numba backend:
``build_gcm`` compiles the JAX dynamical core only (``amip_runs.py`` in
``examples/simcloud_test`` is the numba/sympl AMIP).

The boundary layer mixes dry static energy (``StableBoundaryLayer``'s default);
``amip_runs.py`` mixes temperature (``diffuse='temperature'``). Global mean
sensible heat flux on day 10 at 63x32, 20 levels, in W m^-2: 4.72 as built,
8.94 mixing temperature, 6.84 with 5.9 K/day taken off CORK's lowest-layer
longwave heating, 11.59 with both (the RRTMG AMIP gave 10.8 at 95x48, 28
levels).

Known issue: the JAX dynamics of gfs_dynamical_core 0.3.6 step the dry
temperature where the Fortran core steps the virtual temperature
(``jax/pure_step.py`` lines 71 and 369), but still add a virtual-temperature
tendency (lines 316 to 318). Evaporation then warms the air by about 7 % of its
latent heat (3.53 W m^-2 for 49.9), and moisture does not act on the pressure
gradient. Make no production moist run until the core is fixed.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timedelta
import json
import os
from pathlib import Path
import sys
import time
from typing import NamedTuple

import numpy as np
import sympl
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
DEFAULT_OUT = str(REPO_ROOT / "debug_data" / "amip")

import climt  # noqa: E402
from climt import CoupledSurface, Surface  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint,
    Derived,
    Every,
    GlobalMean,
    Monthly,
    OutputPlan,
    TimeMean,
    ZonalMean,
    open_run,
)
from examples.amip import settings  # noqa: E402
from examples.amip.initial_state import (  # noqa: E402
    set_balanced_pressure,
    set_gases,
    set_surface_albedo,
)

SW_TABLE = "earth_low_res_sw"
LW_TABLE = "earth_low_res_lw"
SST_PATH = os.path.join(os.path.dirname(climt.__file__), "_data", "data_ocean",
                        "earth_sst_climatology_1deg.nc")
# The driver filters the topography (make_setup), so the dynamics must not.
DYCORE_OPTIONS = dict(number_of_damped_levels=settings.DAMPED_LEVELS,
                      damping_timescale=settings.DAMPING_DAYS * 86400.0,
                      topography_filter_factor=None)
BACKENDS = ("jax", "numba")


class Setup(NamedTuple):
    """The initial state and the components, as ``build_gcm`` takes them."""
    state: dict
    diagnostics: list
    tendencies: list
    surface: CoupledSurface


def _set_constants():
    """climt's Earth profile (its rotation rate is not rounded, sympl's is),
    then this run's solar constant and atmospheric mass. All global."""
    climt.load_atmospheric_properties("earth")
    sympl.set_constant("stellar_irradiance", settings.SOLAR_CONSTANT, "W m^-2")
    sympl.set_constant("reference_air_pressure", settings.REFERENCE_SURFACE_PRESSURE, "Pa")


def make_physics(nx, ny, qcl_val):
    diagnostics = [
        climt.KeplerInstellation(),
        climt.LagrangianPressureTendency(ny=ny, nx=nx),
        climt.SimCloud(qcl_val=qcl_val),
        climt.CorkCloudOptics(),
    ]
    tendencies = [
        sympl.UpdateFrequencyWrapper(
            climt.CorkShortwaveRadiation(optics="correlated_k", table=SW_TABLE),
            settings.RADIATION_TIME_STEP),
        sympl.UpdateFrequencyWrapper(
            climt.CorkLongwaveRadiation(optics="correlated_k", table=LW_TABLE),
            settings.RADIATION_TIME_STEP),
        sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
        climt.EmanuelConvectionPython(minimum_convecting_layer=settings.CONVECTION_MIN_LAYER),
        sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer(surface_fluxes="external")),
    ]
    return diagnostics, tendencies


def make_surface(sst, land_ice_levels):
    """``interval=None`` on all three: every surface is called every step."""
    return CoupledSurface([
        Surface(climt.DataOcean(sst_dataset=sst, compute_fluxes=False), "sea"),
        Surface(climt.BucketHydrology(soil_moisture_max=settings.SOIL_MOISTURE_MAX),
                "land", fluxes="model"),
        Surface(climt.LandIceSurface(levels=land_ice_levels,
                                     albedo=settings.ALBEDO_VALUES["land_ice"],
                                     implicit_fluxes=True,
                                     # the one surface albedo CORK reads
                                     albedo_names=("surface_albedo_for_direct_shortwave",)),
                "land_ice", fluxes="model"),
    ])


def check_land_ice_height(state, land_ice):
    """``LandIceSurface``'s maximum height, which its compiled form cannot check."""
    height = np.asarray(state["land_ice_thickness"].values)
    maximum = land_ice._ice._max_height
    if height.size and height.max() > maximum:
        raise ValueError(
            f"land ice of {height.max():g} m exceeds the maximum of {maximum:g} m")


def make_setup(nx=95, ny=48, nz=28, qcl_val=settings.CORK_QCL_VAL, start=datetime(2000, 1, 1),
               sst=None, land_mask=None, land_ice_levels=2000):
    """Set the constants, build the components and the initial state.

    The state is that of ``amip_runs.py``'s ``fresh_state``: isothermal, the
    surface pressure in balance with the (Hoskins-filtered) topography, full
    buckets, the land ice's initial columns, and the surfaces primed (so the
    sea has its first SST).
    """
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX
    from gfs_dynamical_core.topography import hoskins_filter

    _set_constants()
    diagnostics, tendencies = make_physics(nx, ny, qcl_val)
    surface = make_surface(SST_PATH if sst is None else sst, land_ice_levels)
    land_mask = climt.LandMask() if land_mask is None else land_mask

    grid = climt.get_grid(nx=nx, ny=ny, nz=nz)
    dycore = GFSDynamicsJAX(tendencies, **DYCORE_OPTIONS)
    state = climt.get_default_state([dycore], grid_state=grid)
    models = [s.model for s in surface.surfaces]
    own_start = [m for m in models if hasattr(m, "initial_fields")]
    # one component at a time: sympl can't combine '*' dims with (lat, lon)
    for component in diagnostics + [m for m in models if m not in own_start]:
        for name, field in climt.get_default_state([component], grid_state=grid).items():
            state.setdefault(name, field)
    state["time"] = start
    state["surface_temperature"].values[:] = settings.INITIAL_SURFACE_TEMPERATURE
    state["specific_humidity"].values[:] = settings.INITIAL_SPECIFIC_HUMIDITY
    state["lwe_thickness_of_soil_moisture_content"].values[:] = settings.SOIL_MOISTURE_MAX
    state["soil_layer_thickness"].values[:] = settings.SOIL_LAYER_THICKNESS
    state["surface_longwave_emissivity"].values[:] = 1.0
    state.update(land_mask(state))

    phi = state["surface_geopotential"].values
    # the JAX dynamics' truncation (the Fortran core's too), where the filter must reach
    # its factor: the dynamics drop every wavenumber above it
    phi[:] = hoskins_filter(phi.reshape(ny, nx), truncation=int(nx / 3 - 2),
                            factor_at_truncation=settings.HOSKINS_FACTOR_AT_TRUNCATION
                            ).reshape(phi.shape)
    # The JAX dynamics hold the dry mass of the initial state (they do not rescale
    # to reference_air_pressure, as the Fortran core does), so set it here.
    set_balanced_pressure(state, mean_pressure=settings.REFERENCE_SURFACE_PRESSURE)
    set_surface_albedo(state)
    set_gases(state)
    for model in own_start:     # after the land mask, whose land_ice_thickness they replace
        state.update(model.initial_fields(state))
    for model in own_start:
        check_land_ice_height(state, model)
    state.update(surface.prime(state, recompute=True))
    return Setup(state, diagnostics, tendencies, surface)


def build_amip(nx=95, ny=48, nz=28, dt_minutes=10, backend="jax", qcl_val=settings.CORK_QCL_VAL,
               start=datetime(2000, 1, 1), sst=None, land_mask=None, land_ice_levels=2000):
    """The compiled AMIP model and its initial state.

    ``sst`` is a path or Dataset for ``DataOcean`` (default: climt's Earth
    climatology); ``land_mask`` is a ``LandMask`` (default: climt's Earth
    geography and topography). The constants set here are global.
    """
    if backend not in BACKENDS:
        raise ValueError(f"backend must be one of {BACKENDS}, got {backend!r}")
    if backend != "jax":
        raise ValueError(
            "build_gcm has no numba backend (it compiles the JAX dynamical core only); "
            "the numba AMIP is examples/simcloud_test/amip_runs.py")
    import jax

    jax.config.update("jax_enable_x64", True)
    setup = make_setup(nx=nx, ny=ny, nz=nz, qcl_val=qcl_val, start=start, sst=sst,
                       land_mask=land_mask, land_ice_levels=land_ice_levels)
    model = climt.build_gcm(
        setup.state,
        timestep=timedelta(minutes=dt_minutes),
        diagnostic_components=setup.diagnostics,
        tendency_components=setup.tendencies,
        surface=setup.surface,
        dycore=DYCORE_OPTIONS,
        backend="jax",
    )
    return model, setup.state


# ---- output --------------------------------------------------------------------

def _outgoing_longwave(xp, upwelling_longwave_flux_in_air):
    return upwelling_longwave_flux_in_air[-1]


def _net_downward_shortwave(xp, downwelling_shortwave_flux_in_air, upwelling_shortwave_flux_in_air):
    return downwelling_shortwave_flux_in_air[-1] - upwelling_shortwave_flux_in_air[-1]


def _outgoing_shortwave(xp, upwelling_shortwave_flux_in_air):
    return upwelling_shortwave_flux_in_air[-1]


def _total_cloud(xp, cloud_area_fraction_in_atmosphere_layer):
    return 1.0 - xp.prod(1.0 - cloud_area_fraction_in_atmosphere_layer, axis=0)


DERIVED = (
    Derived("toa_outgoing_longwave_flux", "W m^-2", ("lat", "lon"),
            ("upwelling_longwave_flux_in_air",), _outgoing_longwave),
    Derived("toa_net_downward_shortwave_flux", "W m^-2", ("lat", "lon"),
            ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air"),
            _net_downward_shortwave),
    Derived("toa_outgoing_shortwave_flux", "W m^-2", ("lat", "lon"),
            ("upwelling_shortwave_flux_in_air",), _outgoing_shortwave),
    Derived("random_overlap_total_cloud_fraction", "dimensionless", ("lat", "lon"),
            ("cloud_area_fraction_in_atmosphere_layer",), _total_cloud),
)
PROFILE_FIELDS = ("air_temperature", "specific_humidity", "eastward_wind",
                  "cloud_area_fraction_in_atmosphere_layer", "air_pressure")
SCALAR_FIELDS = ("surface_temperature", "surface_air_pressure", "convective_precipitation_rate",
                 "stratiform_precipitation_rate", "surface_upward_latent_heat_flux",
                 "surface_upward_sensible_heat_flux") + DERIVED
GLOBAL_MEANS = "time_mean_1d_global_mean"


def make_plan(run_dir, checkpoint_every=timedelta(days=30), resume=None):
    """Daily global and zonal means, monthly mean maps and checkpoints."""
    daily = Every(days=1)
    return OutputPlan(run_dir, [
        TimeMean(PROFILE_FIELDS + SCALAR_FIELDS, emit=daily, reduce=GlobalMean()),
        TimeMean(PROFILE_FIELDS + ("latitude",), emit=daily, reduce=ZonalMean()),
        TimeMean(SCALAR_FIELDS, emit=Monthly()),
        Checkpoint(Every(seconds=int(checkpoint_every.total_seconds()))),
    ], resume=resume)


def _holds_output(run_dir: Path) -> bool:
    if (run_dir / "run.json").is_file():
        return bool(open_run(run_dir))      # the committed groups
    # output without a commit record: the plan refuses it, so leave its settings
    return (run_dir / "output.zarr").exists() or any(run_dir.glob("*/part-*.parquet"))


def _write_attributes(run_dir: Path, attrs: dict, resume: bool) -> None:
    """Record the run's settings; a resumed run must have the same ones.

    A fresh run replaces the record of an earlier one that left no output.
    """
    path = run_dir / "attributes.json"
    if resume and path.exists():
        saved = json.loads(path.read_text())
        for name, value in attrs.items():
            if saved.get(name) != value:
                raise ValueError(f"--resume: {run_dir} has {name}={saved.get(name)!r}, "
                                 f"but this run has {value!r}")
    elif not path.exists() or (not resume and not _holds_output(run_dir)):
        run_dir.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(attrs, indent=1))


def _save_geography(run_dir: Path, state: dict) -> None:
    shape = state["surface_temperature"].shape
    xr.Dataset({
        "area_type": (("lat", "lon"), state["area_type"].values.astype(str).reshape(shape)),
        "surface_geopotential": (("lat", "lon"),
                                 state["surface_geopotential"].values.reshape(shape)),
    }).to_netcdf(run_dir / "geography.nc")


def _report(model, run_dir, day, t0):
    ds = open_run(run_dir)[GLOBAL_MEANS].isel(time=-1)
    wind = float(np.hypot(model.state["eastward_wind"], model.state["northward_wind"]).max())
    print(f"day {day:5d}  Ts={float(ds['surface_temperature']):6.2f} K  "
          f"OLR={float(ds['toa_outgoing_longwave_flux']):6.1f}  "
          f"ASR={float(ds['toa_net_downward_shortwave_flux']):6.1f} W/m2  "
          f"cloud={float(ds['random_overlap_total_cloud_fraction']):.3f}  "
          f"max wind={wind:.1f} m/s  [{time.time() - t0:.0f} s]", flush=True)


def run(years, nx=95, ny=48, nz=28, dt_minutes=10, backend="jax", out=DEFAULT_OUT, resume=False,
        qcl_val=settings.CORK_QCL_VAL, start=datetime(2000, 1, 1), land_ice_levels=2000,
        report_every=10, sst=None):
    """Run to ``start`` + round(365 ``years``) days; return the store's path."""
    days = round(365 * years)
    if days < 1:
        raise ValueError(f"years must give at least one day, got {years}")
    model, state = build_amip(nx=nx, ny=ny, nz=nz, dt_minutes=dt_minutes, backend=backend,
                              qcl_val=qcl_val, start=start, sst=sst,
                              land_ice_levels=land_ice_levels)
    run_dir = Path(out) / f"amip_nz{nz}"
    _write_attributes(run_dir, dict(
        nx=nx, ny=ny, nz=nz, dt_minutes=float(dt_minutes), qcl_val=float(qcl_val),
        start=start.isoformat(), land_ice_levels=land_ice_levels,
        sst=str(SST_PATH if sst is None else sst)), resume)
    plan = make_plan(run_dir, resume="latest" if resume else None)
    end = start + timedelta(days=days)
    model.run_until(start, outputs=plan)     # no steps: restores from a checkpoint
    if model.time != start:
        print(f"continuing from {model.time}", flush=True)
    t0 = time.time()
    day_length = timedelta(days=1)
    while model.time < end:
        model.run_until(min(model.time - (model.time - start) % day_length + day_length, end),
                        outputs=plan)
        day = (model.time - start) // day_length
        for name in ("air_temperature", "surface_temperature", "eastward_wind"):
            if not np.all(np.isfinite(np.asarray(model.state[name]))):
                raise FloatingPointError(f"{name} went non-finite on day {day}")
        if day == 1:
            _save_geography(run_dir, state)
        if day % report_every == 0 or day == 1 or day == days:
            _report(model, run_dir, day, t0)
    plan.close()
    print(f"wrote {run_dir}", flush=True)
    return str(run_dir)


def main(argv=None):
    """The command line; returns the run's store path."""
    parser = argparse.ArgumentParser(description="Earth AMIP on JAX.")
    parser.add_argument("--years", type=float, default=1.0, help="length in 365-day years")
    parser.add_argument("--nz", type=int, default=28)
    parser.add_argument("--backend", default="jax", choices=BACKENDS)
    parser.add_argument("--out", default=DEFAULT_OUT)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--nx", type=int, default=95)
    parser.add_argument("--ny", type=int, default=48)
    parser.add_argument("--dt", type=float, default=10, dest="dt_minutes")
    parser.add_argument("--qcl-val", type=float, default=settings.CORK_QCL_VAL)
    parser.add_argument("--land-ice-levels", type=int, default=2000)
    parser.add_argument("--report-every", type=int, default=10)
    return run(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
