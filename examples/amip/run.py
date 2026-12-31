"""Earth AMIP on JAX: observed SST, land with a bucket or a soil, land ice, topography and clouds.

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

``--land second-best`` puts ``SecondBEST`` on land instead: a soil of clay with ``--soil-levels`` layers over
2 m (20: 0.1 m each), which rain wets and evaporation dries. It starts at the initial surface temperature with
half of its pores full of water. The albedo of land stays the AMIP's, so that the runs differ in the soil, and in
the drag that belongs to it: ``SurfaceLayerDrag`` instead of the bucket's constant 0.0011. The store then also
holds the soil's water, ice and temperature and its water budget (see ``make_plan``).

The physics is built in ``examples/amip/physics.py``, which
``examples/simcloud_test/amip_runs.py --radiation cork`` also uses.

Gases: ``settings.GAS_MOLE_FRACTIONS``, of which CORK's shortwave table reads CO2 and CH4 and
the longwave table CO2; the shortwave also has O3 and O2, climt's default profiles.

The run is written to one ``climt.io`` store, ``<out>/amip_nz<nz>``: daily
global and zonal means, monthly mean maps, and a checkpoint every 30 days.
``--resume`` continues from the newest checkpoint, bit for bit. Building a
model loads climt's Earth profile and sets the solar constant and the
reference pressure, all of which are global. There is no numba backend:
``build_gcm`` compiles the JAX dynamical core only (``amip_runs.py`` in
``examples/simcloud_test`` is the numba/sympl AMIP).

The boundary layer is ``StableBoundaryLayer`` mixing dry static energy, as in
``amip_runs.py``.

Known issue: the JAX dynamics of gfs_dynamical_core up to 0.3.7 step the dry
temperature where the Fortran core steps the virtual temperature. Evaporation
then warms the air by about 7 % of its latent heat, and moisture does not act on
the pressure gradient. Use 0.3.8 or later.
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
    Mean,
    Monthly,
    Output,
    OutputPlan,
    Sample,
    Transform,
    ZonalMean,
    open_run,
)
from examples.amip import settings  # noqa: E402
from examples.amip.initial_state import (  # noqa: E402
    set_balanced_pressure,
    set_gases,
    set_surface_albedo,
)
from examples.amip.physics import CORK_ALBEDOS, make_physics, set_constants  # noqa: E402

SST_PATH = os.path.join(os.path.dirname(climt.__file__), "_data", "data_ocean",
                        "earth_sst_climatology_1deg.nc")
# The driver filters the topography (make_setup), so the dynamics must not.
DYCORE_OPTIONS = dict(number_of_damped_levels=settings.DAMPED_LEVELS,
                      damping_timescale=settings.DAMPING_DAYS * 86400.0,
                      topography_filter_factor=None)
BACKENDS = ("jax", "numba")
LANDS = ("bucket", "second-best")


class Setup(NamedTuple):
    """The initial state and the components, as ``build_gcm`` takes them."""
    state: dict
    diagnostics: list
    tendencies: list
    surface: CoupledSurface


def make_land(land):
    """The model of the ``"land"`` cells, one of ``LANDS``."""
    if land == "bucket":
        return climt.BucketHydrology(soil_moisture_max=settings.SOIL_MOISTURE_MAX,
                                     minimum_wind_speed=settings.MINIMUM_WIND_SPEED)
    if land == "second-best":
        # without BareSoilAlbedo: the state keeps the AMIP's albedo of land
        return climt.SecondBEST(
            diagnostics=[climt.SoilProperties(),
                         climt.SurfaceLayerDrag(minimum_wind_speed=settings.MINIMUM_WIND_SPEED)],
            minimum_wind_speed=settings.MINIMUM_WIND_SPEED)
    raise ValueError(f"land must be one of {LANDS}, got {land!r}")


def set_land(state, model):
    """The initial state of the land model, in place."""
    if isinstance(model, climt.BucketHydrology):
        state["lwe_thickness_of_soil_moisture_content"].values[:] = settings.SOIL_MOISTURE_MAX
        state["soil_layer_thickness"].values[:] = settings.SOIL_LAYER_THICKNESS
        return
    state["soil_type"].values[:] = settings.SOIL_TYPE
    porosity = climt.SoilProperties()(state)["soil_porosity"].values
    state["soil_liquid_water_content"].values[:] = settings.INITIAL_SOIL_SATURATION * porosity
    state["soil_ice_content"].values[:] = 0.0
    state["soil_temperature"].values[:] = settings.INITIAL_SURFACE_TEMPERATURE


def make_surface(sst, land_ice_levels, land="bucket"):
    """``interval=None`` on all three: every surface is called every step."""
    return CoupledSurface([
        Surface(climt.DataOcean(sst_dataset=sst, compute_fluxes=False), "sea"),
        Surface(make_land(land), "land", fluxes="model"),
        Surface(climt.LandIceSurface(levels=land_ice_levels,
                                     albedo=settings.ALBEDO_VALUES["land_ice"],
                                     implicit_fluxes=True,
                                     minimum_wind_speed=settings.MINIMUM_WIND_SPEED,
                                     albedo_names=CORK_ALBEDOS),
                "land_ice", fluxes="model"),
    ], minimum_wind_speed=settings.MINIMUM_WIND_SPEED)


def check_land_ice_height(state, land_ice):
    """``LandIceSurface``'s maximum height, which its compiled form cannot check."""
    height = np.asarray(state["land_ice_thickness"].values)
    maximum = land_ice._ice._max_height
    if height.size and height.max() > maximum:
        raise ValueError(
            f"land ice of {height.max():g} m exceeds the maximum of {maximum:g} m")


def make_setup(nx=95, ny=48, nz=28, qcl_val=settings.SIMCLOUD_QCL_VAL, start=datetime(2000, 1, 1),
               sst=None, land_mask=None, land_ice_levels=2000, land="bucket",
               soil_levels=settings.SOIL_LEVELS):
    """Set the constants, build the components and the initial state.

    The state is that of ``amip_runs.py``'s ``fresh_state``: isothermal, the
    surface pressure in balance with the (Hoskins-filtered) topography, full
    buckets (or a soil half full, with ``land="second-best"``), the land ice's initial columns, and the surfaces primed (so the
    sea has its first SST).
    """
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX
    from gfs_dynamical_core.topography import hoskins_filter

    set_constants()
    diagnostics, tendencies = make_physics(nx, ny, qcl_val)
    surface = make_surface(SST_PATH if sst is None else sst, land_ice_levels, land)
    land_mask = climt.LandMask() if land_mask is None else land_mask

    soil = {} if land == "bucket" else {"n_soil_interface_levels": soil_levels}
    grid = climt.get_grid(nx=nx, ny=ny, nz=nz, **soil)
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
    set_land(state, surface.surfaces[1].model)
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


def build_amip(nx=95, ny=48, nz=28, dt_minutes=10, backend="jax", qcl_val=settings.SIMCLOUD_QCL_VAL,
               start=datetime(2000, 1, 1), sst=None, land_mask=None, land_ice_levels=2000,
               land="bucket", soil_levels=settings.SOIL_LEVELS):
    """The compiled AMIP model and its initial state.

    ``sst`` is a path or Dataset for ``DataOcean`` (default: climt's Earth
    climatology); ``land_mask`` is a ``LandMask`` (default: climt's Earth
    geography and topography). ``land`` is one of ``LANDS``; ``soil_levels`` is
    the number of layers of the soil of ``"second-best"``. The constants set here are global.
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
                       land_mask=land_mask, land_ice_levels=land_ice_levels, land=land,
                       soil_levels=soil_levels)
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
ZONAL_MEANS = "time_mean_1d_zonal_mean"
MONTHLY_MAPS = "time_mean_monthly"


# ---- the soil of --land second-best ----

class OnLand(Transform):
    """The cells of ``SecondBEST``, NaN elsewhere: a ``GlobalMean`` after it is the mean over land."""
    requires = ("soil_porosity",)       # one of its diagnostics; the coupler leaves 0 on the cells it does not own
    gives_nan = True

    def cell_methods(self):
        return "area: where land"

    def apply(self, field, xp, soil_porosity):
        return xp.where(soil_porosity > 0.0, field, xp.nan)


def _soil_water(xp, soil_liquid_water_content, soil_ice_content, height_on_soil_interface_levels):
    z = height_on_soil_interface_levels
    thickness = xp.abs(z[1] - z[0]) if z.shape[0] > 1 else 0.5      # of a layer, as SecondBEST has it
    return (soil_liquid_water_content + soil_ice_content).sum(axis=0) * thickness


SOIL_WATER = Derived("soil_water_storage", "m", ("lat", "lon"),
                     ("soil_liquid_water_content", "soil_ice_content", "height_on_soil_interface_levels"),
                     _soil_water)
SOIL_FIELDS = ("soil_liquid_water_content", "soil_ice_content", "soil_temperature", SOIL_WATER,
               "evaporation_rate", "runoff_rate", "subsurface_runoff_rate")
LAND_MEANS = "time_mean_1d_land_mean"
LAND_ENDS = "end_of_1d_land_mean"
MONTH_ENDS = "end_of_month"


def make_plan(run_dir, checkpoint_every=timedelta(days=30), resume=None, land="bucket"):
    """Daily global and zonal means, monthly mean maps and checkpoints.

    With ``land="second-best"`` also the soil: daily means over land, and maps. Its water at the end of each day
    and month closes the budget, storage now - storage before = (rain - evaporation - runoff - subsurface runoff)
    times the length of the day or month: over land from day to day, in each column from month to month."""
    daily_mean = Mean(Every(days=1))
    soil, soil_fields = [], ()
    if land == "second-best":
        soil_fields = SOIL_FIELDS
        soil = [
            Output(LAND_MEANS, SCALAR_FIELDS + SOIL_FIELDS, [OnLand(), GlobalMean(), daily_mean]),
            Output(LAND_ENDS, [SOIL_WATER], [OnLand(), GlobalMean(), Sample(Every(days=1))]),
            Output(MONTH_ENDS, [SOIL_WATER], [Sample(Monthly())]),
        ]
    return OutputPlan(run_dir, [
        Output(GLOBAL_MEANS, PROFILE_FIELDS + SCALAR_FIELDS, [GlobalMean(), daily_mean]),
        Output(ZONAL_MEANS, PROFILE_FIELDS + ("latitude",), [ZonalMean(), daily_mean]),
        Output(MONTHLY_MAPS, SCALAR_FIELDS + soil_fields, [Mean(Monthly())]),
        *soil,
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
        # a record from before the choice of land is one of a run with the bucket
        saved = {"land": "bucket", "soil_levels": None, **json.loads(path.read_text())}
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
        qcl_val=settings.SIMCLOUD_QCL_VAL, start=datetime(2000, 1, 1), land_ice_levels=2000,
        report_every=10, sst=None, land="bucket", soil_levels=settings.SOIL_LEVELS):
    """Run to ``start`` + round(365 ``years``) days; return the store's path."""
    days = round(365 * years)
    if days < 1:
        raise ValueError(f"years must give at least one day, got {years}")
    model, state = build_amip(nx=nx, ny=ny, nz=nz, dt_minutes=dt_minutes, backend=backend,
                              qcl_val=qcl_val, start=start, sst=sst,
                              land_ice_levels=land_ice_levels, land=land, soil_levels=soil_levels)
    run_dir = Path(out) / f"amip_nz{nz}"
    _write_attributes(run_dir, dict(
        nx=nx, ny=ny, nz=nz, dt_minutes=float(dt_minutes), qcl_val=float(qcl_val),
        **settings.SIMCLOUD_CRITICAL_HUMIDITY, damped_levels=settings.DAMPED_LEVELS,
        damping_days=settings.DAMPING_DAYS, start=start.isoformat(), land_ice_levels=land_ice_levels,
        sst=str(SST_PATH if sst is None else sst),
        land=land, soil_levels=None if land == "bucket" else soil_levels), resume)
    plan = make_plan(run_dir, resume="latest" if resume else None, land=land)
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
    parser.add_argument("--qcl-val", type=float, default=settings.SIMCLOUD_QCL_VAL)
    parser.add_argument("--land-ice-levels", type=int, default=2000)
    parser.add_argument("--land", default="bucket", choices=LANDS)
    parser.add_argument("--soil-levels", type=int, default=settings.SOIL_LEVELS,
                        help="layers of the soil over 2 m, with --land second-best")
    parser.add_argument("--report-every", type=int, default=10)
    return run(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
