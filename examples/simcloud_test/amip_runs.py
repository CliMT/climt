import os

# Thread counts, default 8 (override by setting them before launching). They are
# read when numpy/MKL, climt's OpenMP RRTMG and numba load, so they must be set
# before any of those are imported.
for _key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "8")
os.environ.setdefault("NUMBA_NUM_THREADS", os.environ["OMP_NUM_THREADS"])  

import argparse
import json
import sys
import collections
import datetime
import time as walltime
from datetime import timedelta

import netCDF4
import numpy as np
import xarray as xr
import climt

from sympl import (TimeDifferencingWrapper,
                   UpdateFrequencyWrapper,
                   DataArray,
                   set_constant,
                   get_constant,
                   get_tracer_names,
                   register_tracer,
                   TendencyComponent)

from climt import (RRTMGShortwave,
                   RRTMGLongwave,
                   EmanuelConvection,
                   LandMask,
                   DataOcean,
                   CodronOcean,
                   CoupledSurface,
                   Surface,
                   MonthlyClimatology,
                   BucketHydrology,
                   Instellation,
                   StableBoundaryLayer,
                   GridScaleCondensation,
                   HuangCondensation,
                   SimCloud,
                   SundqvistCondensation,
                   GrundnerCloudCover,
                   InCloudWaterPath,
                   LagrangianPressureTendency,
                   LandIceSurface,
                   DiagnosticAsTendency,
                   Frierson06LongwaveOpticalDepth,
                   GrayLongwaveRadiation,
                   SurfaceLayerDiagnostics,
                   get_grid,
                   get_default_state)

from climt._components.land_ice.surface import RRTMG_ALBEDOS
from climt._core.initialization import default_values
from gfs_dynamical_core import GFSDynamicalCore
from gfs_dynamical_core.topography import hoskins_filter

# The values the JAX driver (examples/amip/run.py) shares with this one. examples/
# is appended, so an installed climt is not shadowed by the checkout's.
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from amip.initial_state import set_balanced_pressure, set_gases, set_surface_albedo  # noqa: E402
from amip import physics as cork_physics  # noqa: E402
from amip.settings import (ALBEDO_VALUES, CONVECTION_MIN_LAYER, DAMPED_LEVELS,  # noqa: E402
                           DAMPING_DAYS,
                           GAS_MOLE_FRACTIONS, GAS_SOURCES, HOSKINS_FACTOR_AT_TRUNCATION,
                           INITIAL_SPECIFIC_HUMIDITY, INITIAL_SURFACE_TEMPERATURE,
                           MINIMUM_WIND_SPEED, RADIATION_TIME_STEP, REFERENCE_SURFACE_PRESSURE,
                           SIMCLOUD_CRITICAL_HUMIDITY, SIMCLOUD_QCL_VAL,
                           SOIL_LAYER_THICKNESS, SOIL_MOISTURE_MAX, SOLAR_CONSTANT)


# ---- output paths -------------------------------------------------------------

def set_output_directory(out_dir):
    global OUT_DIR, SNAPSHOT_PATH, GEOGRAPHY_PATH, CHECKPOINT_PATH, LATEST_PATH, DAILY_PATH, MONTHLY_PATH, CRASH_PATH
    OUT_DIR = out_dir
    SNAPSHOT_PATH = os.path.join(out_dir, 'snapshots.nc')
    GEOGRAPHY_PATH = os.path.join(out_dir, 'amip_geography.nc')
    CHECKPOINT_PATH = os.path.join(out_dir, 'checkpoints.nc')
    LATEST_PATH = os.path.join(out_dir, 'latest_state.nc')   # end of the last completed day, overwritten daily
    DAILY_PATH = os.path.join(out_dir, 'daily_means.nc')
    CRASH_PATH = os.path.join(out_dir, 'crash_dump.nc')
    MONTHLY_PATH = os.path.join(out_dir, 'monthly_means.nc')
    global DAILY_BOX_PATH
    DAILY_BOX_PATH = os.path.join(out_dir, 'daily_box.nc')


set_output_directory(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'amip_run_output'))
SST_PATH = os.path.join(os.path.dirname(climt.__file__), '_data', 'data_ocean',
                        'earth_sst_climatology_1deg.nc')


# ---- settings -----------------------------------------------------------------

MODEL_TIME_STEP = timedelta(minutes=10)
TIME_UNITS = 'days since 2000-01-01 00:00:00'
STEPS_PER_DAY = int(86400 / MODEL_TIME_STEP.total_seconds())
OCEAN_COUPLING_INTERVAL = timedelta(hours=1)    # the two-layer oceans; every other surface steps every MODEL_TIME_STEP
CHECKPOINT_MONTHS = (1, 7)                  # full state saved at the start of these months
GRAVITY = 9.80665                           # m s^-2
GAS_CONSTANT_OF_DRY_AIR = 287.04            # J kg^-1 K^-1, for the height diagnostics
VIRTUAL_TEMPERATURE_FACTOR = 0.608          # Tv = T (1 + 0.608 q)
SEA_LEVEL_LAPSE_RATE = 0.0065               # K m^-1, for sea_level_pressure

# ---- the frozen atmosphere (spec section 4.1) -----------------------------------
# Every Earth run of the ocean ladder uses these; only --ocean differs between them.

# Their values are in examples/amip/settings.py, which the JAX driver reads too. --qcl-val and
# --linear-* replace SIMCLOUD_QCL_VAL and entries of SIMCLOUD_CRITICAL_HUMIDITY for one run.
CRITICAL_HUMIDITY = ('linear_a_surf', 'linear_a_top', 'linear_power')
FROZEN_CRITICAL_HUMIDITY = dict(SIMCLOUD_CRITICAL_HUMIDITY)

# --radiation cork is the JAX AMIP (examples/amip/run.py) with the Fortran dynamics: its physics,
# and by default its grid (nx, ny) and its topography filter. --radiation socrates is the same
# with SOCRATES radiation in place of CORK's (examples/amip/physics.py).
JAX_PHYSICS = cork_physics.RADIATIONS
CORK_GRID = (95, 48)

# daily_means.nc, ocean runs only (those present in the state), with surface_net_downward_heat_flux
OCEAN_DAILY_FIELDS = (
    'deep_ocean_temperature', 'ocean_mixed_layer_heat_convergence',
    'ocean_freezing_floor_heat_flux', 'ocean_heat_convergence_from_ekman',
    'ocean_heat_convergence_from_gent_mcwilliams', 'ocean_heat_convergence_from_diffusion',
)

# Dropped from a loaded state: the one-surface coupling saved the ocean's mean forcing, which
# nothing reads or updates now, so it would go unchanged into every checkpoint.
STALE_FIELDS = ('surface_net_downward_heat_flux',)

GREY_ALBEDO_VALUES = {'sea': 0.31, 'land': 0.31, 'land_ice': 0.60}

SMOOTHING_PASSES = 2        # --topography smoothed: 1-2-1 filter passes in lon and in lat
SANITY_BOUNDS = (150.0, 400.0)   # K; the run stops if any temperature leaves this range

# crash_dump.nc: the last CRASH_STEPS steps (3 h) of these fields, written if the run fails
CRASH_STEPS = 18
CRASH_FIELDS = [
    'air_temperature', 'specific_humidity', 'eastward_wind', 'northward_wind', 'air_pressure',
    'lagrangian_tendency_of_air_pressure', 'cloud_area_fraction_in_atmosphere_layer',
    'air_temperature_tendency_from_convection', 'air_temperature_tendency_from_longwave',
    'air_temperature_tendency_from_shortwave', 'surface_temperature', 'surface_air_pressure',
    'convective_precipitation_rate', 'precipitation_amount', 'surface_upward_latent_heat_flux',
    'surface_upward_sensible_heat_flux', 'lwe_thickness_of_soil_moisture_content',
    'cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio',
]

# snapshots.nc: instantaneous fields every --snapshot-hours (those present in the state)
SNAPSHOT_FIELDS = [
    'air_temperature', 'eastward_wind', 'northward_wind', 'specific_humidity', 'air_pressure',
    'lagrangian_tendency_of_air_pressure', 'air_temperature_tendency_from_longwave',
    'air_temperature_tendency_from_shortwave', 'air_temperature_tendency_from_convection',
    'cloud_area_fraction_in_atmosphere_layer', 'mass_content_of_cloud_liquid_water_in_atmosphere_layer',
    'mass_content_of_cloud_ice_in_atmosphere_layer',
    'cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio',
    'surface_air_pressure', 'surface_temperature', 'surface_downward_eastward_stress', 'surface_downward_northward_stress',
    'convective_precipitation_rate', 'stratiform_precipitation_rate',
    'surface_upward_latent_heat_flux', 'surface_upward_sensible_heat_flux',
]

# monthly_means.nc: 3D fields (those present in the state; grey runs have no clouds or shortwave heating)
MONTHLY_FIELDS = [
    'air_temperature', 'specific_humidity', 'eastward_wind', 'northward_wind', 'air_pressure',
    'lagrangian_tendency_of_air_pressure', 'cloud_area_fraction_in_atmosphere_layer',
    'mass_content_of_cloud_liquid_water_in_atmosphere_layer',
    'mass_content_of_cloud_ice_in_atmosphere_layer',
    'cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio',
    'air_temperature_tendency_from_shortwave', 'air_temperature_tendency_from_longwave',
    'air_temperature_tendency_from_convection',
]

# defining cloud bands based on ISCCP/GOCCP definitions: (top, bottom) of each band, in hPa
CLOUD_BANDS = {'low': (680.0, 2000.0), 'mid': (440.0, 680.0), 'high': (0.0, 440.0), 'total': (0.0, 2000.0)}


# ---- diagnostics written to daily_means.nc and monthly_means.nc ---------------

def max_random_overlap(cf):
    """Total cloud cover from layer cloud fractions cf (nlev, ...) ordered top -> bottom.

    `clear` is the fraction of the column that is cloud-free from the top down to
    level k. Each level multiplies it by the chance that a point clear at the
    level above is still clear here: adjacent cloudy levels overlap maximally,
    clouds separated by a clear level overlap randomly (Geleyn & Hollingsworth 1979).
    """
    clear = 1.0 - cf[0]
    for k in range(1, cf.shape[0]):
        clear_in_both = 1.0 - np.maximum(cf[k], cf[k - 1])
        clear_above = 1.0 - np.minimum(cf[k - 1], 1.0 - 1e-9)   # avoids 0/0 under a fully cloudy level
        clear = clear * clear_in_both / clear_above
    return 1.0 - clear


def cloud_amounts(state):
    """Low/mid/high/total cloud cover in the GOCCP pressure bands, max-random overlap."""
    # Flip to top -> bottom, the order max_random_overlap expects.
    cf = np.asarray(state['cloud_area_fraction_in_atmosphere_layer'].values, dtype=np.float64)[::-1]
    p = state['air_pressure'].to_units('hPa').values[::-1]

    amounts = {}
    for band, (p_top, p_bottom) in CLOUD_BANDS.items():
        in_band = (p >= p_top) & (p < p_bottom)
        cf_band = np.where(in_band, cf, 0.0)      # cloud outside the band doesn't count
        amounts[f'cloud_amount_{band}'] = (max_random_overlap(cf_band), 'dimensionless')
    return amounts


def on_pressure_level(field, p, target):
    """Interpolate field (nlev, ...) to pressure `target`, linear in log p.

    Level 0 is the lowest. NaN where the target is outside the column, e.g.
    850 hPa under the Tibetan Plateau.
    """
    first_above = np.argmax(p < target, axis=0)          # first level with lower pressure than the target
    inside = (p[0] >= target) & (p[-1] < target)          # target lies between the bottom and top levels
    first_above = np.clip(first_above, 1, None)           # keeps the pair below distinct in invalid columns too

    upper = first_above[None]
    lower = upper - 1
    f_lower = np.take_along_axis(field, lower, axis=0)[0]
    f_upper = np.take_along_axis(field, upper, axis=0)[0]
    p_lower = np.take_along_axis(p, lower, axis=0)[0]
    p_upper = np.take_along_axis(p, upper, axis=0)[0]

    weight = np.log(p_lower / target) / np.log(p_lower / p_upper)   # 0 at the lower level, 1 at the upper
    return np.where(inside, f_lower + weight * (f_upper - f_lower), np.nan)


def wind_fields(state):
    """Daily wind diagnostics: lowest level, 850/250 hPa winds, 500 hPa omega, surface stress."""
    u = state['eastward_wind'].to_units('m s^-1').values
    v = state['northward_wind'].to_units('m s^-1').values
    p = state['air_pressure'].to_units('Pa').values
    omega = state['lagrangian_tendency_of_air_pressure'].to_units('Pa s^-1').values
    u_850 = on_pressure_level(u, p, 85000.0)
    v_850 = on_pressure_level(v, p, 85000.0)
    out = {
        'u_lowest_level': (u[0], 'm s-1'),
        'v_lowest_level': (v[0], 'm s-1'),
        'wind_speed_lowest_level': (np.hypot(u[0], v[0]), 'm s-1'),
        'u_850hPa': (u_850, 'm s-1'),
        'v_850hPa': (v_850, 'm s-1'),
        'u_250hPa': (on_pressure_level(u, p, 25000.0), 'm s-1'),
        'v_250hPa': (on_pressure_level(v, p, 25000.0), 'm s-1'),
        'omega_500hPa': (on_pressure_level(omega, p, 50000.0), 'Pa s-1'),
    }
    # the same winds under their CF-style names, for the ocean-ladder analyses
    out['eastward_wind_lowest_level'] = (u[0].copy(), 'm s-1')
    out['northward_wind_lowest_level'] = (v[0].copy(), 'm s-1')
    out['eastward_wind_850hPa'] = (u_850.copy(), 'm s-1')
    out['northward_wind_850hPa'] = (v_850.copy(), 'm s-1')
    for name in ('surface_downward_eastward_stress', 'surface_downward_northward_stress'):
        if name in state:
            out[name] = (state[name].to_units('Pa').values, 'Pa')
    return out


def height_fields(state, surface_geopotential):
    """Sea-level pressure and 500 hPa geopotential height.

    `surface_geopotential` (lat, lon) must be the dycore's own topography
    (dycore_surface_geopotential), which the surface pressure is in balance
    with; the state's unfiltered one puts z500 off by its Gibbs ripples.
    Geopotential on the mid levels by the hypsometric equation, upward from
    that surface geopotential: across each layer d(phi) = R Tv d(ln p), with
    Tv = T (1 + 0.608 q) the layer's virtual temperature, from the interface
    below to the mid level and on to the interface above. The 500 hPa height
    is that geopotential, linear in log p, divided by g.

    Sea-level pressure reduces the lowest-level pressure p1, at height
    z1 = phi1 / g, to z = 0 hypsometrically through a layer whose virtual
    temperature rises downward from the lowest level's Tv1 at
    SEA_LEVEL_LAPSE_RATE (6.5 K/km): p_sl = p1 (1 + 6.5 K/km z1 / Tv1)^(g / (R 6.5 K/km)).
    """
    t = state['air_temperature'].to_units('K').values
    q = state['specific_humidity'].to_units('kg/kg').values
    p = state['air_pressure'].to_units('Pa').values
    p_int = state['air_pressure_on_interface_levels'].to_units('Pa').values
    phi_surface = surface_geopotential
    r = GAS_CONSTANT_OF_DRY_AIR
    tv = t * (1.0 + VIRTUAL_TEMPERATURE_FACTOR * q)

    phi_below = phi_surface
    phi = np.empty_like(tv)
    for k in range(tv.shape[0]):
        phi[k] = phi_below + r * tv[k] * np.log(p_int[k] / p[k])
        phi_below = phi_below + r * tv[k] * np.log(p_int[k] / p_int[k + 1])

    gamma = SEA_LEVEL_LAPSE_RATE
    z1 = phi[0] / GRAVITY
    sea_level_pressure = p[0] * (1.0 + gamma * z1 / tv[0]) ** (GRAVITY / (r * gamma))
    return {
        'sea_level_pressure': (sea_level_pressure, 'Pa'),
        'geopotential_height_500hPa': (on_pressure_level(phi, p, 50000.0) / GRAVITY, 'm'),
    }


def dycore_surface_geopotential(dycore, state, nx):
    """The surface geopotential the GFS dycore integrates with: the state's,
    passed through the dycore's own Hoskins topography filter at its
    truncation T = nx/3 - 2 (the same call its step makes)."""
    phi = state['surface_geopotential'].to_units('m^2 s^-2').values
    return np.array(dycore._topography_filter(phi, int(nx / 3 - 2)), dtype=np.float64)


def grid_mean_condensate(in_cloud_path, cloud_fraction, mixing_ratio, layer_mass):
    """Grid-mean condensate of each layer, kg m^-2.

    The state's `mass_content_of_cloud_*` is the in-cloud path RRTMG takes: the mass per
    area of cloud. SimCloud diagnoses it together with the cover, so the grid mean is their
    product. Sundqvist carries the grid-mean `mixing_ratio` itself (None for SimCloud). Use
    that: its in-cloud path is divided by the cover of an earlier step, and where a cloud
    has almost no cover it is tens of kg m^-2.
    """
    if mixing_ratio is None:
        return in_cloud_path * cloud_fraction
    return mixing_ratio * layer_mass


def daily_fields(state, surface_geopotential, extra_fields=()):
    """2D fields for daily_means.nc: {name: (array, units)}.

    Flux index 0 is the surface, -1 the top of the atmosphere. Clear-sky fluxes
    and cloud fields are only written when the run has them (RRTMG and SOCRATES; CORK has clouds only).
    `extra_fields` are surface fields copied from the state when present
    (OCEAN_DAILY_FIELDS in ocean runs); ocean runs also get the net surface heat
    flux. The turbulent fluxes in the state are the ones the surfaces were stepped
    with over this step, so its daily mean is what the surfaces took up that day.
    """
    def get(name, units):
        return state[name].to_units(units).values   # converting to amenable units, whenever required

    p_int = get('air_pressure_on_interface_levels', 'Pa')
    layer_mass = (p_int[:-1] - p_int[1:]) / GRAVITY     # kg m^-2
    sw_dn = get('downwelling_shortwave_flux_in_air', 'W m^-2')
    sw_up = get('upwelling_shortwave_flux_in_air', 'W m^-2')
    lw_dn = get('downwelling_longwave_flux_in_air', 'W m^-2')
    lw_up = get('upwelling_longwave_flux_in_air', 'W m^-2')
    convective_rain = get('convective_precipitation_rate', 'mm day^-1')
    stratiform_rain = get('stratiform_precipitation_rate', 'mm day^-1')

    fields = {
        'surface_temperature': (get('surface_temperature', 'K'), 'K'),
        'surface_air_pressure': (get('surface_air_pressure', 'Pa'), 'Pa'),
        'precipitation': (convective_rain + stratiform_rain, 'mm day-1'),
        'convective_precipitation': (convective_rain, 'mm day-1'),
        'latent_heat_flux': (get('surface_upward_latent_heat_flux', 'W m^-2'), 'W m-2'),
        'sensible_heat_flux': (get('surface_upward_sensible_heat_flux', 'W m^-2'), 'W m-2'),
        'soil_moisture': (get('lwe_thickness_of_soil_moisture_content', 'm'), 'm'),
        'toa_sw_down': (sw_dn[-1], 'W m-2'),
        'toa_sw_up': (sw_up[-1], 'W m-2'),
        'toa_lw_up': (lw_up[-1], 'W m-2'),
        'surface_sw_down': (sw_dn[0], 'W m-2'),
        'surface_sw_up': (sw_up[0], 'W m-2'),
        'surface_lw_down': (lw_dn[0], 'W m-2'),
        'surface_lw_up': (lw_up[0], 'W m-2'),
        'water_vapour_path': ((get('specific_humidity', 'kg/kg') * layer_mass).sum(axis=0), 'kg m-2'),
        'land_ice_ground_heat_flux': (get('land_ice_ground_heat_flux', 'W m^-2'), 'W m-2'),
    }

    if 'upwelling_shortwave_flux_in_air_assuming_clear_sky' in state:      # RRTMG, SOCRATES; CORK has none
        fields['toa_sw_up_clear'] = (get('upwelling_shortwave_flux_in_air_assuming_clear_sky', 'W m^-2')[-1], 'W m-2')
        fields['toa_lw_up_clear'] = (get('upwelling_longwave_flux_in_air_assuming_clear_sky', 'W m^-2')[-1], 'W m-2')

    if 'cloud_area_fraction_in_atmosphere_layer' in state:                 # SimCloud
        cloud_fraction = state['cloud_area_fraction_in_atmosphere_layer'].values
        carried = 'cloud_liquid_water_mixing_ratio' in state               # Sundqvist's tracers
        for name, condensate in (('liquid_water_path', 'liquid_water'), ('ice_water_path', 'ice')):
            grid_mean = grid_mean_condensate(
                get(f'mass_content_of_cloud_{condensate}_in_atmosphere_layer', 'kg m^-2'), cloud_fraction,
                get(f'cloud_{condensate}_mixing_ratio', 'kg/kg') if carried else None, layer_mass)
            fields[name] = (grid_mean.sum(axis=0), 'kg m-2')
        fields['cloud_cover_max_overlap'] = (cloud_fraction.max(axis=0), 'dimensionless')
        fields.update(cloud_amounts(state))

    fields.update(wind_fields(state))
    fields.update(height_fields(state, surface_geopotential))
    if extra_fields:
        def flux(name):
            return fields[name][0]
        net = (flux('surface_sw_down') - flux('surface_sw_up') + flux('surface_lw_down') - flux('surface_lw_up')
               - flux('sensible_heat_flux') - flux('latent_heat_flux'))
        fields['surface_net_downward_heat_flux'] = (net, 'W m-2')
    for name in extra_fields:
        if name in state:
            units = state[name].attrs.get('units', '')
            fields[name] = (np.asarray(state[name].values, dtype=np.float64), units)
    return fields


# daily_box.nc (--daily-box): daily means over a lat-lon box, on the lowest --box-levels model levels.
# Enough for a regional DSE budget offline: DSE = cp T + g z, with z from the hypsometric equation
# (T, q, p, surface pressure and the dycore's surface geopotential in amip_geography.nc), the
# advection terms from u, v, omega, and the physics tendencies of temperature that the state holds.
BOX_LEVEL_FIELDS = [('air_temperature', 'K'), ('specific_humidity', 'kg kg^-1'),
                    ('eastward_wind', 'm s^-1'), ('northward_wind', 'm s^-1'),
                    ('lagrangian_tendency_of_air_pressure', 'Pa s^-1'), ('air_pressure', 'Pa'),
                    ('air_temperature_tendency_from_longwave', 'K day^-1'),
                    ('air_temperature_tendency_from_shortwave', 'K day^-1'),
                    ('air_temperature_tendency_from_convection', 'K day^-1')]
BOX_SURFACE_FIELDS = [('surface_temperature', 'K'), ('surface_air_pressure', 'Pa'),
                      ('surface_upward_sensible_heat_flux', 'W m^-2'),
                      ('surface_upward_latent_heat_flux', 'W m^-2'),
                      ('lwe_thickness_of_soil_moisture_content', 'm')]


class DailyBox:
    """Fields function for a PeriodMeans writing daily_box.nc: the box's cells, lowest `levels` levels.

    Also the 2 m temperature and humidity of SurfaceLayerDiagnostics (computed here, on the box only,
    so the model itself is unchanged) and the downward surface shortwave and longwave."""

    def __init__(self, state, lat_range, lon_range, levels):
        lat = state['latitude'].values
        lon = np.mod(state['longitude'].values, 360.0)
        rows = np.nonzero((lat[:, 0] >= lat_range[0]) & (lat[:, 0] <= lat_range[1]))[0]
        cols = np.nonzero((lon[0] >= lon_range[0] % 360) & (lon[0] <= lon_range[1] % 360))[0]
        if len(rows) == 0 or len(cols) == 0:
            raise SystemExit(f"--daily-box {lat_range} {lon_range} contains no grid cells")
        self.box = (slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1))
        self.levels = levels
        self.near_surface = SurfaceLayerDiagnostics()
        print(f"daily box: lat {lat[rows[-1], 0]:.1f}..{lat[rows[0], 0]:.1f}, "
              f"lon {lon[0, cols[0]]:.2f}..{lon[0, cols[-1]]:.2f} ({len(rows)}x{len(cols)} cells, "
              f"{levels} levels) -> {DAILY_BOX_PATH}", flush=True)

    def coordinates(self, state):
        """Latitude and longitude of the box, for the file."""
        return {'box_latitude': (state['latitude'].values[self.box], 'degrees_north'),
                'box_longitude': (state['longitude'].values[self.box], 'degrees_east')}

    def __call__(self, state):
        out = {}
        level_dims = state['air_temperature'].dims
        for name, units in BOX_LEVEL_FIELDS:
            if name in state:
                # the convection tendency comes as (lat, lon, mid_levels); slice every field as (mid_levels, lat, lon)
                values = state[name].transpose(*level_dims).to_units(units).values
                out[name] = (values[(slice(0, self.levels),) + self.box], units)
        for name, units in BOX_SURFACE_FIELDS:
            if name in state:
                out[name] = (state[name].to_units(units).values[self.box], units)
        out['surface_sw_down'] = (state['downwelling_shortwave_flux_in_air'].to_units('W m^-2').values[0][self.box], 'W m-2')
        out['surface_lw_down'] = (state['downwelling_longwave_flux_in_air'].to_units('W m^-2').values[0][self.box], 'W m-2')
        near = self.near_surface(state)
        out['air_temperature_at_2m'] = (near['air_temperature_at_2m'].to_units('K').values[self.box], 'K')
        out['specific_humidity_at_2m'] = (near['specific_humidity_at_2m'].to_units('kg kg^-1').values[self.box], 'kg kg-1')
        return out


def eddy_products(state):
    """Products whose monthly means give eddy fluxes after the run, e.g. the
    transient u'v' = mean(uv) - mean(u) mean(v)."""
    u = state['eastward_wind'].to_units('m s^-1').values
    v = state['northward_wind'].to_units('m s^-1').values
    T = state['air_temperature'].to_units('K').values
    q = state['specific_humidity'].to_units('kg/kg').values
    return {
        'u_times_v': (u * v, 'm2 s-2'),          # momentum flux
        'v_times_T': (v * T, 'K m s-1'),          # meridional heat flux
        'u_times_u': (u * u, 'm2 s-2'),           # with v_times_v: eddy kinetic energy
        'v_times_v': (v * v, 'm2 s-2'),
        'v_times_q': (v * q, 'm s-1'),            # meridional moisture flux
    }


def monthly_fields(state):
    """3D fields for monthly_means.nc: MONTHLY_FIELDS present in the state, plus the eddy products."""
    fields = {}
    level_dims = state['air_temperature'].dims
    for name in MONTHLY_FIELDS:
        if name in state:
            # some components give (lat, lon, mid_levels), e.g. the convection
            # tendency; the file stores every field as (mid_levels, lat, lon)
            values = state[name].transpose(*level_dims).values
            fields[name] = (values, state[name].attrs.get('units', ''))
    fields.update(eddy_products(state))
    return fields


# ---- netCDF helpers shared by PeriodMeans and Snapshots -----------------------

def open_time_series(path, time_units):
    """Open a netCDF file with an unlimited 'time' axis, creating it if needed."""
    if os.path.isfile(path):
        return netCDF4.Dataset(path, 'a')
    nc = netCDF4.Dataset(path, 'w')
    nc.createDimension('time', None)
    nc.createVariable('time', 'f8', ('time',)).units = time_units
    return nc


def time_index(nc, t):
    """Index of time value t in nc['time'], or the next free index if t isn't there yet."""
    times = nc['time'][:]
    matches = np.nonzero(np.isclose(times, t))[0]
    return int(matches[0]) if len(matches) else len(times)


def create_variable(nc, name, dims, shape, units):
    """Compressed float32 variable on ('time',) + dims, creating any missing dimensions."""
    for dim, size in zip(dims, shape):
        if dim not in nc.dimensions:
            nc.createDimension(dim, size)
    var = nc.createVariable(name, 'f4', ('time',) + tuple(dims), zlib=True, complevel=4,
                            fill_value=np.float32(np.nan))
    var.units = units


class PeriodMeans:
    """Running mean of some fields over a period (a day or a month).

    add(state) is called every step; when a period ends, its mean is written to
    `path`. flush() can also be called early (the run loop does this daily for
    the monthly file), and the next flush then extends that partial entry.
    """

    def __init__(self, path, fields_fn, period_fn, dims):
        self.path = path
        self.fields_fn = fields_fn    # state -> {name: (array, units)}
        self.period_fn = period_fn    # time  -> start of its day/month
        self.dims = dims              # dimension names of every field in this file
        self._reset()

    def _reset(self):
        self.sums = {}                # name -> (float64 sum, units)
        self.n_steps = 0
        self.period = None
        self.start = None             # model time where this accumulation began

    def add(self, state):
        dt = MODEL_TIME_STEP
        step_end = state['time']
        if self.n_steps == 0:
            self.start = step_end - dt
        self.period = self.period_fn(step_end - dt / 2)   # by the step's midpoint

        for name, (values, units) in self.fields_fn(state).items():
            if name in self.sums:
                self.sums[name][0][...] += values
            else:
                self.sums[name] = (values.astype(np.float64), units)
        self.n_steps += 1

        next_step_period = self.period_fn(step_end + dt / 2)
        if next_step_period != self.period:
            self.flush()

    def flush(self):
        if self.n_steps == 0:
            return
        with open_time_series(self.path, TIME_UNITS) as nc:
            if 'n_steps' not in nc.variables:
                nc.createVariable('n_steps', 'i4', ('time',))
            i, n_existing = self._entry_to_extend(nc)
            for name, (total, units) in self.sums.items():
                n_prev = n_existing
                if name not in nc.variables:     # new file, or a field added since the file was started
                    dims = self.dims(total.ndim) if callable(self.dims) else self.dims
                    create_variable(nc, name, dims, total.shape, units)
                    n_prev = 0
                if n_prev:
                    total = total + nc[name][i].astype(np.float64) * n_prev
                nc[name][i] = total / (self.n_steps + n_prev)
            nc['time'][i] = netCDF4.date2num(self.period, TIME_UNITS)
            nc['n_steps'][i] = self.n_steps + n_existing
        self._reset()

    def _entry_to_extend(self, nc):
        """Index to write at, and how many steps already stored there to merge with.

        - No entry for this period yet: append, merge nothing.
        - An entry that ends exactly where this accumulation starts (a partial
          month flushed earlier, or a restart from latest_state.nc): extend it.
        - Any other entry (e.g. a rerun from an older checkpoint): overwrite it.
        """
        i = time_index(nc, netCDF4.date2num(self.period, TIME_UNITS))
        if i == len(nc['time']):
            return i, 0
        n_stored = int(nc['n_steps'][i])
        stored_end = self.period + n_stored * MODEL_TIME_STEP
        return i, (n_stored if stored_end == self.start else 0)


class Snapshots:
    """Instantaneous SNAPSHOT_FIELDS every `every_hours`, in one file.

    The schedule counts from 2000-01-01, so restarts keep it; a snapshot at a
    time already in the file replaces it. Every 18 h cycles through
    00/18/12/06 UTC, so no time of day is favoured.
    """
    TIME_UNITS = 'hours since 2000-01-01 00:00:00'

    def __init__(self, path, every_hours):
        self.path = path
        self.every_hours = every_hours

    def due(self, time):
        hours_since_start = (time - datetime.datetime(2000, 1, 1)).total_seconds() / 3600.0
        return hours_since_start % self.every_hours == 0

    def write(self, state):
        with open_time_series(self.path, self.TIME_UNITS) as nc:
            t = netCDF4.date2num(state['time'], self.TIME_UNITS)
            i = time_index(nc, t)
            nc['time'][i] = t
            for name in SNAPSHOT_FIELDS:
                if name not in state:
                    continue
                field = state[name]
                if name not in nc.variables:
                    create_variable(nc, name, field.dims, field.shape, field.attrs.get('units', ''))
                nc[name][i] = field.values.astype(np.float32)


class CrashRecorder:
    """Keeps the last CRASH_STEPS steps of CRASH_FIELDS and writes them to
    crash_dump.nc if the run fails, to see what blew up first."""

    def __init__(self):
        self.recent_steps = collections.deque(maxlen=CRASH_STEPS)   # oldest steps drop off automatically

    def add(self, state, step):
        fields = {name: state[name].values.astype(np.float32) for name in CRASH_FIELDS if name in state}
        self.recent_steps.append((step, str(state['time']), fields))

    def dump(self, state, error):
        if not self.recent_steps:
            return
        steps = [step for step, _, _ in self.recent_steps]
        times = [time for _, time, _ in self.recent_steps]
        data = {}
        for name in self.recent_steps[0][2]:
            stacked = np.stack([fields[name] for _, _, fields in self.recent_steps])
            data[name] = (('step',) + tuple(state[name].dims), stacked)
        ds = xr.Dataset(data, coords={'step': steps, 'time': ('step', times)}, attrs={'error': str(error)})
        ds.to_netcdf(CRASH_PATH)
        print(f"wrote the last {len(steps)} steps to {CRASH_PATH}", flush=True)


# ---- saving and loading the full model state ----------------------------------

def save_checkpoint(state, day, path):
    """Append the full model state to `path` as one more 'checkpoint' entry (all entries are kept)."""
    new_file = not os.path.isfile(path)
    with netCDF4.Dataset(path, 'w' if new_file else 'a') as nc:
        if new_file:
            nc.createDimension('checkpoint', None)
            nc.createVariable('checkpoint', 'i8', ('checkpoint',))      # model day
            nc.createVariable('restart_time', str, ('checkpoint',))
        n = len(nc.dimensions['checkpoint'])
        nc['checkpoint'][n] = day
        nc['restart_time'][n] = str(state['time'])
        for name, field in state.items():
            if not isinstance(field, DataArray):      # skips 'time', saved as restart_time
                continue
            values = field.values
            is_text = values.dtype.kind in 'SU'       # e.g. area_type: 'sea', 'land', 'land_ice'
            if is_text:
                values = values.astype(str).astype(object)
            if new_file:
                for dim, size in zip(field.dims, values.shape):
                    if dim not in nc.dimensions:
                        nc.createDimension(dim, size)
                var = nc.createVariable(name, str if is_text else values.dtype, ('checkpoint',) + tuple(field.dims))
                var.setncatts({k: v for k, v in field.attrs.items() if isinstance(v, (str, int, float))})
            nc[name][n] = values


def save_latest(state, day):
    """Overwrite latest_state.nc. Written to a temporary file first, so a crash mid-write can't corrupt it."""
    tmp = LATEST_PATH + '.tmp'
    if os.path.isfile(tmp):
        os.remove(tmp)
    save_checkpoint(state, day, tmp)
    os.replace(tmp, LATEST_PATH)


def newest_saved_state():
    """Whichever of latest_state.nc and the last entry of checkpoints.nc is further along, or None."""
    best_path, best_day = None, -1
    for path in (LATEST_PATH, CHECKPOINT_PATH):
        if not os.path.isfile(path):
            continue
        with netCDF4.Dataset(path) as nc:
            day = int(nc['checkpoint'][-1])
        if day > best_day:
            best_path, best_day = path, day
    return best_path


def load_checkpoint(path):
    """The last state saved in `path`, and its model day, without STALE_FIELDS."""
    with xr.open_dataset(path, decode_timedelta=False) as ds:
        last = ds.isel(checkpoint=-1).load()
    state = {name: DataArray(da.values, dims=da.dims, attrs=da.attrs)
             for name, da in last.data_vars.items() if name != 'restart_time' and name not in STALE_FIELDS}
    state['time'] = datetime.datetime.fromisoformat(str(last['restart_time'].values))
    return state, int(last['checkpoint'].values)


# ---- components ---------------------------------------------------------------
# The dycore only takes TendencyComponents, so the diagnostic-only components
# below are TendencyComponents that return no tendencies.

class TransparentShortwave(TendencyComponent):
    """Grey runs: sunlight S0 cos(zenith) reaches the surface unchanged (zero at
    night), and the surface reflects a fixed albedo straight back to space."""
    input_properties = {
        'solar_zenith_angle': {'dims': ['*'], 'units': 'radians'},
        'area_type': {'dims': ['*'], 'units': 'dimensionless'},
        'air_pressure_on_interface_levels': {'dims': ['interface_levels', '*'], 'units': 'Pa'},  # for its shape
    }
    diagnostic_properties = {
        'downwelling_shortwave_flux_in_air': {'dims': ['interface_levels', '*'], 'units': 'W m^-2'},
        'upwelling_shortwave_flux_in_air': {'dims': ['interface_levels', '*'], 'units': 'W m^-2'},
    }
    tendency_properties = {}

    def __init__(self, albedo_values, **kwargs):
        self._s0 = float(get_constant('stellar_irradiance', 'W/m^2'))
        self._albedo_values = albedo_values
        self._albedo = None
        super().__init__(**kwargs)

    def array_call(self, state):
        if self._albedo is None:      # area_type is static, so look the albedos up once
            area = np.asarray(state['area_type']).astype(str)
            self._albedo = np.vectorize(self._albedo_values.get)(area)
        down = self._s0 * np.maximum(np.cos(state['solar_zenith_angle']), 0.0)
        shape = state['air_pressure_on_interface_levels'].shape    # same flux at every level
        return {}, {
            'downwelling_shortwave_flux_in_air': np.broadcast_to(down, shape).copy(),
            'upwelling_shortwave_flux_in_air': np.broadcast_to(self._albedo * down, shape).copy(),
        }


class OpticalDepth(TendencyComponent):
    """climt's Frierson06LongwaveOpticalDepth (tau 6 at the equator, 1.5 at the poles)."""
    input_properties = Frierson06LongwaveOpticalDepth.input_properties
    diagnostic_properties = Frierson06LongwaveOpticalDepth.diagnostic_properties
    tendency_properties = {}

    def __init__(self, **kwargs):
        self._frierson = Frierson06LongwaveOpticalDepth()
        super().__init__(**kwargs)

    def array_call(self, state):
        return {}, self._frierson.array_call(state)


CLOUD_SCHEMES = ('simcloud', 'sundqvist', 'grundner')
CLOUD_TRACERS = ('cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio')


def register_cloud_tracers(clouds):
    """Sundqvist carries cloud liquid and ice as prognostic fields, which GFS
    advects only if they are registered as tracers before the dycore is built."""
    if clouds == 'simcloud':
        return
    for name in CLOUD_TRACERS:
        if name not in get_tracer_names():
            register_tracer(name, 'kg/kg')


def rrtmg_components():
    """RRTMG shortwave and longwave, as every run (and the offline qcl_val tuning) builds them.
    They read the solar constant when built, so set it first."""
    # KISS: its McICA cloud sampling is faster at T42 than the default Mersenne Twister
    return (RRTMGShortwave(mcica=True, random_number_generator='kissvec'),
            RRTMGLongwave(mcica=True, random_number_generator='kissvec'))


def set_run_constants(radiation, reference_pressure=REFERENCE_SURFACE_PRESSURE):
    """The solar constant and the atmosphere's mass (Pa); with CORK or SOCRATES also climt's Earth
    profile, as in the JAX AMIP (its rotation rate has more digits than sympl's). Before any component."""
    if radiation in JAX_PHYSICS:
        cork_physics.set_constants(reference_pressure)
        return
    set_constant('stellar_irradiance', value=SOLAR_CONSTANT, units='W m^-2')
    set_constant('reference_air_pressure', value=reference_pressure, units='Pa')


def check_cork_options(clouds, condensation, convection_min_layer, saver=None, radiation='cork'):
    """CORK and SOCRATES runs have the JAX AMIP's physics, so refuse what that driver has no option for."""
    refused = {'clouds': clouds != 'simcloud', 'condensation': condensation not in (None, 'huang'),
               'convection_min_layer': convection_min_layer != CONVECTION_MIN_LAYER,
               'critical humidity': SIMCLOUD_CRITICAL_HUMIDITY != FROZEN_CRITICAL_HUMIDITY,
               'save_radiation_states': saver is not None}
    names = [name for name, bad in refused.items() if bad]
    if names:
        raise ValueError(f"radiation {radiation!r} has the physics of the JAX AMIP (examples/amip/physics.py), "
                         f"which these settings would change: {', '.join(names)}")


def build_simcloud(qcl_val=None, critical_humidity=None):
    """SimCloud with `qcl_val` (g/kg) and `critical_humidity` (a dict of CRITICAL_HUMIDITY's
    names). None: SIMCLOUD_QCL_VAL and SIMCLOUD_CRITICAL_HUMIDITY. A name missing from
    `critical_humidity` has SimCloud's default."""
    options = dict(SIMCLOUD_CRITICAL_HUMIDITY if critical_humidity is None else critical_humidity)
    return SimCloud(qcl_val=SIMCLOUD_QCL_VAL if qcl_val is None else qcl_val, **options)


def critical_humidity_of(simcloud):
    """`simcloud`'s CRITICAL_HUMIDITY values."""
    return {name: float(getattr(simcloud, name)) for name in CRITICAL_HUMIDITY}


def add_critical_humidity_options(parser, default):
    """--linear-a-surf, --linear-a-top and --linear-power; `default` says in words what each
    is when not given."""
    group = parser.add_argument_group(
        "SimCloud's critical humidity", "A layer is cloudy above the relative humidity 1 - 1/a. "
        f"Not given: {default}.")
    group.add_argument('--linear-a-surf', type=float, default=None, metavar='A',
                       help="a at the surface; smaller makes more low cloud")
    group.add_argument('--linear-a-top', type=float, default=None, metavar='A',
                       help="a aloft; smaller makes more mid and high cloud")
    group.add_argument('--linear-power', type=float, default=None, metavar='N',
                       help="how fast a goes from the surface value to the one aloft; larger is faster")


def critical_humidity_options(parser, args):
    """The options of add_critical_humidity_options that were given, checked."""
    given = {name: getattr(args, name) for name in CRITICAL_HUMIDITY if getattr(args, name) is not None}
    for name, value in given.items():
        lowest = 0.0 if name == 'linear_power' else 1.0
        if not value > lowest:
            parser.error(f"--{name.replace('_', '-')} must be larger than {lowest:g}")
    return given


def condensation_component(clouds, condensation):
    """Return the grid-scale condensation component for `clouds` and `condensation`."""
    if clouds == 'simcloud':
        # 'huang' (default): HuangCondensation, the mixed-phase saturation SimCloud uses
        # for its relative humidity; 'bolton': GridScaleCondensation, liquid-only (for old runs)
        return {'bolton': GridScaleCondensation,
                'huang': HuangCondensation}[condensation or 'huang']()
    # cover from Sundqvist itself, or left to GrundnerCloudCover so that
    # two components never write the same field
    return SundqvistCondensation(output_cloud_fraction=(clouds == 'sundqvist'))


def build_components(nx, ny, radiation, condensation, convection_min_layer, damped_levels, damping_days,
                     clouds='simcloud', saver=None):
    """The GFS dycore with the physics for `radiation` ('rrtmg', 'cork', 'socrates' or 'grey') and
    `clouds`, and what is applied outside it: the land mask (once), the diagnostics
    (in order, before every step) and the steppers (in order, after the dycore's step).
    The surface is not here: build_surface makes it, and it is stepped after the dycore.
    `saver`, a RadiationStateSaver, wraps RRTMG and SimCloud in its hooks.

    clouds='simcloud': `condensation` removes supersaturation and SimCloud
        diagnoses cloud fraction and condensate for RRTMG from the humidity.
    clouds='sundqvist': SundqvistCondensation replaces `condensation`; it
        carries cloud liquid and ice and gives its own cover (SBK89 eq. 3.13).
    clouds='grundner': as 'sundqvist', but the cover comes from the
        Grundner et al. (2024) equation applied to Sundqvist's condensate.
    For the last two, InCloudWaterPath turns the grid-mean condensate and
    cover into RRTMG's in-cloud water paths, and SundqvistCondensation is a stepper:
    the dycore adds tendencies that are all computed from the state before the step.
    Evaporation, boundary-layer mixing and convective transport each remove cloud water,
    and their sum could remove more than there was: cloud water then changed sign every
    step and grew, by up to 1.7 times a step, until the run failed.

    radiation='cork': the physics of the JAX AMIP, from the same function. Its clouds are
        diagnosed before the step, from the state the radiation sees; RRTMG and grey runs
        diagnose them inside it, so their radiation sees the clouds of the step before.
    radiation='socrates': the same, with SOCRATES radiation in place of CORK's.
    """
    if clouds not in CLOUD_SCHEMES:
        raise ValueError(f"clouds must be one of {CLOUD_SCHEMES}, got {clouds!r}")
    if clouds != 'simcloud' and condensation is not None:
        raise ValueError(f"clouds={clouds!r} uses SundqvistCondensation; leave condensation unset")
    dycore_options = dict(number_of_damped_levels=damped_levels, damping_timescale=damping_days * 86400,
                          # --topography prepares the state's surface geopotential itself (so physics
                          # and the balanced surface pressure see the same field the dycore does), so
                          # the dycore's own Hoskins filter is off
                          topography_filter_factor=None)
    if radiation in JAX_PHYSICS:
        check_cork_options(clouds, condensation, convection_min_layer, saver, radiation)
        diagnostics, tendencies = cork_physics.make_physics(nx, ny, SIMCLOUD_QCL_VAL, radiation)
        return (GFSDynamicalCore(tendencies, **dycore_options),
                {'land_mask': LandMask(), 'diagnostics': diagnostics, 'steppers': []})
    boundary = {'land_mask': LandMask(), 'diagnostics': [Instellation()], 'steppers': []}

    def hook(name, component):
        return component if saver is None else saver.hook(name, component)

    if radiation == 'rrtmg':
        shortwave, longwave = rrtmg_components()
        # the hooks inside the wrapper, so they only see the calls that compute new fluxes
        radiation_components = [
            UpdateFrequencyWrapper(hook('shortwave', shortwave), RADIATION_TIME_STEP),
            UpdateFrequencyWrapper(hook('longwave', longwave), RADIATION_TIME_STEP),
        ]
    else:
        radiation_components = [TransparentShortwave(GREY_ALBEDO_VALUES), OpticalDepth(), GrayLongwaveRadiation()]

    condensation_scheme = condensation_component(clouds, condensation)

    if clouds == 'simcloud':
        condensation_in_dycore = [TimeDifferencingWrapper(condensation_scheme)]
    else:
        condensation_in_dycore = []
        boundary['steppers'].append(condensation_scheme)

    components = [
        *radiation_components,
        *condensation_in_dycore,
        EmanuelConvection(minimum_convecting_layer=convection_min_layer),
        DiagnosticAsTendency(LagrangianPressureTendency(ny=ny, nx=nx)),   # omega, for SimCloud's stratocumulus
    ]
    if radiation == 'rrtmg':                                     # clouds only affect RRTMG
        if clouds == 'simcloud':
            components.append(hook('simcloud', DiagnosticAsTendency(build_simcloud())))
        else:
            if clouds == 'grundner':
                components.append(DiagnosticAsTendency(GrundnerCloudCover()))
            components.append(DiagnosticAsTendency(InCloudWaterPath()))
    # 'external': mixes up the surface fluxes in the state, which the coupled surface computed
    # and stepped its models with at the end of the previous step; doesn't compute its own.
    # The same boundary layer as the JAX AMIP (examples/amip); it mixes dry static energy.
    components.append(TimeDifferencingWrapper(StableBoundaryLayer(surface_fluxes='external')))

    return GFSDynamicalCore(components, **dycore_options), boundary


OCEAN_CHOICES = ('data', 'slab', 'slab-fixed', 'codron')


def check_heat_convergence(ocean, heat_convergence):
    """Raise ValueError unless `ocean` can run with (or without) a --heat-convergence file."""
    if ocean == 'slab-fixed' and heat_convergence is None:
        raise ValueError("--heat-convergence is required with --ocean slab-fixed")
    if ocean == 'data' and heat_convergence is not None:
        raise ValueError("--heat-convergence does not apply to --ocean data: its SST is prescribed")


def build_ocean(choice, sst_dataset, heat_convergence=None):
    """The ocean's entry in build_surface's list (spec section 4.4).

    'data': DataOcean, observed SST. The others step a two-layer ocean every
    OCEAN_COUPLING_INTERVAL on the mean forcing: 'slab' with every transport off, 'codron'
    with Case 7b defaults, 'slab-fixed' as 'slab'. They add the monthly mixed-layer heat
    convergence in the file `heat_convergence`: for 'slab-fixed' the transport it stands in
    for, for the other two (optional) the ocean ladder's constant heat sink.
    """
    check_heat_convergence(choice, heat_convergence)
    if choice == 'data':
        return Surface(DataOcean(sst_dataset=sst_dataset, compute_fluxes=False), 'sea')
    options, prescribed = {}, None
    if choice != 'codron':
        options = dict(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False)
    if heat_convergence is not None:
        options['prescribed_heat_convergence'] = True
        prescribed = {'ocean_heat_transport_convergence': MonthlyClimatology(
            heat_convergence, 'ocean_mixed_layer_heat_convergence', 'ocean_heat_transport_convergence', 'W m^-2')}
    return Surface(CodronOcean(minimum_temperature=271.35, **options), 'sea',
                   interval=OCEAN_COUPLING_INTERVAL, prescribed=prescribed)


def build_surface(ocean, radiation='rrtmg'):
    """Every surface of the run behind one call, state.update(surface(state)):
    `ocean` (from build_ocean) on the sea, BucketHydrology on land, LandIceSurface
    on Antarctica and Greenland.

    The land ice computes its own fluxes and couples its skin implicitly (the
    explicit skin is unstable in strong wind: tune_1 crashed on day 58 over
    Greenland); the atmosphere gets the fluxes it applied. BucketHydrology computes its own fluxes (evaporation limited by soil moisture).
    It reads the registry's latent heat, the one StableBoundaryLayer converts the
    latent heat flux with, so the water that leaves the soil is the water the
    atmosphere gets.
    The land ice sets the albedos the radiation reads; grey runs have none.
    """
    albedo_names = {'rrtmg': RRTMG_ALBEDOS, 'cork': cork_physics.CORK_ALBEDOS,
                    'socrates': cork_physics.SOCRATES_ALBEDOS, 'grey': ()}[radiation]
    return CoupledSurface([
        ocean,
        Surface(BucketHydrology(soil_moisture_max=SOIL_MOISTURE_MAX,
                                minimum_wind_speed=MINIMUM_WIND_SPEED),
                'land', fluxes='model'),
        Surface(LandIceSurface(albedo_names=albedo_names, implicit_fluxes=True,
                               minimum_wind_speed=MINIMUM_WIND_SPEED),
                'land_ice', fluxes='model'),
    ], minimum_wind_speed=MINIMUM_WIND_SPEED)


def models_with_initial_fields(surface):
    """The surface models whose prognostic fields climt's default state can't give."""
    return [s.model for s in surface.surfaces if hasattr(s.model, 'initial_fields')]


def fields_from_old_coupling(state, surface):
    """The prognostic fields of the surface models that a saved state lacks, or holds with
    other dims. Only states written before one CoupledSurface owned every surface have
    any: their land_ice_thickness is LandMask's ice-sheet map (lat, lon), not the
    thickness of LandIceSurface's columns. Their turbulent fluxes are the old coupling's."""
    return [name for model in models_with_initial_fields(surface)
            for name, field in model.initial_fields(state).items()
            if name not in state or state[name].dims != field.dims]


def add_roughness_length(state):
    """Give a start state saved by older code (before 22 December 2026) the roughness length
    the boundary layer reads: climt's default, as in a fresh start. Returns whether it was
    missing."""
    name = 'surface_roughness_length'
    if name in state:
        return False
    default = default_values[name]
    surface = state['surface_temperature']
    state[name] = DataArray(np.full(surface.shape, default['value']), dims=surface.dims,
                            attrs={'units': default['units']})
    return True


def fit_state_to_cork(state, dycore, boundary, nx, ny, radiation='cork'):
    """Make a loaded state fit CORK (or SOCRATES), in place; what such a run saved is unchanged
    but for its band fields, which are inputs that never change or are recomputed every step.

    RRTMG's fields per spectral band have other bands, and its clear-sky fluxes, which CORK
    does not report, would stay in the state unchanged (SOCRATES recomputes them). Inputs that
    are then missing get climt's defaults; the surface albedos, those of the surface types."""
    for name in [name for name, field in state.items() if isinstance(field, DataArray)
                 and (name.endswith('_assuming_clear_sky') or any('_bands' in dim for dim in field.dims))]:
        del state[name]
    no_albedo = any(name not in state for name in cork_physics.surface_albedos(radiation))
    grid = get_grid(nx=nx, ny=ny)
    for component in [dycore] + boundary['diagnostics']:
        for name, field in get_default_state([component], grid_state=grid).items():
            state.setdefault(name, field)
    if no_albedo:
        set_surface_albedo(state)


# ---- initial state ------------------------------------------------------------

def fresh_state(dycore, surface, boundary, nx, ny, topography, mean_pressure=None):
    """Isothermal start with real geography, full buckets and a balanced surface pressure, whose
    global mean is `mean_pressure` (Pa) if given. The dycore restores its own mass from the first
    step in any case; CORK runs give it, to start from the JAX AMIP's state."""
    grid = get_grid(nx=nx, ny=ny)
    own_start = models_with_initial_fields(surface)
    state = get_default_state([dycore], grid_state=grid)
    # the inputs of the diagnostics and the surface models, e.g. soil moisture; one at a time, as sympl
    # can't combine their dims ('*') with the dycore's (lat, lon)
    for model in boundary['diagnostics'] + boundary['steppers'] + [s.model for s in surface.surfaces if s.model not in own_start]:
        for name, field in get_default_state([model], grid_state=grid).items():
            state.setdefault(name, field)
    state['surface_temperature'].values[:] = INITIAL_SURFACE_TEMPERATURE
    state['specific_humidity'].values[:] = INITIAL_SPECIFIC_HUMIDITY
    # climt's default soil moisture is 0, which gives zero evaporation everywhere (a deadlock)
    state['lwe_thickness_of_soil_moisture_content'].values[:] = SOIL_MOISTURE_MAX
    state['soil_layer_thickness'].values[:] = SOIL_LAYER_THICKNESS
    state.update(boundary['land_mask'](state))      # real continents and surface height; static, so set once

    set_topography(state, topography, nx, ny)
    set_balanced_pressure(state, mean_pressure=mean_pressure)
    set_surface_albedo(state)
    for model in own_start:             # after the land mask, whose land_ice_thickness they replace
        state.update(model.initial_fields(state))
    save_geography(state, nx, ny)
    return state


def set_topography(state, topography, nx, ny):
    """'real' keeps LandMask's surface height, 'smoothed' filters it on the grid,
    'spectral' filters it in spherical harmonics, 'flat' removes it."""
    phi = state['surface_geopotential'].values      # m^2 s^-2, edited in place
    if topography == 'flat':
        phi[:] = 0.0
    elif topography == 'smoothed':
        phi[:] = smooth_topography(phi.reshape(ny, nx)).reshape(phi.shape)
    elif topography == 'spectral':
        # GFS truncates at T = nx/3 - 2; see gfs_dynamical_core.topography
        phi[:] = hoskins_filter(phi.reshape(ny, nx), truncation=int(nx / 3 - 2),
                                factor_at_truncation=HOSKINS_FACTOR_AT_TRUNCATION).reshape(phi.shape)

    height = phi.reshape(ny, nx) / GRAVITY
    step_between_latitudes = np.abs(np.diff(height, axis=0)).max()
    step_between_longitudes = np.abs(height - np.roll(height, 1, axis=1)).max()
    print(f"topography={topography}: max height {height.max():.0f} m, max height step between "
          f"neighbouring cells {max(step_between_latitudes, step_between_longitudes):.0f} m", flush=True)


def smooth_topography(phi, passes=SMOOTHING_PASSES):
    """1-2-1 filter in longitude (periodic) then latitude, `passes` times, on (lat, lon)."""
    p = phi.copy()
    for _ in range(passes):
        p = 0.25 * np.roll(p, 1, axis=1) + 0.5 * p + 0.25 * np.roll(p, -1, axis=1)
        padded = np.concatenate([p[:1], p, p[-1:]])        # repeat the edge rows at the poles
        p = 0.25 * padded[:-2] + 0.5 * padded[1:-1] + 0.25 * padded[2:]
    return p


def save_geography(state, nx, ny):
    """Land/sea/land-ice mask and surface geopotential, for the analysis."""
    xr.Dataset({
        'area_type': (['lat', 'lon'], state['area_type'].values.astype(str).reshape(ny, nx)),
        'surface_geopotential': (['lat', 'lon'], state['surface_geopotential'].values.reshape(ny, nx)),
    }).to_netcdf(GEOGRAPHY_PATH)


# ---- every step -----------------------------------------------------------------

def advance_one_step(state, dycore, boundary, surface):
    """Zenith angle (with CORK or SOCRATES also omega and the clouds), dycore and physics, with
    Sundqvist's scheme the condensation, then every surface at the new time.

    The surface comes last, after the time advance. It computes the turbulent fluxes
    from the atmosphere just computed, steps its models with them (the two-layer
    oceans on a coupling boundary, before any checkpoint), and returns them for the
    boundary layer to apply over the next step.
    """
    for component in boundary['diagnostics']:
        state.update(component(state))
    diagnostics, state = dycore(state, MODEL_TIME_STEP)
    state.update(diagnostics)
    for component in boundary['steppers']:
        diagnostics, new_state = component(state, MODEL_TIME_STEP)
        state.update(new_state)
        state.update(diagnostics)
    state['time'] += MODEL_TIME_STEP
    state.update(surface(state))
    return state


def check_surface_on_boundary(surface):
    """Between its coupling boundaries a surface holds part of an interval's forcing,
    which a saved state would lose."""
    if not surface.state_on_boundary():
        raise RuntimeError("saving a state between surface coupling boundaries")


def surface_budget_checks(surface):
    """{name: |residual|, W m-2} of the surface's budget checks, both 0 to round-off:
    the heat its models were forced with less the fluxes it returned (interface), and
    each two-layer ocean's heat budget over its last step (closure)."""
    checks = {'interface residual': surface.interface_residual}
    checks.update({f'{name} closure': residual for name, residual in surface.last_closure.items()})
    return {name: abs(residual) for name, residual in checks.items() if residual is not None}


def check_sane(state, day):
    """Fail the moment temperature goes non-physical, instead of an overflow (or segfault) a few steps later."""
    lo, hi = SANITY_BOUNDS
    for name in ('air_temperature', 'surface_temperature'):
        arr = state[name].values
        if np.all(np.isfinite(arr)) and arr.min() >= lo and arr.max() <= hi:
            continue
        coldest = np.unravel_index(np.nanargmin(arr), arr.shape)
        hottest = np.unravel_index(np.nanargmax(arr), arr.shape)
        raise RuntimeError(f"{name} out of bounds on day {day}: min={np.nanmin(arr):.2f} K at {coldest}, "
                           f"max={np.nanmax(arr):.2f} K at {hottest}")


def is_checkpoint_time(t):
    return t.month in CHECKPOINT_MONTHS and t.day == 1 and t.hour == 0 and t.minute == 0


def check_run_config(ocean, heat_convergence, restart, radiation='rrtmg'):
    """A restart must use the ocean and the radiation of the run it continues; a new run records
    them. Runs from before 24 December 2026 did not record the radiation, so it is not checked."""
    path = os.path.join(OUT_DIR, 'run_config.json')
    config = {'ocean': ocean,
              'heat_convergence': os.path.abspath(heat_convergence) if heat_convergence else None,
              'radiation': radiation}
    if restart:
        if not os.path.isfile(path):
            raise SystemExit(f"--restart: no {path}, so the saved run's ocean is unknown")
        with open(path) as f:
            saved = json.load(f)
        for key, value in config.items():
            if key == 'radiation' and key not in saved:
                continue
            if saved.get(key) != value:
                raise SystemExit(f"--restart: the run in {OUT_DIR} has {key}={saved.get(key)!r}, "
                                 f"but this run has {value!r}; restart with the original --ocean, "
                                 "--heat-convergence and --radiation")
    else:
        with open(path, 'w') as f:
            json.dump(config, f, indent=1)


def print_daily_report(state, day, seconds_elapsed, budget_checks):
    """`budget_checks`: the day's largest surface_budget_checks."""
    ts = state['surface_temperature'].values
    max_q = state['specific_humidity'].values.max() * 1000
    line = f"  day {day:4d}: Ts=[{ts.min():.1f},{ts.max():.1f}] K  max_q={max_q:.3f} g/kg  "
    if 'cloud_area_fraction_in_atmosphere_layer' in state:
        line += f"mean_cf={state['cloud_area_fraction_in_atmosphere_layer'].values.mean():.4f}  "
    if 'cloud_liquid_water_mixing_ratio' in state:
        condensate = state['cloud_liquid_water_mixing_ratio'].values + state['cloud_ice_mixing_ratio'].values
        line += f"max_qc+qi={condensate.max() * 1000:.3f} g/kg  "
    for name, residual in budget_checks.items():
        line += f"max|{name}|={residual:.1e} W/m2  "
    print(line + f"({seconds_elapsed:.0f}s)", flush=True)


# ---- radiation states for the offline tuning of qcl_val -------------------------
# scripts/experiments/tune_simcloud_offline.py reruns SimCloud and RRTMG on them.

RADIATION_STATES_SEED_BASE = 0     # sample i seeds NumPy with this + i before each RRTMG call


class SampleHook:
    """Passes every call to `component` through, except when armed: then it keeps
    copies of the inputs and the outputs of the next call and, given a seed, seeds
    NumPy's global random numbers just before it (RRTMG draws its McICA seed from them)."""

    def __init__(self, component):
        self.component = component
        self.armed = False
        self.seed = None
        self.inputs = None
        self.outputs = None

    def arm(self, seed=None):
        self.armed, self.seed, self.inputs, self.outputs = True, seed, None, None

    # UpdateFrequencyWrapper passes a timestep; ours take none. timestep=None also lets
    # the hook pass sympl's duck-typed isinstance check in the composite, which would
    # otherwise raise at construction.
    def __call__(self, state, timestep=None):
        if not self.armed:
            return self.component(state)
        self.armed = False
        self.inputs = {name: DataArray(np.array(state[name].values), dims=state[name].dims,
                                       attrs=dict(state[name].attrs))
                       for name in self.component.input_properties}
        if self.seed is not None:
            np.random.seed(self.seed)
        self.outputs = self.component(state)
        return self.outputs

    def __getattr__(self, item):
        if item == 'component':       # not yet set (deepcopy, unpickling): no recursion
            raise AttributeError(item)
        return getattr(self.component, item)


def window_end(start):
    """12 months after `start` (28 February for a start on 29 February)."""
    try:
        return start.replace(year=start.year + 1)
    except ValueError:
        return start.replace(year=start.year + 1, day=28)


def default_window_start(origin):
    """The start of model month 2: the first of the calendar month after `origin`'s."""
    return datetime.datetime(origin.year + origin.month // 12, origin.month % 12 + 1, 1)


def sample_times(origin, start, end, every_hours):
    """Sample times in [start, end): the whole hours h (0-23) of model day d (1 = the day
    that starts at `origin`) with (h - d) mod every_hours = 0, i.e. hours
    (every_hours k + d) mod 24, so the time of day shifts by an hour each day."""
    hour = timedelta(hours=1)
    k = max(0, int(np.ceil((start - origin) / hour)))
    times = []
    while origin + k * hour < end:
        if (k % 24 - (k // 24 + 1)) % every_hours == 0:
            times.append(origin + k * hour)
        k += 1
    return times


class RadiationStateSaver:
    """What SimCloud and RRTMG saw at sampled radiation steps, for the offline tuning
    of qcl_val (scripts/experiments/tune_simcloud_offline.py).

    The lag. The dycore calls every physics component on the same state, and
    advance_one_step adds their diagnostics to the state after the step. So RRTMG at
    the step from time t reads the clouds SimCloud diagnosed from the state at
    t - MODEL_TIME_STEP. A sample at t therefore holds SimCloud's inputs as SimCloud
    saw them at t - MODEL_TIME_STEP (group simcloud_inputs) and RRTMG's inputs as
    RRTMG saw them at t, those clouds among them (group radiation_inputs), with the
    top-interface fluxes of that RRTMG call (group run_toa_fluxes). The hooks copy
    the inputs inside the components' calls, so they are exactly what each saw.

    Sample times: sample_times over the window, by default model months 2-13 (the
    calendar month the run starts in is month 1). RRTMG runs every RADIATION_TIME_STEP
    from the run's start, so it is evaluated at each sample time; after_step checks it.
    Before both RRTMG calls of sample i, NumPy is seeded with
    RADIATION_STATES_SEED_BASE + i. i counts the window's samples, so a restart keeps
    it; a sample at a restart's first step is skipped, as SimCloud's step before it ran
    in the earlier process. One float64 file per calendar month, radiation_states_YYYY-MM.nc.
    """

    def __init__(self, directory, every_hours):
        self.directory = directory
        self.every_hours = every_hours
        self.hooks = {}
        self.pending = None
        self.simcloud_time = None     # the step whose SimCloud inputs the simcloud hook kept

    def hook(self, name, component):
        """`name`: 'shortwave', 'longwave' or 'simcloud'."""
        self.hooks[name] = SampleHook(component)
        return self.hooks[name]

    def start(self, state, origin, start_day, simcloud):
        """`origin`: the time the run (not this process) started; `simcloud`: as the run's,
        for its settings; `start_day`: the window
        opens this many days after it (None: at the start of model month 2)."""
        if start_day is None:
            start = default_window_start(origin)
        else:
            start = origin + timedelta(days=start_day)
        end = window_end(start)
        self.index = {t: i for i, t in enumerate(sample_times(origin, start, end, self.every_hours))}
        self.geography = {name: state[name] for name in ('latitude', 'longitude', 'area_type')}
        self.attributes = {
            'title': 'SimCloud and RRTMG inputs at sampled radiation steps of an amip_runs.py run',
            'sampling': 'simcloud_inputs: as SimCloud saw them one model step before the sample time; '
                        'radiation_inputs and run_toa_fluxes: RRTMG at the sample time (it reads the '
                        'clouds SimCloud diagnosed one step earlier). Before each RRTMG call NumPy was '
                        'seeded with seed_base + sample_index.',
            'seed_base': RADIATION_STATES_SEED_BASE, 'qcl_val': float(simcloud.qcl_val),
            **critical_humidity_of(simcloud), 'solar_constant': SOLAR_CONSTANT,
            'every_hours': self.every_hours, 'model_time_step_seconds': MODEL_TIME_STEP.total_seconds(),
            'window_start': start.isoformat(), 'window_end': end.isoformat(), 'run_output_directory': OUT_DIR,
        }
        os.makedirs(self.directory, exist_ok=True)
        print(f"radiation states: {len(self.index)} samples from {start} to {end}, "
              f"every {self.every_hours} h -> {self.directory}", flush=True)

    def before_step(self, time):
        """Arms the hooks for the step from `time`."""
        self.pending = None
        index = self.index.get(time)
        if index is not None:
            if self.simcloud_time == time - MODEL_TIME_STEP:
                for name in ('shortwave', 'longwave'):
                    self.hooks[name].arm(seed=RADIATION_STATES_SEED_BASE + index)
                self.pending = (index, time, self.hooks['simcloud'].inputs)
            else:
                print(f"radiation states: no sample at {time}, the first step of this process", flush=True)
        self.simcloud_time = None
        if time + MODEL_TIME_STEP in self.index:
            self.hooks['simcloud'].arm()
            self.simcloud_time = time

    def after_step(self):
        """Writes the sample armed by before_step, if any."""
        if self.pending is None:
            return
        index, time, simcloud_inputs = self.pending
        shortwave, longwave = self.hooks['shortwave'], self.hooks['longwave']
        if shortwave.armed or longwave.armed:
            raise RuntimeError(f"radiation states: RRTMG was not evaluated at the sample time {time}")
        if simcloud_inputs is None:
            raise RuntimeError(f"radiation states: SimCloud was not evaluated at the step before "
                               f"the sample time {time}")
        radiation_inputs = dict(shortwave.inputs)
        for name, field in longwave.inputs.items():
            if name in radiation_inputs and not np.array_equal(radiation_inputs[name].values, field.values):
                raise RuntimeError(f"radiation states: {name} changed between the shortwave and longwave calls")
            radiation_inputs[name] = field
        fluxes = {}
        for hook in (shortwave, longwave):
            for name, field in hook.outputs[1].items():
                if name.endswith(('flux_in_air', 'flux_in_air_assuming_clear_sky')):
                    fluxes[name] = DataArray(np.asarray(field.to_units('W m^-2').values)[-1], dims=field.dims[1:],
                                             attrs={'units': 'W m^-2'})
        self.write(index, time, {'simcloud_inputs': simcloud_inputs, 'radiation_inputs': radiation_inputs,
                                 'run_toa_fluxes': fluxes})
        self.pending = None

    def write(self, index, time, groups):
        """Sample `index` at `time` into its month's file, replacing an entry with the same index."""
        path = os.path.join(self.directory, f'radiation_states_{time:%Y-%m}.nc')
        new_file = not os.path.isfile(path)
        with netCDF4.Dataset(path, 'w' if new_file else 'a') as nc:
            if new_file:
                nc.setncatts(self.attributes)
                nc.createDimension('sample', None)
                nc.createVariable('time', 'f8', ('sample',)).units = Snapshots.TIME_UNITS
                nc.createVariable('sample_index', 'i8', ('sample',))
                for name, field in self.geography.items():
                    self._variable(nc, nc, name, field, ())[:] = self._values(field)
            # Every sample of a file has the same variables: the components' input
            # properties are fixed for the run.
            assert all(set(fields) == set(nc.groups[name].variables)
                       for name, fields in groups.items() if name in nc.groups), path
            indices = list(nc['sample_index'][:])
            i = indices.index(index) if index in indices else len(indices)
            nc['sample_index'][i] = index
            nc['time'][i] = netCDF4.date2num(time, Snapshots.TIME_UNITS)
            for group_name, fields in groups.items():
                group = nc.groups.get(group_name) or nc.createGroup(group_name)
                for name, field in fields.items():
                    if name not in group.variables:
                        self._variable(nc, group, name, field, ('sample',))
                    group[name][i] = self._values(field)

    @staticmethod
    def _values(field):
        values = np.asarray(field.values)
        return values.astype(str).astype(object) if values.dtype.kind in 'SU' else values.astype(np.float64)

    @staticmethod
    def _variable(nc, group, name, field, leading):
        """A float64 (or text, e.g. area_type) variable on leading + the field's dims, made in the root group."""
        for dim, size in zip(field.dims, field.shape):
            if dim not in nc.dimensions:
                nc.createDimension(dim, size)
        if np.asarray(field.values).dtype.kind in 'SU':
            var = group.createVariable(name, str, leading + tuple(field.dims))
        else:
            var = group.createVariable(name, 'f8', leading + tuple(field.dims), zlib=True, complevel=1, shuffle=True)
        var.units = field.attrs.get('units', '')
        return var


# ---- the run ------------------------------------------------------------------

def run(days, nx, ny, radiation='rrtmg', condensation=None, topography='real', restart=False,
        snapshot_hours=0, convection_min_layer=CONVECTION_MIN_LAYER, damped_levels=DAMPED_LEVELS,
        damping_days=DAMPING_DAYS, clouds='simcloud', ocean='data', heat_convergence=None, start_from=None,
        save_radiation_states=None, save_every_hours=6, save_start_day=None, sst_path=None,
        daily_box=None, box_levels=12):
    """`restart` continues the run in OUT_DIR; `start_from` starts a new run (day 0,
    outputs cleared) from the state in that file. `save_radiation_states`: a directory for
    RadiationStateSaver's samples, every `save_every_hours` from model month 2 (or from
    `save_start_day` days after the run's start) for 12 months."""
    os.makedirs(OUT_DIR, exist_ok=True)
    if restart and start_from:
        raise SystemExit("--restart and --start-from exclude each other")

    # The atmosphere's mass is set by reference_air_pressure, which must be set
    # before the dycore is built. A restart or a start file keeps the saved run's mass.
    if restart or start_from:
        path = newest_saved_state() if restart else start_from
        if path is None:
            raise SystemExit(f"--restart given but no {LATEST_PATH} or {CHECKPOINT_PATH} found")
        state, start_day = load_checkpoint(path)
        if start_from:
            start_day = 0
            if state['surface_temperature'].size != nx * ny:
                raise SystemExit(f"{start_from} is not on the {nx}x{ny} grid")
        weights = np.cos(np.radians(state['latitude'].values))
        reference_pressure = float((state['surface_air_pressure'].values * weights).sum() / weights.sum())
    else:
        reference_pressure = REFERENCE_SURFACE_PRESSURE
    set_run_constants(radiation, reference_pressure)

    register_cloud_tracers(clouds)
    if (restart or start_from) and clouds != 'simcloud' and not all(name in state for name in CLOUD_TRACERS):
        if restart:
            raise SystemExit(f"--clouds {clouds} needs the cloud tracers, which the saved state lacks: "
                             "restart with the --clouds of the original run")
        # a new run from a SimCloud state: the condensate starts at zero and builds up in hours
        for name in CLOUD_TRACERS:
            state[name] = state['specific_humidity'].copy(data=np.zeros_like(state['specific_humidity'].values))
        print(f"note: {start_from} has no cloud tracers; they start at zero", flush=True)
    saver = RadiationStateSaver(save_radiation_states, save_every_hours) if save_radiation_states else None
    dycore, boundary = build_components(nx, ny, radiation, condensation, convection_min_layer,
                                        damped_levels, damping_days, clouds=clouds, saver=saver)
    ocean_surface = build_ocean(ocean, sst_path or SST_PATH, heat_convergence)
    if sst_path:
        print(f"SST from {sst_path}", flush=True)
    coupled = 'deep_ocean_temperature' in ocean_surface.model.input_properties
    surface = build_surface(ocean_surface, radiation)
    scheme = (condensation or 'huang') if clouds == 'simcloud' else 'sundqvist'
    simcloud = build_simcloud()
    print(f"{radiation} radiation, grid {nx}x{ny}, clouds={clouds}, condensation={scheme}, "
          f"global-mean surface pressure {reference_pressure / 100:.1f} hPa, "
          f"convection from level {convection_min_layer}, top {damped_levels} levels damped ({damping_days:g} d), "
          f"output -> {OUT_DIR}", flush=True)
    print(f"--ocean {ocean}" + (f" (heat convergence {heat_convergence})" if heat_convergence else "")
          + f", solar constant {SOLAR_CONSTANT:g} W m-2, SimCloud qcl_val {simcloud.qcl_val:g} g/kg"
          + "".join(f", {name} {value:g}" for name, value in critical_humidity_of(simcloud).items()), flush=True)
    print("gases: " + ", ".join(f"{name.replace('mole_fraction_of_', '').replace('_in_air', '')}={value:.4g}"
                                for name, value in GAS_MOLE_FRACTIONS.items()), flush=True)

    # before any output is cleared or written; a fresh state never has a deep ocean
    if coupled and not ((restart or start_from) and 'deep_ocean_temperature' in state):
        raise SystemExit(f"--ocean {ocean} needs deep_ocean_temperature in the start state: "
                         "give a start file with --start-from")
    old_coupling = fields_from_old_coupling(state, surface) if restart or start_from else []
    if restart and old_coupling:
        raise SystemExit(f"--restart: {path} was saved before one CoupledSurface owned every surface type; "
                         "start a new run from it with --start-from")

    check_run_config(ocean, heat_convergence, restart, radiation)
    if restart:
        print(f"Resuming from day {start_day} ({os.path.basename(path)}), advancing {days} more days", flush=True)
        if topography != 'real':
            print('note: --topography only applies to a fresh start; a restart keeps the saved one', flush=True)
    else:
        for old_output in (CHECKPOINT_PATH, LATEST_PATH, SNAPSHOT_PATH, GEOGRAPHY_PATH, DAILY_PATH, MONTHLY_PATH,
                           DAILY_BOX_PATH):
            if os.path.isfile(old_output):
                os.remove(old_output)
        if start_from:
            print(f"Starting from {start_from} ({state['time']}) at day 0", flush=True)
            if add_roughness_length(state):
                print("note: the start state was saved by older code (it has no "
                      "surface_roughness_length; climt's default is used). Let the run adjust "
                      "before averaging", flush=True)
            if topography != 'real':
                print('note: --topography only applies to a fresh start; a start file keeps its own', flush=True)
            save_geography(state, nx, ny)
        else:
            state = fresh_state(dycore, surface, boundary, nx, ny, topography,
                                mean_pressure=reference_pressure if radiation in JAX_PHYSICS else None)
            start_day = 0
    if radiation in JAX_PHYSICS and (restart or start_from):
        fit_state_to_cork(state, dycore, boundary, nx, ny, radiation)
    set_gases(state)
    if saver is not None:
        saver.start(state, state['time'] - timedelta(days=start_day), save_start_day, simcloud)
    # The fluxes the first step applies. A state saved with this coupling holds them; a fresh
    # state doesn't (nor DataOcean's SST), and an old start file's came from the old coupling.
    for name in old_coupling:
        state.pop(name, None)      # prime fills it with the model's initial field
    state.update(surface.prime(state, recompute=bool(old_coupling) or not (restart or start_from)))
    surface_dims = tuple(state['surface_temperature'].dims)
    level_dims = tuple(state['air_temperature'].dims)    # every monthly field is on the mid levels
    extra_daily = OCEAN_DAILY_FIELDS if coupled else ()
    model_topography = dycore_surface_geopotential(dycore, state, nx)
    daily_means = PeriodMeans(DAILY_PATH, lambda s: daily_fields(s, model_topography, extra_daily),
                              lambda t: datetime.datetime(t.year, t.month, t.day), surface_dims)
    monthly_means = PeriodMeans(MONTHLY_PATH, monthly_fields,
                                lambda t: datetime.datetime(t.year, t.month, 1), level_dims)
    snapshots = Snapshots(SNAPSHOT_PATH, snapshot_hours) if snapshot_hours else None
    box_means = None
    if daily_box:
        box = DailyBox(state, daily_box[:2], daily_box[2:], box_levels)
        box_means = PeriodMeans(DAILY_BOX_PATH, box, lambda t: datetime.datetime(t.year, t.month, t.day),
                                lambda ndim: ('box_level', 'box_lat', 'box_lon')[3 - ndim:])
        with open_time_series(DAILY_BOX_PATH, TIME_UNITS) as nc:
            for name, (values, units) in box.coordinates(state).items():
                if name not in nc.variables:
                    for dim, size in zip(('box_lat', 'box_lon'), values.shape):
                        if dim not in nc.dimensions:
                            nc.createDimension(dim, size)
                    var = nc.createVariable(name, 'f8', ('box_lat', 'box_lon'))
                    var.units = units
                    var[:] = values
    crash = CrashRecorder()

    t0 = walltime.time()
    worst = {}       # the day's largest surface_budget_checks
    for i in range(days * STEPS_PER_DAY):
        step = i + 1
        day = start_day + i // STEPS_PER_DAY + 1
        try:
            if saver is not None:
                saver.before_step(state['time'])
            state = advance_one_step(state, dycore, boundary, surface)
            if saver is not None:
                saver.after_step()
            for name, residual in surface_budget_checks(surface).items():
                worst[name] = np.maximum(worst.get(name, 0.0), residual)    # keeps a NaN
            crash.add(state, step)
            check_sane(state, day)
        except Exception as error:
            crash.dump(state, error)
            raise

        daily_means.add(state)
        monthly_means.add(state)
        if box_means is not None:
            box_means.add(state)
        if snapshots is not None and snapshots.due(state['time']):
            snapshots.write(state)
        if is_checkpoint_time(state['time']):
            check_surface_on_boundary(surface)
            save_checkpoint(state, day, CHECKPOINT_PATH)
            print(f"  saved checkpoint, day {day}", flush=True)

        end_of_day = step % STEPS_PER_DAY == 0
        if end_of_day:
            monthly_means.flush()    # partial month, so a restart from latest_state.nc continues it
            check_surface_on_boundary(surface)
            save_latest(state, day)
            print_daily_report(state, day, walltime.time() - t0, worst)
            worst = {}

    daily_means.flush()
    monthly_means.flush()
    if box_means is not None:
        box_means.flush()
    check_surface_on_boundary(surface)
    save_checkpoint(state, start_day + days, CHECKPOINT_PATH)
    print(f"Done: {days} days -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--radiation', choices=['rrtmg', 'cork', 'socrates', 'grey'], default='rrtmg',
                        help="rrtmg: RRTMG with the --clouds scheme's clouds; cork: the physics of the JAX "
                             "AMIP (examples/amip), CORK radiation included, to compare the two; socrates: the "
                             "same physics with SOCRATES radiation (GA9) in place of CORK's; grey: grey longwave, "
                             "transparent to sunlight, clouds do not affect radiation")
    parser.add_argument('--days', type=int, default=365)
    parser.add_argument('--nx', type=int, default=None,
                        help="default 128 (T42-equivalent), or the JAX AMIP's 95 with --radiation cork or socrates")
    parser.add_argument('--ny', type=int, default=None, help="default 64, or 48 with --radiation cork or socrates")
    parser.add_argument('--restart', action='store_true', help="continue from the newest saved state in --out-dir")
    parser.add_argument('--start-from', default=None, metavar='FILE',
                        help="start a new run (day 0, in --out-dir) from the last state in FILE, "
                             "written by save_checkpoint (e.g. checkpoints.nc or latest_state.nc)")
    parser.add_argument('--ocean', choices=OCEAN_CHOICES, default='data',
                        help="data: observed SST (DataOcean); the others are the two-layer ocean of "
                             "build_ocean (slab: no transport; slab-fixed: slab plus the --heat-convergence "
                             "climatology; the last with Case 7b transports). They need --start-from a state "
                             "with deep_ocean_temperature")
    parser.add_argument('--heat-convergence', default=None, metavar='FILE',
                        help="monthly (month, lat, lon) ocean_mixed_layer_heat_convergence, W m-2: the transport of "
                             "slab-fixed (required), or a flux correction for slab and codron (optional; "
                             "scripts/experiments/ocean_ladder_heat_sink.py writes the ocean ladder's)")
    parser.add_argument('--snapshot-hours', type=int, default=0,
                        help="instantaneous 3D fields every N hours in snapshots.nc (0 = off; 18 recommended)")
    parser.add_argument('--smoke-test', action='store_true', help="1 day on a 32x16 grid")
    parser.add_argument('--out-dir', default=OUT_DIR, help="output folder (one per run)")
    parser.add_argument('--clouds', choices=CLOUD_SCHEMES, default='simcloud',
                        help="simcloud: diagnostic SimCloud clouds with --condensation; sundqvist: "
                             "prognostic SundqvistCondensation with its own cover; grundner: the same "
                             "condensate with Grundner et al. (2024) cover. Keep it when using --restart")
    parser.add_argument('--condensation', choices=['bolton', 'huang'], default=None,
                        help="grid-scale condensation with --clouds simcloud (default huang; "
                             "bolton reproduces earlier liquid-only runs); "
                             "keep the same one when using --restart")
    parser.add_argument('--topography', choices=['real', 'smoothed', 'spectral', 'flat'], default=None,
                        help="surface height for a fresh start (land/sea mask unchanged); default real, "
                             "or spectral (as the JAX AMIP) with --radiation cork or socrates; "
                             "'spectral' removes the Gibbs ripples GFS's truncation makes")
    parser.add_argument('--convection-min-layer', type=int, default=CONVECTION_MIN_LAYER,
                        help="lowest level Emanuel convection may start from (1 = bottom layer)")
    parser.add_argument('--damped-levels', type=int, default=DAMPED_LEVELS,
                        help="levels from the top with Rayleigh damping of the winds")
    parser.add_argument('--damping-days', type=float, default=DAMPING_DAYS,
                        help="timescale of that damping, days")
    parser.add_argument('--save-radiation-states', default=None, metavar='DIR',
                        help="save SimCloud's and RRTMG's inputs and the run's TOA fluxes at sampled "
                             "radiation steps of model months 2-13 into DIR, for "
                             "scripts/experiments/tune_simcloud_offline.py (rrtmg + simcloud only)")
    parser.add_argument('--qcl-val', type=float, default=None, metavar='G_PER_KG',
                        help="SimCloud qcl_val, g/kg (--clouds simcloud only); default: "
                             f"{SIMCLOUD_QCL_VAL:g}, the JAX AMIP's too")
    add_critical_humidity_options(parser, "the values in examples/amip/settings.py")
    # test-only: denser sampling and an earlier window, so a 1-day smoke run saves samples
    parser.add_argument('--sst', default=None, metavar='FILE',
                        help="monthly SST climatology for --ocean data (DataOcean format: tos(time=12, lat, lon)); "
                             "default: climt's NOAA OISST 1991-2020 climatology")
    parser.add_argument('--daily-box', type=float, nargs=4, default=None, metavar=('LAT0', 'LAT1', 'LON0', 'LON1'),
                        help="write daily_box.nc: daily means over this box on the lowest --box-levels levels")
    parser.add_argument('--box-levels', type=int, default=12,
                        help="model levels in daily_box.nc, from the bottom (12: sigma >= ~0.63)")
    parser.add_argument('--save-every-hours', type=int, default=6, help=argparse.SUPPRESS)
    parser.add_argument('--save-start-day', type=int, default=None, help=argparse.SUPPRESS)
    args = parser.parse_args()

    set_output_directory(os.path.abspath(args.out_dir))
    if args.smoke_test:
        args.days, args.nx, args.ny = 1, 32, 16
    default_nx, default_ny = CORK_GRID if args.radiation in JAX_PHYSICS else (128, 64)
    args.nx = default_nx if args.nx is None else args.nx
    args.ny = default_ny if args.ny is None else args.ny
    if args.topography is None:
        args.topography = 'spectral' if args.radiation in JAX_PHYSICS else 'real'
    if args.clouds != 'simcloud' and args.condensation is not None:
        parser.error(f"--condensation applies to --clouds simcloud; --clouds {args.clouds} uses Sundqvist")
    try:
        check_heat_convergence(args.ocean, args.heat_convergence)
    except ValueError as error:
        parser.error(str(error))
    if args.qcl_val is not None:
        if args.clouds != 'simcloud':
            parser.error("--qcl-val applies to --clouds simcloud only")
        if args.qcl_val <= 0:
            parser.error("--qcl-val must be positive")
        SIMCLOUD_QCL_VAL = args.qcl_val
    given = critical_humidity_options(parser, args)
    SIMCLOUD_CRITICAL_HUMIDITY = {**FROZEN_CRITICAL_HUMIDITY, **given}
    if given and args.clouds != 'simcloud':
        parser.error("--linear-a-surf, --linear-a-top and --linear-power apply to --clouds simcloud only")
    if args.radiation in JAX_PHYSICS:
        try:
            check_cork_options(args.clouds, args.condensation, args.convection_min_layer,
                               args.save_radiation_states, args.radiation)
        except ValueError as error:
            parser.error(str(error))
    if args.start_from is not None:
        args.start_from = os.path.abspath(args.start_from)
    if args.save_radiation_states is not None:
        if args.radiation != 'rrtmg' or args.clouds != 'simcloud':
            parser.error("--save-radiation-states needs --radiation rrtmg and --clouds simcloud")
        if 24 % args.save_every_hours:
            parser.error("--save-every-hours must divide 24")
        args.save_radiation_states = os.path.abspath(args.save_radiation_states)
    run(args.days, args.nx, args.ny, radiation=args.radiation, condensation=args.condensation, clouds=args.clouds,
        topography=args.topography, restart=args.restart, snapshot_hours=args.snapshot_hours,
        convection_min_layer=args.convection_min_layer, damped_levels=args.damped_levels,
        damping_days=args.damping_days, ocean=args.ocean, heat_convergence=args.heat_convergence,
        start_from=args.start_from, save_radiation_states=args.save_radiation_states,
        save_every_hours=args.save_every_hours, save_start_day=args.save_start_day, sst_path=args.sst,
        daily_box=args.daily_box, box_levels=args.box_levels)
