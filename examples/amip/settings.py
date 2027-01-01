"""Values shared by the two Earth AMIP drivers.

``examples/amip/run.py`` (JAX) and ``examples/simcloud_test/amip_runs.py``
(sympl; RRTMG, or this driver's CORK physics) both import these, so that each value is stated once. This
module imports nothing but the standard library.
"""
from datetime import timedelta

SOLAR_CONSTANT = 1361.0      # W m^-2, the CERES-era value

# 1991-2020 means of NOAA GML global means (the SST climatology's period), as
# mole fractions. CO2 and CH4: mean of the 30 annual global means. N2O, CFC-11,
# CFC-12, CCl4: mean of the 360 monthly global means (Global column) of the
# HATS combined files. HCFC-22 has no global-mean product: the monthly means
# of the 12 HATS background flask sites (8 NH, 4 SH; the sites of the combined
# files) are averaged per hemisphere, the hemispheres averaged, and the annual
# means over 1992-2020 averaged (the flask record starts in 1992).
GAS_MOLE_FRACTIONS = {
    'mole_fraction_of_carbon_dioxide_in_air': 380.9e-6,
    'mole_fraction_of_methane_in_air': 1789.7e-9,
    'mole_fraction_of_nitrous_oxide_in_air': 319.9e-9,
    'mole_fraction_of_cfc11_in_air': 247.9e-12,
    'mole_fraction_of_cfc12_in_air': 525.0e-12,
    'mole_fraction_of_cfc22_in_air': 178.7e-12,
    'mole_fraction_of_carbon_tetrachloride_in_air': 93.3e-12,
}
GAS_SOURCES = {
    'mole_fraction_of_carbon_dioxide_in_air': 'https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_annmean_gl.txt',
    'mole_fraction_of_methane_in_air': 'https://gml.noaa.gov/webdata/ccgg/trends/ch4/ch4_annmean_gl.txt',
    'mole_fraction_of_nitrous_oxide_in_air': 'https://gml.noaa.gov/aftp/data/hats/n2o/combined/HATS_global_N2O.txt',
    'mole_fraction_of_cfc11_in_air': 'https://gml.noaa.gov/aftp/data/hats/cfcs/cfc11/combined/HATS_global_F11.txt',
    'mole_fraction_of_cfc12_in_air': 'https://gml.noaa.gov/aftp/data/hats/cfcs/cfc12/combined/HATS_global_F12.txt',
    'mole_fraction_of_cfc22_in_air': 'https://gml.noaa.gov/aftp/data/hats/hcfcs/hcfc22/flasks/HCFC22_GCMS_flask.txt',
    'mole_fraction_of_carbon_tetrachloride_in_air':
        'https://gml.noaa.gov/aftp/data/hats/solvents/CCl4/combined/HATS_global_CCl4.txt',
}

RADIATION_TIME_STEP = timedelta(hours=1)    # the radiation runs this often

SOIL_MOISTURE_MAX = 0.15     # m, BucketHydrology's default bucket size
SOIL_LAYER_THICKNESS = 1.0   # m; climt's default of 50 m stores dry-season heat for weeks (notes, finding 6)
# With --land second-best (run.py): climt has no global map of soil types.
SOIL_TYPE = "clay"
SOIL_LEVELS = 20             # over 2 m, so 0.1 m each: thin enough for a daily cycle
INITIAL_SOIL_SATURATION = 0.5    # share of the pores
ALBEDO_VALUES = {'sea': 0.07, 'land': 0.20, 'land_ice': 0.60}

# The least wind the surface heat and moisture fluxes use, m s^-1. In calm air the ice skin
# is unstable, since the emitted longwave is held between radiation calls (sea_land_ice.qmd).
MINIMUM_WIND_SPEED = 2.0

# The atmosphere's mass (Earth: ~985 hPa). amip_runs.py sets it as climt's
# reference_air_pressure, at which the Fortran dycore holds the global-mean surface
# pressure, water vapour included (its mass fixer means to hold the dry pressure, but
# takes the water from its own physics, which climt does not run, so as zero).
# The JAX dynamics do not: they keep the initial state's dry mass, so run.py
# scales the initial surface pressure to this global mean (water vapour included).
# As the air moistens, JAX's surface pressure rises by the weight of the vapour
# (25 kg m^-2: 2.5 hPa) and the Fortran run's dry mass falls by it.
REFERENCE_SURFACE_PRESSURE = 98500.0   # Pa
INITIAL_SURFACE_TEMPERATURE = 288.0    # K
INITIAL_SPECIFIC_HUMIDITY = 0.001      # kg/kg
# Lowest level Emanuel convection starts parcels from (1 = bottom layer). From the
# ~4 hPa bottom layer it oscillates with the boundary layer and blows up (finding 9).
CONVECTION_MIN_LAYER = 3
# Rayleigh damping of the winds in the top levels of the dycore. Five levels nearly
# erase the winter vortex, and a 2-day timescale leaves the southern one far too weak; with no
# damping the winds run away.
DAMPED_LEVELS = 2
DAMPING_DAYS = 10.0
HOSKINS_FACTOR_AT_TRUNCATION = 0.1   # topography filter: damping of the highest wavenumber kept

# SimCloud in every run, with either radiation. A layer is cloudy above the relative humidity
# 1 - 1/a, with a = linear_a_surf at the surface, tending to linear_a_top aloft, the faster the
# larger linear_power: fitted to GOCCP cloud amounts, 60S-60N. qcl_val (g/kg) sets how much water
# the cloud holds: tuned with RRTMG so that the net cloud radiative effect over sea, 45S-45N,
# matches CERES (-20.9 W m^-2). Interpolated between two 13-month runs of amip_runs.py:
# 0.062 gave -19.8 and 0.088 gave -27.9.
SIMCLOUD_CRITICAL_HUMIDITY = {'linear_a_surf': 2.377, 'linear_a_top': 7.78, 'linear_power': 14.08}
SIMCLOUD_QCL_VAL = 0.0655
