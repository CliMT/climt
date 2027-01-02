# (C) Copyright 1988- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#
# Changed for climt, December 2026: the numbers of the module YOECLDP that the ported branches of CLOUDSC read, with the
# values of ECMWF's input.h5 (ecmwf-ifs/dwarf-p-cloudsc, commit f7ba9f85), under names in words. climt's constants
# and saturation curves, at the end, are not ECMWF's. LICENSE-APACHE-2.0 in this folder is the licence.
"""The numbers of ECMWF's cloud scheme, and the constants that a step reads."""
from typing import Any, NamedTuple

import numpy as np
from sympl import get_constant

from ..._core.saturation import _es_ice, _es_liquid, huang_dlnes_ice, huang_dlnes_liquid


class TiedtkeForbesParams(NamedTuple):
    """ECMWF's numbers. Each comment gives ECMWF's name and the unit; water is in kg per kg of air."""
    # what counts as cloud
    least_condensate: Any = 1e-8                        # RLMIN, kg/kg
    least_cover: Any = 1e-8                             # RAMIN
    top_pressure: Any = 100.                            # RCLDTOPP, Pa: layers above are only tidied up
    # liquid and ice, below the melting point
    mixed_phase_range: Any = 23.                        # RTWAT - RTICE, K: liquid to ice over this range
    instant_freezing_depth: Any = 38.                   # RTT - RTHOMO, K: liquid freezes at once below this
    # supersaturation over ice in clear air: e / e_ice = intercept - slope T, and at most that over liquid
    supersaturation_intercept: Any = 2.583              # RKOOP1
    supersaturation_slope: Any = 0.0048116              # RKOOP2, 1/K
    supersaturation_time: Any = 10800.                  # RKOOPTAU, s: in which the cover grows
    # cover
    critical_humidity: Any = 0.8                        # RAMID
    erosion_rate: Any = 3e-6                            # RCLDIFF, 1/s
    convective_erosion_factor: Any = 7.                 # RCLDIFF_CONVI
    # growth of ice at the cost of liquid
    ice_growth_factor: Any = 7.8                        # written in the code
    first_crystal_mass: Any = 1e-12                     # RICEINIT, kg
    cloud_top_cover: Any = 0.01                         # RCLDTOPCF
    cloud_top_growth: Any = 0.1                         # RDEPLIQREFRATE, share of the rate at the top of a cloud
    cloud_top_depth: Any = 500.                         # RDEPLIQREFDEPTH, m
    # fall
    ice_fall_speed: Any = 0.13                          # RVICE, m/s
    rain_fall_speed: Any = 4.                           # RVRAIN, m/s
    snow_fall_speed: Any = 1.                           # RVSNOW, m/s
    least_precipitation_cover: Any = 0.1                # RCOVPMIN
    # snow from ice
    snow_rate: Any = 1e-3                               # RSNOWLIN1, 1/s
    snow_rate_slope: Any = 0.03                         # RSNOWLIN2, 1/K
    snow_threshold: Any = 3e-5                          # RLCRITSNOW, kg/kg in the cloud
    # rain from liquid (Khairoutdinov and Kogan 2000)
    rain_threshold_land: Any = 5.5e-4                   # RCLCRIT_LAND, kg/kg in the cloud
    rain_threshold_sea: Any = 2.5e-4                    # RCLCRIT_SEA
    droplets_land: Any = 300.                           # RCL_KK_cloud_num_land, 1/cm3
    droplets_sea: Any = 50.                             # RCL_KK_cloud_num_sea
    autoconversion_factor: Any = 1350.                  # RCL_KKAau
    autoconversion_water_power: Any = 2.47              # RCL_KKBauq
    autoconversion_droplet_power: Any = -1.79           # RCL_KKBaun
    accretion_factor: Any = 67.                         # RCL_KKAac
    accretion_power: Any = 1.15                         # RCL_KKBac
    # riming, liquid that falling snow collects
    reference_density: Any = 1.                         # RDENSREF, kg/m3
    riming_size_factor: Any = 3.6231880115136998e-06    # RCL_CONST1S
    riming_factor: Any = 90363515.76351073              # RCL_CONST7S
    riming_power: Any = 1.1756666666666666              # RCL_CONST8S
    # melting and freezing
    melting_time: Any = 7200.                           # RTAUMEL, s
    refreezing_time: Any = 7200.                        # RTAUMEL again: rain that had only half melted
    mostly_rain: Any = 0.8                              # written in the code: share of rain above which it freezes slowly
    rain_freezing_factor: Any = 8685252.965082133       # RCL_CONST5R
    rain_freezing_power: Any = -4.8                     # RCL_CONST6R
    rain_freezing_slope: Any = -0.66                    # RCL_FZRAB, 1/K
    rain_size_factor: Any = 4146.902789847063           # RCL_FAC1
    rain_size_power: Any = 0.5555555555555556           # RCL_FAC2
    # evaporation of rain (Abel and Boutle 2012) and of snow (Sundqvist)
    precipitation_humidity: Any = 0.7                   # RPRECRHMAX
    most_humidity_for_rain: Any = 0.8                   # written in the code
    rain_evaporation_factor: Any = 1.382300767579509    # RCL_CONST1R
    ventilation_factor: Any = 2143.2299120517614        # RCL_CONST2R
    ventilation_power: Any = 0.6349999999999998         # RCL_CONST3R
    diffusion_power: Any = -0.20000000000000018         # RCL_CONST4R
    evaporation_resistance_1: Any = 557000000000.       # RCL_CDENOM1
    evaporation_resistance_2: Any = 103000000.          # RCL_CDENOM2
    evaporation_resistance_3: Any = 204.                # RCL_CDENOM3
    snow_evaporation_factor: Any = 5.54725619859993e-05     # RPECONS
    snow_evaporation_flux: Any = 0.00509                # RVRFACTOR


class TiedtkeForbesConstants(NamedTuple):
    """The planet's constants, SI units. ``curves(T, xp)`` gives the saturation vapour pressure over liquid and over ice,
    Pa, and d ln e / dT of both, 1/K; ``xp`` is NumPy or its JAX twin."""
    gravity: float
    r_dry: float
    r_vap: float
    cp_dry: float
    latent_vapour: float
    latent_fusion: float
    melting: float
    curves: Any


# ---- climt's curves and constants ---------------------------------------------------------------------------------

def huang_curves(T, xp):
    """climt's saturation curves of water (Huang 2018) in the form of ``TiedtkeForbesConstants.curves``. As in climt they are held
    at -100 C below that, where their slope is 0."""
    if xp is np:
        over_liquid, over_ice, slope_liquid, slope_ice = _es_liquid, _es_ice, huang_dlnes_liquid, huang_dlnes_ice
    else:
        from ..._core.saturation_jax import (
            huang_dlnes_ice_jax as slope_ice, huang_dlnes_liquid_jax as slope_liquid, huang_es_ice_jax as over_ice,
            huang_es_liquid_jax as over_liquid)
    celsius = T - 273.15
    held = celsius < -100.
    celsius = xp.maximum(celsius, -100.)
    return (over_liquid(celsius), over_ice(celsius),
            xp.where(held, 0., slope_liquid(celsius)), xp.where(held, 0., slope_ice(celsius)))


def tiedtke_forbes_constants():
    """The constants of the loaded planet from sympl's registry, with climt's saturation curves of water."""
    return TiedtkeForbesConstants(
        gravity=float(get_constant("gravitational_acceleration", "m/s^2")),
        r_dry=float(get_constant("gas_constant_of_dry_air", "J/kg/K")),
        r_vap=float(get_constant("gas_constant_of_vapor_phase", "J/kg/K")),
        cp_dry=float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")),
        latent_vapour=float(get_constant("latent_heat_of_condensation", "J/kg")),
        latent_fusion=float(get_constant("latent_heat_of_fusion", "J/kg")),
        melting=float(get_constant("freezing_temperature_of_liquid_phase", "degK")),
        curves=huang_curves)
