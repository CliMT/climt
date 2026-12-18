"""Parameters of the thickness-distribution sea ice."""
from dataclasses import dataclass


@dataclass(frozen=True)
class SeaIceParameters:
    freezing_temperature: float = 271.35          # K
    melting_temperature: float = 273.15           # K
    ice_density: float = 917.0                    # kg m-3
    snow_density: float = 300.0
    sea_water_density: float = 1026.0
    sea_water_heat_capacity: float = 3994.0       # J kg-1 K-1
    liquid_water_density: float = 1000.0
    ice_conductivity: float = 2.17                # W m-1 K-1
    snow_conductivity: float = 0.31
    latent_heat_of_fusion: float = 3.34e5         # J kg-1
    latent_heat_of_vaporization: float = 2.26e6
    bulk_coefficient: float = 0.0011
    thickness_diffusivity: float = 5.625e-8       # m2 s-1
    frazil_thickness: float = 0.10                # m
    ice_ocean_heat_transfer: float = 0.0057
    minimum_friction_velocity: float = 5e-4       # m s-1
    mixed_layer_depth: float = 50.0               # m
    deep_layer_depth: float = 150.0
    open_water_albedo: float = 0.07
    bare_ice_albedo_visible: float = 0.65
    bare_ice_albedo_near_infrared: float = 0.31
    ice_albedo_thickness_scale: float = 0.3       # m
    snow_albedo_visible: float = 0.95
    snow_albedo_near_infrared: float = 0.56
    snow_cover_depth: float = 0.05                # m
    visible_fraction: float = 0.49
    minimum_thickness: float = 1e-3               # m
    minimum_area: float = 1e-12
    snowfall_temperature: float = 273.15          # K
    albedo_scheme: str = "b26"                    # "b26" or "tmw23"
