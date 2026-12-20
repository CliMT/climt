"""Parameters of the thickness-distribution sea ice.

Physical constants are not set here: each such field defaults to climt's
constant registry (``sympl.get_constant``), read when the instance is created,
so ``sympl.set_constant`` before building the parameters changes them. Scheme
parameters (albedos, diffusivity, layer depths, ...) keep their own defaults.
"""
from dataclasses import dataclass, field
from typing import Optional

from sympl import get_constant


def _registry(name, units):
    """A field whose default is the registry's ``name`` in ``units`` at creation."""
    return field(default_factory=lambda: get_constant(name, units))


@dataclass(frozen=True)
class SeaIceParameters:
    # Physical constants, from the registry.
    freezing_temperature: float = _registry("freezing_temperature_of_sea_water", "degK")
    melting_temperature: float = _registry("freezing_temperature_of_liquid_phase", "degK")
    ice_density: float = _registry("density_of_solid_phase_as_ice", "kg m^-3")
    snow_density: float = _registry("density_of_snow_on_sea_ice", "kg m^-3")
    sea_water_density: float = _registry("density_of_sea_water", "kg m^-3")
    sea_water_heat_capacity: float = _registry("heat_capacity_of_sea_water", "J kg^-1 K^-1")
    liquid_water_density: float = _registry("density_of_liquid_water", "kg m^-3")
    ice_conductivity: float = _registry("thermal_conductivity_of_solid_phase_as_ice",
                                        "W m^-1 K^-1")
    snow_conductivity: float = _registry("thermal_conductivity_of_snow_on_sea_ice",
                                         "W m^-1 K^-1")
    latent_heat_of_fusion: float = _registry("latent_heat_of_fusion", "J kg^-1")
    # Scheme parameters.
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
    #: K; None (default) is ``melting_temperature``.
    snowfall_temperature: Optional[float] = None
    albedo_scheme: str = "b26"                    # "b26" or "tmw23"

    def __post_init__(self):
        if self.snowfall_temperature is None:
            object.__setattr__(self, "snowfall_temperature", self.melting_temperature)
