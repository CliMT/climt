import numpy as np
from sympl import Stepper

from ..._core.condensibles import require_liquid_condensible
from ..._core.ice_column import (
    check_height,
    flux_corrections,
    level_heights,
    read_ice_constants,
    step_snow_and_ice,
    surface_heat_flux,
)
from ..._core.jax_support import array_namespace
from ..._core.surface_fluxes import (
    LATENT_FLUX_CORRECTION,
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION,
    SENSIBLE_FLUX_DERIVATIVE,
)


class LandIce(Stepper):
    """
    1-D thermodynamic snow/ice model over ``area_type in ("land_ice", "land")``
    cells (snow-on-land, including land glacier/ice-sheet columns).

    The levels of ``snow_and_ice_temperature`` are the centres of volumes, the
    first (at the base) and the last (the skin) with half of one, and climt-fv
    steps the heat between them (:func:`climt._core.ice_column.ice_step`). The
    column's heat changes by the surface flux, the flux from the ground and the
    melt at the top, to round-off, in a step that does not change the thickness.

    - The base is held at ``soil_surface_temperature``. The flux from the ground,
      ``upward_heat_flux_at_ground_level_in_soil``, includes the heat that brings
      the base's half volume to that temperature: a jump of 1 K under 1 m of ice
      in 10 levels takes 60 W m^-2 for half an hour. Nothing in climt takes that
      heat from the ground: ``SlabSurface`` reads the field, but steps no land
      ice, and ``soil_surface_temperature`` stays what the state says.
    - What melts takes the snow first and then ``land_ice_thickness``; neither
      falls below zero.
    - The three albedos (snow, bare ice, melting) are constructor arguments.

    **Not conserved: a step that changes the thickness.** The levels are then
    stretched over the new depth, and a layer is all snow or all ice. Over a day
    of melting under 300 W m^-2, 3 m of bare ice (255 K at the base) make about
    16 W m^-2 of heat; 1 m of ice under 0.3 m of snow lose 135 W m^-2 with 10
    levels and 3 with 40, as layers turn from snow into ice.

    Runs on JAX when any state value is a ``jax.Array`` (64-bit required);
    ``area_type`` stays a NumPy string array, and the constants are those at
    construction. The check against ``maximum_snow_ice_height`` then runs only
    on a concrete state, not inside ``jit``.
    """

    has_jax_kernel = True

    input_properties = {
        "downwelling_longwave_flux_in_air": {
            "dims": ["*", "interface_levels"],
            "units": "W m^-2",
        },
        "downwelling_shortwave_flux_in_air": {
            "dims": ["*", "interface_levels"],
            "units": "W m^-2",
        },
        "upwelling_longwave_flux_in_air": {
            "dims": ["*", "interface_levels"],
            "units": "W m^-2",
        },
        "upwelling_shortwave_flux_in_air": {
            "dims": ["*", "interface_levels"],
            "units": "W m^-2",
        },
        "surface_upward_latent_heat_flux": {
            "dims": ["*"],
            "units": "W m^-2",
        },
        "surface_upward_sensible_heat_flux": {
            "dims": ["*"],
            "units": "W m^-2",
        },
        "land_ice_thickness": {
            "dims": ["*"],
            "units": "m",
        },
        "surface_snow_thickness": {
            "dims": ["*"],
            "units": "m",
        },
        "area_type": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "snow_and_ice_temperature": {
            "dims": ["ice_interface_levels", "*"],
            "units": "degK",
        },
        "soil_surface_temperature": {
            "dims": ["*"],
            "units": "degK",
        },
        "height_on_ice_interface_levels": {
            "dims": ["ice_interface_levels", "*"],
            "units": "m",
        },
    }

    output_properties = {
        "land_ice_thickness": {
            "dims": ["*"],
            "units": "m",
        },
        "surface_snow_thickness": {
            "dims": ["*"],
            "units": "m",
        },
        "surface_temperature": {
            "dims": ["*"],
            "units": "degK",
        },
        "snow_and_ice_temperature": {
            "dims": ["ice_interface_levels", "*"],
            "units": "degK",
        },
        "height_on_ice_interface_levels": {
            "dims": ["ice_interface_levels", "*"],
            "units": "m",
        },
    }

    diagnostic_properties = {
        "upward_heat_flux_at_ground_level_in_soil": {
            "dims": ["*"],
            "units": "W m^-2",
        },
        "surface_albedo_for_direct_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_direct_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def __init__(
        self,
        maximum_snow_ice_height=10,
        albedo_snow=0.8,
        albedo_ice=0.6,
        albedo_melt=0.2,
        implicit_surface_flux=False,
        **kwargs
    ):
        """
        Args:
            maximum_snow_ice_height (float):
                The maximum combined height of snow and ice handled by the
                model in :math:`m`.
            albedo_snow (float):
                Surface albedo used when snow is present on top of the ice
                or bare land.
            albedo_ice (float):
                Surface albedo used for bare (snow-free) land ice.
            albedo_melt (float):
                Surface albedo used when the surface is actively melting.
            implicit_surface_flux (bool):
                Take the inputs ``surface_upward_sensible_heat_flux_derivative``
                and ``surface_upward_latent_heat_flux_derivative`` (their sum
                beta, W m^-2 K^-1) and couple the skin implicitly: the given
                turbulent fluxes are taken at the column's old top temperature
                T0 and applied as ``flux - beta (T_top_new - T0)``, solved with
                the column, and report the corrections
                ``surface_upward_sensible_heat_flux_correction`` and
                ``surface_upward_latent_heat_flux_correction`` (W m^-2, upward
                positive, ``d (T_top_new - T0)`` for each derivative d, with
                ``T_top_new`` the top temperature the flux was solved at, before
                any melt adjustment; 0 on cells it does not step). The caller must give the atmosphere the same
                corrected fluxes (``LandIceSurface(implicit_fluxes=True)``
                does). False: the fluxes are applied as given, which is
                unstable once ``beta dz / k > 1``.
                On coupled cells nothing writes ``evaporation_rate``: take P - E from the
                given latent flux. These
                components have no sublimation mass term, so neither the given latent
                flux nor its correction is taken from the ice or snow mass; the
                correction's water reaches the air through the flux ``CoupledSurface`` returns.
        """
        # Melting to liquid at a fixed freezing point needs a liquid phase.
        require_liquid_condensible("LandIce")
        self._max_height = maximum_snow_ice_height
        self._albedo_snow = albedo_snow
        self._albedo_ice = albedo_ice
        self._albedo_melt = albedo_melt
        self._epsilon = 1e-5
        self._implicit = bool(implicit_surface_flux)
        if self._implicit:
            self.input_properties = dict(type(self).input_properties)
            self.input_properties[SENSIBLE_FLUX_DERIVATIVE] = {
                "dims": ["*"], "units": "W m^-2 K^-1"}
            self.input_properties[LATENT_FLUX_DERIVATIVE] = {
                "dims": ["*"], "units": "W m^-2 K^-1"}
            self.diagnostic_properties = dict(type(self).diagnostic_properties)
            self.diagnostic_properties[SENSIBLE_FLUX_CORRECTION] = {
                "dims": ["*"], "units": "W m^-2"}
            self.diagnostic_properties[LATENT_FLUX_CORRECTION] = {
                "dims": ["*"], "units": "W m^-2"}
        self._constants = read_ice_constants()
        super(LandIce, self).__init__(**kwargs)

    def array_call(self, raw_state, timestep):
        xp = array_namespace(*raw_state.values())
        if xp is np:
            self._constants = read_ice_constants()
        # A plain float: UnytTimeDelta's total_seconds() has units.
        dt = float(timestep.total_seconds())
        ice, snow = (xp.asarray(raw_state[name]) for name in ("land_ice_thickness", "surface_snow_thickness"))
        # area_type stays a NumPy array of strings.
        area_type = np.asarray(raw_state["area_type"]).astype(str)
        is_land = (area_type == "land_ice") | (area_type == "land")
        check_height(is_land, ice + snow, self._max_height)
        active = is_land & (ice + snow >= self._epsilon)

        flux, coefficient = surface_heat_flux(raw_state, self._implicit)
        T, heights = raw_state["snow_and_ice_temperature"], raw_state["height_on_ice_interface_levels"]
        new = step_snow_and_ice(
            active, T, ice, snow, flux, coefficient, self._constants, dt,
            base_temperature=raw_state["soil_surface_temperature"])

        # Other columns keep what they had, and their diagnostics are 0.
        new_ice = xp.where(active, xp.maximum(ice - new.ice_melt, 0.0), ice)
        new_snow = xp.where(active, new.snow, snow)
        new_T = xp.where(active, new.T, T)
        outputs = {
            "land_ice_thickness": new_ice,
            "surface_snow_thickness": new_snow,
            "snow_and_ice_temperature": new_T,
            "surface_temperature": xp.array(new_T[-1]),
            "height_on_ice_interface_levels": xp.where(
                active, level_heights(new_ice + new_snow, heights.shape[0]), heights),
        }
        albedo = xp.where(active, xp.where(
            new.melting, self._albedo_melt, xp.where(new_snow > 0, self._albedo_snow, self._albedo_ice)), 0.0)
        diagnostics = {
            "upward_heat_flux_at_ground_level_in_soil": xp.where(active, new.base_flux, 0.0),
            "surface_albedo_for_direct_shortwave": albedo,
            "surface_albedo_for_diffuse_shortwave": xp.array(albedo),
            "surface_albedo_for_direct_near_infrared": xp.array(albedo),
            "surface_albedo_for_diffuse_near_infrared": xp.array(albedo),
        }
        if self._implicit:
            diagnostics.update(flux_corrections(active, raw_state, new.top_change))
        return diagnostics, outputs
