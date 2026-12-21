import warnings

import numpy as np
from sympl import (
    Stepper,
    get_constant,
    get_numpy_arrays_with_properties,
    initialize_numpy_arrays_with_properties,
    restore_data_arrays_with_properties,
)
from ..._core.condensibles import require_liquid_condensible
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..surface_layer_diagnostics.drag import ConstantDrag
from ..._core.surface_fluxes import (
    bulk_fluxes,
    lowest_level_air_density,
    lowest_level_wind_speed,
)


class BucketHydrology(Stepper):
    """
    Manages surface energy and moisture balance
    This component assumes that the surface is a slab with some heat capacity and moisture holding capacity.
    Calculates the sensible and latent heat flux, takes precipitation values as input.

    ``surface_evaporation_efficiency(state, timestep=None)`` gives the evaporation
    efficiency beta (a function of the soil moisture alone) without stepping, by the
    function the step uses; ``CoupledSurface.prime`` calls it so that a coupled boundary
    layer's first call sees beta.
    """

    input_properties = {
        "surface_drag_coefficient_for_heat_in_air": {"dims": ["*"], "units": "dimensionless"},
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
        "surface_temperature": {
            "dims": ["*"],
            "units": "degK",
        },
        "surface_material_density": {
            "dims": ["*"],
            "units": "kg m^-3",
        },
        "soil_layer_thickness": {
            "dims": ["*"],
            "units": "m",
        },
        "heat_capacity_of_soil": {
            "dims": ["*"],
            "units": "J kg^-1 degK^-1",
        },
        "lwe_thickness_of_soil_moisture_content": {
            "dims": ["*"],
            "units": "m",
        },
        "convective_precipitation_rate": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "stratiform_precipitation_rate": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "specific_humidity": {
            "dims": ["mid_levels", "*"],
            "units": "kg/kg",
        },
        "surface_specific_humidity": {
            "dims": ["*"],
            "units": "kg/kg",
        },
        "air_temperature": {
            "dims": ["mid_levels", "*"],
            "units": "degK",
        },
        "air_pressure": {
            "dims": ["mid_levels", "*"],
            "units": "Pa",
        },
        "northward_wind": {
            "dims": ["mid_levels", "*"],
            "units": "m s^-1",
        },
        "eastward_wind": {
            "dims": ["mid_levels", "*"],
            "units": "m s^-1",
        },
        "area_type": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    diagnostic_properties = {
        "precipitation_rate": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "surface_upward_latent_heat_flux": {
            "dims": ["*"],
            "units": "W m^-2",
        },
        "surface_upward_sensible_heat_flux": {
            "dims": ["*"],
            "units": "W m^-2",
        },
        "evaporation_rate": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "surface_evaporation_efficiency": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    output_properties = {
        "surface_temperature": {
            "dims": ["*"],
            "units": "degK",
        },
        "lwe_thickness_of_soil_moisture_content": {"dims": ["*"], "units": "m"},
    }

    def __init__(
        self,
        num_layers=1,
        soil_moisture_max=0.15,
        beta_parameter=0.75,
        deep_soil_moisture_max=0.50,
        moisture_diffusion_timescale=None,
        deep_layer_thickness_ratio=10.0,
        deep_drainage_timescale=None,
        diagnostics=None,
        **kwargs,
    ):
        """
        Args:
        num_layers:
            Number of soil moisture layers (1 or 2). With ``num_layers=1``
            (the default), behaviour is unchanged from the single-layer
            bucket model.
        soil_moisture_max:
            The maximum moisture that can be held by the surface_temperature
        beta_parameter:
            A constant value that is used in the beta_factor calculation.
        deep_soil_moisture_max:
            The maximum moisture that can be held by the deep soil layer
            (used only when ``num_layers=2``).
        moisture_diffusion_timescale:
            Timescale governing moisture diffusion between the surface and
            deep soil layers (used only when ``num_layers=2``).
        deep_layer_thickness_ratio:
            Ratio of the deep layer thickness to the surface layer
            thickness (used only when ``num_layers=2``).
        deep_drainage_timescale:
            Timescale governing drainage out of the deep soil layer (used
            only when ``num_layers=2``).
        diagnostics:
            Components that make ``surface_drag_coefficient_for_heat_in_air``,
            run in order on the input state. ``None`` gives
            ``[ConstantDrag()]`` (0.0011, the registry default). With ``[]``
            the drag coefficient is read from the state (for example a
            boundary layer's). The list's outputs are used and not
            reported, so the state keeps the boundary layer's drag coefficient.
        """
        # The bucket holds the condensible as liquid.
        require_liquid_condensible("BucketHydrology")
        if num_layers not in (1, 2):
            raise ValueError("num_layers must be 1 or 2")
        self._num_layers = num_layers
        self._smax = soil_moisture_max
        self._g = beta_parameter
        # The condensible's latent heat, the one the atmosphere's moisture
        # budget uses, so the water leaving the soil is the water it receives.
        self._l = get_constant("latent_heat_of_vaporization", "J kg^-1")
        self._deep_smax = deep_soil_moisture_max
        self._tau_m = moisture_diffusion_timescale
        self._deep_ratio = deep_layer_thickness_ratio
        self._tau_drain = deep_drainage_timescale
        self._warned_no_land = False
        self._diagnostics = [ConstantDrag()] if diagnostics is None else list(diagnostics)
        merged_inputs, _ = merge_diagnostic_properties(
            dict(self.input_properties), self._diagnostics,
            parent_outputs={**self.diagnostic_properties, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES, parent_name="BucketHydrology")
        self.input_properties = merged_inputs

        if num_layers == 2:
            # Instance-level overrides so a num_layers=1 instance retains an
            # interface that is byte-for-byte identical to before this
            # feature existed (no deep-soil inputs/outputs/diagnostics).
            self.input_properties = dict(self.input_properties)
            self.input_properties["deep_soil_moisture_content"] = {
                "dims": ["*"],
                "units": "m",
            }
            self.input_properties["deep_soil_temperature"] = {
                "dims": ["*"],
                "units": "degK",
            }

            self.output_properties = dict(self.output_properties)
            self.output_properties["deep_soil_moisture_content"] = {
                "dims": ["*"],
                "units": "m",
            }
            self.output_properties["deep_soil_temperature"] = {
                "dims": ["*"],
                "units": "degK",
            }

            self.diagnostic_properties = dict(self.diagnostic_properties)
            self.diagnostic_properties["runoff_rate"] = {
                "dims": ["*"],
                "units": "m s^-1",
            }
            self.diagnostic_properties["deep_soil_moisture_fraction"] = {
                "dims": ["*"],
                "units": "dimensionless",
            }

        super(BucketHydrology, self).__init__(**kwargs)

    def _evaporation_efficiency(self, soil_moisture, is_land):
        """beta: the one place it is computed. Evaporative stress (beta < 1) applies
        only on dry land; sea and land_ice evaporate at the potential rate (beta = 1)."""
        beta_factor = np.ones(soil_moisture.shape)
        mask = is_land & (soil_moisture <= self._g * self._smax)
        beta_factor[mask] = soil_moisture[mask] / (self._g * self._smax)
        return beta_factor

    def surface_evaporation_efficiency(self, state, timestep=None):
        """``surface_evaporation_efficiency`` (beta) of ``state``, without stepping: the
        function ``array_call`` uses. ``CoupledSurface.prime`` calls it so that a coupled
        boundary layer's first call sees the bucket's beta and not the registry default
        of 1. It depends on the soil moisture alone, so ``timestep`` is unused. Returns a
        quantity on the dims of ``area_type``."""
        name = "surface_evaporation_efficiency"
        needed = {key: self.input_properties[key] for key in (
            "lwe_thickness_of_soil_moisture_content", "area_type")}
        raw = get_numpy_arrays_with_properties(state, needed)
        beta = self._evaporation_efficiency(
            raw["lwe_thickness_of_soil_moisture_content"],
            np.asarray(raw["area_type"]).astype(str) == "land")
        props = {name: {"dims": ["*"], "units": "dimensionless"}}
        return restore_data_arrays_with_properties(
            {name: beta}, props, state, needed)[name]

    def array_call(self, state, timestep):
        """
        Calculates sensible and latent heat flux and returns
        surface temperature and soil moisture after timestep.
        """

        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties
        )

        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties
        )

        wind_speed = lowest_level_wind_speed(
            state["northward_wind"][0], state["eastward_wind"][0]
        )

        # Air density at the lowest model level from the ideal gas law, as in
        # SecondBEST. The bulk aerodynamic formulae are mass fluxes, so every
        # flux carries this factor.
        air_density = lowest_level_air_density(
            state["air_pressure"][0], state["air_temperature"][0]
        )

        list_out = run_diagnostics(self._diagnostics, state)
        source = list_out if "surface_drag_coefficient_for_heat_in_air" in list_out else state
        drag = np.asarray(source["surface_drag_coefficient_for_heat_in_air"])

        precipitation_rate = (
            state["convective_precipitation_rate"]
            + state["stratiform_precipitation_rate"]
        )
        diagnostics["precipitation_rate"] = precipitation_rate

        soil_moisture = state["lwe_thickness_of_soil_moisture_content"]
        area = np.asarray(state["area_type"]).astype(str)
        is_land = area == "land"
        if not is_land.any() and not self._warned_no_land:
            # get_default_state sets area_type to 'sea' everywhere, so a state
            # built without a land mask leaves the bucket frozen.
            warnings.warn(
                "BucketHydrology found no column with area_type == 'land'; "
                "it steps soil moisture and surface temperature only on land, "
                "so they will not change. Set state['area_type'] to 'land' "
                "where the bucket should act.",
                UserWarning,
                stacklevel=2,
            )
            self._warned_no_land = True

        beta_factor = self._evaporation_efficiency(soil_moisture, is_land)
        diagnostics["surface_evaporation_efficiency"] = beta_factor

        # Mass flux beta * rho * C * |v| * (qs - q), kg m^-2 s^-1, reported
        # and budgeted as a liquid-water-equivalent depth rate, m s^-1.
        fluxes = bulk_fluxes(
            wind_speed,
            state["surface_temperature"],
            state["air_temperature"][0],
            state["surface_specific_humidity"],
            state["specific_humidity"][0],
            air_density,
            bulk_coefficient=drag,
            latent_heat=self._l,
            beta=beta_factor,
        )
        evaporation_rate = fluxes["evaporation_rate"]
        diagnostics["evaporation_rate"] = evaporation_rate

        surface_upward_latent_heat_flux = fluxes["latent_heat_flux"]
        surface_upward_sensible_heat_flux = fluxes["sensible_heat_flux"]
        diagnostics["surface_upward_sensible_heat_flux"] = (
            surface_upward_sensible_heat_flux
        )
        diagnostics["surface_upward_latent_heat_flux"] = surface_upward_latent_heat_flux

        net_heat_flux = (
            state["downwelling_shortwave_flux_in_air"][:, 0]
            + state["downwelling_longwave_flux_in_air"][:, 0]
            - state["upwelling_shortwave_flux_in_air"][:, 0]
            - state["upwelling_longwave_flux_in_air"][:, 0]
            - surface_upward_sensible_heat_flux
            - surface_upward_latent_heat_flux
        )

        # float() strips any unit wrapper (e.g. under UnytBackend,
        # UnytTimeDelta.total_seconds() returns a unyt_quantity with
        # units 's'); raw_state arrays passed into array_call are always
        # plain unitless floats, so dt must be too.
        dt = float(timestep.total_seconds())

        if self._num_layers == 1:
            soil_moisture_tendency = np.zeros(soil_moisture.shape)
            mask = np.logical_or(
                soil_moisture < self._smax, precipitation_rate <= evaporation_rate
            )
            soil_moisture_tendency[mask] = (
                precipitation_rate[mask] - evaporation_rate[mask]
            )

            mass_surface_slab = (
                state["surface_material_density"] * state["soil_layer_thickness"]
            )
            heat_capacity_surface = mass_surface_slab * state["heat_capacity_of_soil"]

            T_s_updated = state["surface_temperature"] + (
                net_heat_flux / heat_capacity_surface * dt
            )
            w_s_updated = np.minimum(
                soil_moisture + (soil_moisture_tendency * dt),
                self._smax,
            )
            new_state["surface_temperature"] = np.where(
                is_land, T_s_updated, state["surface_temperature"]
            )
            new_state["lwe_thickness_of_soil_moisture_content"] = np.where(
                is_land, w_s_updated, soil_moisture
            )

        elif self._num_layers == 2:
            w_s = soil_moisture
            w_d = state["deep_soil_moisture_content"]
            S_s, S_d = self._smax, self._deep_smax
            tau_m = self._tau_m if self._tau_m is not None else 5 * 86400.0

            # shallow<->deep exchange toward equal relative saturation.
            # evaporation_rate above already uses the shallow-wetness beta
            # limiter, identical to the num_layers=1 branch.
            F_sd = (w_s / S_s - w_d / S_d) * (0.5 * (S_s + S_d)) / tau_m
            # optional deep drainage
            D = (w_d / self._tau_drain) if self._tau_drain is not None else 0.0

            w_s_new = w_s + (precipitation_rate - evaporation_rate - F_sd) * dt
            w_d_new = w_d + (F_sd - D) * dt

            # runoff from overflow of either layer
            over_s = np.maximum(w_s_new - S_s, 0.0)
            over_d = np.maximum(w_d_new - S_d, 0.0)
            runoff = (over_s + over_d) / dt
            w_s_new = np.clip(w_s_new - over_s, 0.0, S_s)
            w_d_new = np.clip(w_d_new - over_d, 0.0, S_d)

            w_s_new = np.where(is_land, w_s_new, w_s)
            w_d_new = np.where(is_land, w_d_new, w_d)
            runoff = np.where(is_land, runoff, 0.0)

            diagnostics["runoff_rate"] = runoff
            diagnostics["deep_soil_moisture_fraction"] = w_d_new / S_d

            # thermal: shallow (skin) + deep store coupled by conduction
            k_soil = 2.0  # W/m/degK; documented constant
            dz_s = state["soil_layer_thickness"]
            dz_d = self._deep_ratio * dz_s
            C_s = (
                state["surface_material_density"] * dz_s
                * state["heat_capacity_of_soil"]
            )
            C_d = (
                state["surface_material_density"] * dz_d
                * state["heat_capacity_of_soil"]
            )
            T_s = state["surface_temperature"]
            T_d = state["deep_soil_temperature"]
            G_sd = k_soil * (T_s - T_d) / (0.5 * (dz_s + dz_d))
            # net_heat_flux computed above from radiation - SHF - LHF
            new_state["surface_temperature"] = np.where(
                is_land, T_s + (net_heat_flux - G_sd) / C_s * dt, T_s
            )
            new_state["deep_soil_temperature"] = np.where(
                is_land, T_d + G_sd / C_d * dt, T_d
            )
            new_state["lwe_thickness_of_soil_moisture_content"] = w_s_new
            new_state["deep_soil_moisture_content"] = w_d_new

        return diagnostics, new_state
