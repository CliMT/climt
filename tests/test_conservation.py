import numpy as np
import pytest
import unyt
from sympl import (
    AdamsBashforth,
    TendencyComponent,
    TendencyStepper,
    get_constant,
    set_backend,
)

import climt
from climt import UnytBackend, UnytTimeDelta


@pytest.fixture(autouse=True)
def _unyt_backend():
    """Run this file's tests under UnytBackend.

    A fixture, not a module-level ``set_backend`` call: pytest imports every
    test file at collection, so a module-level call switches the backend for
    the whole session, and ``conftest.reset_sympl_backend`` then restores to
    it after every test in every other file.
    """
    set_backend(UnytBackend())


class ConservationTestBase(object):
    def get_model_state(self, component):
        state = climt.get_default_state([component])
        return self.modify_state(state)

    def modify_state(self, state):
        return state

    def get_component_instance(self):
        pass

    def get_quantity_forcing(self, state):
        pass

    def get_quantity_amount(self, state):
        pass

    def get_steppable_component(self):
        component = self.get_component_instance()

        if isinstance(component, TendencyComponent):
            return AdamsBashforth(component)
        else:
            return component

    def get_new_state_and_diagnostics(self, state, component, time_step):
        if isinstance(component, TendencyStepper):
            diag, state = component(state, time_step)
            state.update(diag)

            return state
        else:
            diag, new_state = component(state, time_step)
            state.update(new_state)
            state.update(diag)

            return state

    def test_quantity_is_conserved(self):
        component = self.get_steppable_component()
        state = self.get_model_state(component)
        time_step = UnytTimeDelta(seconds=1)

        old_amount = self.get_quantity_amount(state)

        new_state = self.get_new_state_and_diagnostics(state, component, time_step)

        new_amount = self.get_quantity_amount(new_state)

        forcing_amount = (
            self.get_quantity_forcing(new_state) * time_step.total_seconds()
        )

        assert np.isclose(new_amount - old_amount, forcing_amount, rtol=0, atol=1e-3)


def get_pressure_thickness(state):
    return (
        state["air_pressure_on_interface_levels"].to_units("pascal")[:-1]
        - state["air_pressure_on_interface_levels"].to_units("pascal")[1:]
    ).rename(dict(interface_levels="mid_levels"))


def vertical_integral(state, quantity):
    g = get_constant("gravitational_acceleration", "m/s^2")
    dp = get_pressure_thickness(state)

    return np.sum((quantity * dp / g).values)


def get_moist_enthalpy(state):
    Cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
    Lv = get_constant("latent_heat_of_condensation", "J/kg")

    dry_enthalpy = vertical_integral(
        state, Cpd * state["air_temperature"].to_units("degK")
    )

    moisture_enthalpy = 0.0
    if "specific_humidity" in state:
        moisture_enthalpy = vertical_integral(
            state, Lv * state["specific_humidity"].to_units("kg/kg")
        )

    return dry_enthalpy + moisture_enthalpy


def heat_capacity_including_condensible(q):
    Cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
    Cvap = get_constant("heat_capacity_of_vapor_phase", "J/kg/K")

    return Cpd * (1 - q) + Cvap * q


def get_surface_energy_flux(state):
    surf_forcing = 0

    if "upwelling_shortwave_flux_in_air" in state:
        surf_forcing += (
            state["upwelling_shortwave_flux_in_air"].to_units("W/m^2")[0].values
        )

    if "upwelling_longwave_flux_in_air" in state:
        surf_forcing += (
            state["upwelling_longwave_flux_in_air"].to_units("W/m^2")[0].values
        )

    if "downwelling_shortwave_flux_in_air" in state:
        surf_forcing -= (
            state["downwelling_shortwave_flux_in_air"].to_units("W/m^2")[0].values
        )

    if "downwelling_longwave_flux_in_air" in state:
        surf_forcing -= (
            state["downwelling_longwave_flux_in_air"].to_units("W/m^2")[0].values
        )

    if "surface_upward_sensible_heat_flux" in state:
        surf_forcing += (
            state["surface_upward_sensible_heat_flux"].to_units("W/m^2").values
        )

    if "surface_upward_latent_heat_flux" in state:
        surf_forcing += (
            state["surface_upward_latent_heat_flux"].to_units("W/m^2").values
        )

    return surf_forcing


def get_top_of_atmosphere_energy_flux(state):
    toa_forcing = 0

    if "downwelling_shortwave_flux_in_air" in state:
        toa_forcing += (
            state["downwelling_shortwave_flux_in_air"].to_units("W/m^2")[-1].values
        )

    if "upwelling_shortwave_flux_in_air" in state:
        toa_forcing -= (
            state["upwelling_shortwave_flux_in_air"].to_units("W/m^2")[-1].values
        )

    if "upwelling_longwave_flux_in_air" in state:
        toa_forcing -= (
            state["upwelling_longwave_flux_in_air"].to_units("W/m^2")[-1].values
        )

    return toa_forcing


class AtmosphereMoistEnthalpyConservation(ConservationTestBase):
    def get_quantity_amount(self, state):
        return get_moist_enthalpy(state)

    def get_quantity_forcing(self, state):
        return get_surface_energy_flux(state) + get_top_of_atmosphere_energy_flux(state)


class AtmosphereTracerConservation(ConservationTestBase):
    def get_quantity_amount(self, state):
        return vertical_integral(state, state[self.tracer_name])


class SurfaceEnergyConservation(ConservationTestBase):
    def get_quantity_forcing(self, state):
        return -get_surface_energy_flux(state)


class SlabSurfaceConservation(SurfaceEnergyConservation):
    def get_component_instance(self):
        return climt.SlabSurface()

    def get_quantity_amount(self, state):
        C = state["surface_thermal_capacity"].values
        T = state["surface_temperature"].values
        mass = (
            state["surface_material_density"].values
            * state["ocean_mixed_layer_thickness"].values
        )

        return mass * C * T

    def get_quantity_forcing(self, state):
        # SurfaceEnergyConservation accounts for the radiative/sensible/
        # latent terms only. ocean_heat_transport_convergence (the "q-flux")
        # is an additional external energy source that SlabSurface's kernel
        # adds directly into net_heat_flux for non-ice sea columns
        # (_slab_surface_kernel_np: `if sea_mask and not sea_ice_mask:
        # net_heat_flux += ocean_heat_transport[i]`). It must be included
        # here too, or conservation will not close whenever a subclass sets
        # it nonzero.
        forcing = super().get_quantity_forcing(state)

        if "ocean_heat_transport_convergence" in state:
            area_type = np.asarray(state["area_type"].values).astype(str)
            sea_non_ice_mask = area_type == "sea"
            oht = state["ocean_heat_transport_convergence"].to_units("W/m^2").values
            forcing = forcing + np.where(sea_non_ice_mask, oht, 0.0)

        return forcing


#####################
# Start Actual Tests
#####################


class TestRRTMGLongwaveConservation(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.RRTMGLongwave()


class TestRRTMGShortwaveConservation(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.RRTMGShortwave()


class TestRRTMGShortwaveConservationWithClouds(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.RRTMGShortwave()

    def modify_state(self, state):
        state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.03
        state["cloud_area_fraction_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 1.0
        return state


class TestRRTMGShortwaveConservationWithCloudsAndMCICA(
    AtmosphereMoistEnthalpyConservation
):
    def get_component_instance(self):
        return climt.RRTMGShortwave(mcica=True)

    def modify_state(self, state):
        state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.03
        state["cloud_area_fraction_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.5
        return state


class TestRRTMGLongwaveConservationWithClouds(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.RRTMGLongwave()

    def modify_state(self, state):
        state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.03
        state["cloud_area_fraction_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 1.0
        return state


class TestRRTMGLongwaveConservationWithCloudsAndMCICA(
    AtmosphereMoistEnthalpyConservation
):
    def get_component_instance(self):
        return climt.RRTMGLongwave(mcica=True)

    def modify_state(self, state):
        state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.03
        state["cloud_area_fraction_in_atmosphere_layer"].loc[
            dict(mid_levels=slice(4, 8))
        ] = 0.5
        return state


class TestSimplePhysicsDryConservation(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.SimplePhysics(
            boundary_layer=False, use_external_surface_specific_humidity=True
        )

    def modify_state(self, state):
        state["eastward_wind"].values[:] = 3.0
        return state


class TestSimplePhysicsConservation(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.SimplePhysics(boundary_layer=False)

    def modify_state(self, state):
        state["eastward_wind"].values[:] = 3.0
        return state


class TestYSUBoundaryLayerConservation(AtmosphereMoistEnthalpyConservation):
    """c_p T + L q + u^2/2 against the turbulent fluxes at the ground. tests/test_ysu_boundary_layer.py
    has the vapour and the momentum, and longer steps."""

    def get_component_instance(self):
        return climt.YSUBoundaryLayer()

    def modify_state(self, state):
        state["eastward_wind"].values[:] = 20.0
        state["northward_wind"].values[:] = -5.0
        state["air_temperature"].values[:] = 290.0 * (
            state["air_pressure"].values / state["surface_air_pressure"].values) ** 0.25
        state["surface_temperature"].values[:] = 295.0
        state["surface_specific_humidity"].values[:] = 0.015
        return state

    def get_quantity_amount(self, state):
        winds = (state[name].to_units("m s^-1") for name in ("eastward_wind", "northward_wind"))
        return get_moist_enthalpy(state) + sum(vertical_integral(state, 0.5 * wind * wind) for wind in winds)


class TestDryConvectionConservation(AtmosphereMoistEnthalpyConservation):
    def get_component_instance(self):
        return climt.DryConvectiveAdjustment()

    def modify_state(self, state):
        unstable_level = 5
        state["air_temperature"][:unstable_level] += 10 * unyt.Unit("degK")
        state["specific_humidity"][:unstable_level] = 0.05 * unyt.Unit("kg/kg")
        return state

    def get_quantity_amount(self, state):
        return vertical_integral(
            state,
            heat_capacity_including_condensible(state["specific_humidity"]).values
            * state["air_temperature"].values,
        )

    def get_quantity_forcing(self, state):
        return 0


class TestDryConvectionCondensibleConservation(AtmosphereTracerConservation):
    def get_component_instance(self):
        self.tracer_name = "specific_humidity"
        return climt.DryConvectiveAdjustment()

    def modify_state(self, state):
        unstable_level = 5
        state["air_temperature"][:unstable_level] += 10 * unyt.Unit("degK")
        state["specific_humidity"][:unstable_level] = 0.07 * unyt.Unit("kg/kg")
        return state

    def get_quantity_amount(self, state):
        return vertical_integral(state, state["specific_humidity"].to_units("kg/kg"))

    def get_quantity_forcing(self, state):
        return 0


class TestSlabSurfaceOnlySensibleHeat(SlabSurfaceConservation):
    def modify_state(self, state):
        state["surface_upward_sensible_heat_flux"].values[:] = 10.0
        state["ocean_mixed_layer_thickness"].values[:] = 1.0

        return state


class TestSlabSurfaceOnlyLatentHeat(SlabSurfaceConservation):
    def modify_state(self, state):
        state["surface_upward_latent_heat_flux"].values[:] = 40.0
        state["ocean_mixed_layer_thickness"].values[:] = 1.0

        return state


class TestSlabSurfaceOnlyRadiative(SlabSurfaceConservation):
    def modify_state(self, state):
        state["upwelling_shortwave_flux_in_air"].values[:] = 40.0
        state["upwelling_longwave_flux_in_air"].values[:] = 40.0
        state["downwelling_shortwave_flux_in_air"].values[:] = 40.0
        state["downwelling_longwave_flux_in_air"].values[:] = 40.0
        state["ocean_mixed_layer_thickness"].values[:] = 1.0

        return state


class TestSlabSurfaceOnlyOceanHeatTransport(SlabSurfaceConservation):
    # Exercises the q-flux term added in Task 7: default get_default_state
    # area_type is uniformly "sea", so a nonzero
    # ocean_heat_transport_convergence here is added straight into
    # net_heat_flux by the kernel (sea, non-sea-ice branch). The
    # SlabSurfaceConservation.get_quantity_forcing override above accounts
    # for that same term, so this closes exactly like the other
    # single-term SlabSurface conservation tests above.
    def modify_state(self, state):
        state["ocean_heat_transport_convergence"].values[:] = 25.0
        state["ocean_mixed_layer_thickness"].values[:] = 1.0

        return state


class TestBucketTwoLayerWater(ConservationTestBase):
    def get_component_instance(self):
        return climt.BucketHydrology(num_layers=2,
                                     moisture_diffusion_timescale=86400.0)

    def modify_state(self, state):
        state["area_type"].values[:] = "land"
        state["stratiform_precipitation_rate"].values[:] = 0.001
        state["lwe_thickness_of_soil_moisture_content"].values[:] = 0.08
        state["deep_soil_moisture_content"].values[:] = 0.2
        return state

    def get_quantity_amount(self, state):
        return (state["lwe_thickness_of_soil_moisture_content"].to_units("m").values
                + state["deep_soil_moisture_content"].to_units("m").values)

    def get_quantity_forcing(self, state):
        P = (state["convective_precipitation_rate"].to_units("m s^-1").values
             + state["stratiform_precipitation_rate"].to_units("m s^-1").values)
        E = state["evaporation_rate"].to_units("m s^-1").values
        R = state["runoff_rate"].to_units("m s^-1").values
        return P - E - R


class TestSecondBESTEnergy(SurfaceEnergyConservation):
    def get_component_instance(self):
        return climt.SecondBEST()

    def modify_state(self, state):
        # Without water or ice nothing can freeze or melt, so the amount below need
        # not count latent heat. Warmer than freezing, where the soil once lost all
        # its heat above freezing under a net cooling.
        state["area_type"].values[:] = "land"
        state["soil_liquid_water_content"].values[:] = 0.0
        state["soil_ice_content"].values[:] = 0.0
        state["soil_temperature"].values[:] = 290.0
        return state

    def get_quantity_amount(self, state):
        cv = 2.0e6  # density_of_soil (1000) * heat_capacity_of_soil (2000)
        z = state["height_on_soil_interface_levels"].to_units("m").values
        dz = abs(z[1] - z[0]) if z.shape[0] > 1 else 0.5
        T = state["soil_temperature"].to_units("degK").values
        return cv * dz * T.sum(axis=0)


class TestSecondBESTWater(ConservationTestBase):
    def get_component_instance(self):
        return climt.SecondBEST()

    def modify_state(self, state):
        state["area_type"].values[:] = "land"
        state["stratiform_precipitation_rate"].values[:] = 2e-6
        state["convective_precipitation_rate"].values[:] = 100.0       # mm/day
        state["soil_ice_content"].values[:] = 0.1
        state["soil_temperature"].values[:] = 273.0
        return state

    def get_quantity_amount(self, state):
        z = state["height_on_soil_interface_levels"].to_units("m").values
        return abs(z[1] - z[0]) * sum(
            state[name].to_units("m^3/m^3").values.sum(axis=0)
            for name in ("soil_liquid_water_content", "soil_ice_content"))

    def get_quantity_forcing(self, state):
        def rate(name):
            return state[name].to_units("m s^-1").values
        return (rate("convective_precipitation_rate") + rate("stratiform_precipitation_rate")
                - rate("evaporation_rate") - rate("runoff_rate") - rate("subsurface_runoff_rate"))


class IceEnergyConservationBase(ConservationTestBase):
    """Bare ice below freezing, whose heat changes by what crosses its top and its base."""

    def modify_state(self, state):
        state["area_type"].values[:] = self.area_type
        state[self.thickness].values[:] = 3.0
        state["surface_snow_thickness"].values[:] = 0.0
        T = state["snow_and_ice_temperature"].values
        T[:] = np.linspace(262.0, 250.0, T.shape[0]).reshape((-1,) + (1,) * (T.ndim - 1))
        state["downwelling_longwave_flux_in_air"].values[:] = 180.0
        state["upwelling_longwave_flux_in_air"].values[:] = 230.0
        state["surface_upward_sensible_heat_flux"].values[:] = -12.0
        state["surface_upward_latent_heat_flux"].values[:] = 3.0
        return state

    def get_quantity_amount(self, state):
        # each level is the centre of a volume; the first and the last have half of one
        rho = get_constant("density_of_solid_phase_as_ice", "kg/m^3")
        c = get_constant("heat_capacity_of_solid_phase_as_ice", "J/kg/degK")
        T = state["snow_and_ice_temperature"].to_units("degK").values
        return rho * c * 3.0 / (T.shape[0] - 1) * (T.sum(axis=0) - 0.5 * (T[0] + T[-1]))


class TestSeaIceEnergyConservation(IceEnergyConservationBase):
    area_type, thickness = "sea_ice", "sea_ice_thickness"

    def get_component_instance(self):
        return climt.SeaIce()

    def modify_state(self, state):
        state = super().modify_state(state)
        state["heat_flux_into_sea_water_due_to_sea_ice"].values[:] = 8.0
        return state

    def get_quantity_forcing(self, state):
        return -get_surface_energy_flux(state) - \
            state["heat_flux_into_sea_water_due_to_sea_ice"].to_units("W/m^2").values


class TestLandIceEnergyConservation(IceEnergyConservationBase):
    area_type, thickness = "land_ice", "land_ice_thickness"

    def get_component_instance(self):
        return climt.LandIce()

    def modify_state(self, state):
        state = super().modify_state(state)
        # 2 K warmer than the base was: the heat that takes is part of the flux from the ground
        state["soil_surface_temperature"].values[:] = 264.0
        return state

    def get_quantity_forcing(self, state):
        return -get_surface_energy_flux(state) + \
            state["upward_heat_flux_at_ground_level_in_soil"].to_units("W/m^2").values


class TestBulkMicrophysicsConservation(ConservationTestBase):
    """Moist enthalpy: a saturated column with cloud and rain keeps its heat while rain falls and evaporates."""

    def get_component_instance(self):
        return climt.BulkMicrophysics()

    def modify_state(self, state):
        level = np.arange(state["air_temperature"].values.shape[0])
        shape = (-1,) + (1,) * (state["air_temperature"].values.ndim - 1)
        state["air_temperature"].values[:] = (295. - 3. * level).reshape(shape)
        state["specific_humidity"].values[:] = np.where(level % 2, .02, .002).reshape(shape)
        state["cloud_liquid_water_mixing_ratio"].values[:] = 2e-3
        state["mass_fraction_of_liquid_precipitation_in_air"].values[:] = 1e-3
        return state

    def get_quantity_amount(self, state):
        return get_moist_enthalpy(state)

    def get_quantity_forcing(self, state):
        return 0.


class TestBulkMicrophysicsWaterConservation(TestBulkMicrophysicsConservation):
    """Vapour, cloud and rain: the column loses what reaches the ground."""

    def get_quantity_amount(self, state):
        return sum(vertical_integral(state, state[name]) for name in (
            "specific_humidity", "cloud_liquid_water_mixing_ratio", "mass_fraction_of_liquid_precipitation_in_air"))

    def get_quantity_forcing(self, state):
        assert state["precipitation_amount"].values.min() > 0
        return -state["precipitation_amount"].values.sum()              # the step is one second

    def test_quantity_is_conserved(self):
        component = self.get_component_instance()
        state = self.get_model_state(component)
        before = self.get_quantity_amount(state)
        after = self.get_new_state_and_diagnostics(state, component, UnytTimeDelta(seconds=1))
        change = self.get_quantity_amount(after) - before
        assert np.isclose(change, self.get_quantity_forcing(after), rtol=0, atol=1e-12 * before)


class TestTiedtkeForbesCloudsConservation(ConservationTestBase):
    """c_pd T + L_v q - L_f (ice + snow) grows by L_f of the snow that lands: the air has that heat, the ground owes it."""

    def get_component_instance(self):
        return climt.TiedtkeForbesClouds()

    def modify_state(self, state):
        p = state["air_pressure"].values / 1e5
        level = np.arange(p.shape[0]).reshape((-1,) + (1,) * (p.ndim - 1))
        state["air_temperature"].values[:] = np.maximum(271. * p**.19, 210.)
        state["specific_humidity"].values[:] = np.where(level % 2, .004, .002) * p**3.5
        state["cloud_area_fraction_in_atmosphere_layer"].values[:] = .5
        for name in ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio",
                     "mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air"):
            state[name].values[:] = 1e-4 * p
        return state

    def get_quantity_amount(self, state):
        fusion = get_constant("latent_heat_of_fusion", "J/kg")
        return get_moist_enthalpy(state) - fusion * sum(
            vertical_integral(state, state[name]) for name in ("cloud_ice_mixing_ratio", "mass_fraction_of_snow_in_air"))

    def get_quantity_forcing(self, state):
        snow, rain_too = (state[name].values.sum() for name in ("snowfall_amount", "precipitation_amount"))
        assert 0 < snow < rain_too
        return get_constant("latent_heat_of_fusion", "J/kg") * snow     # the step is one second


class TestTiedtkeForbesCloudsWaterConservation(TestTiedtkeForbesCloudsConservation):
    """Vapour and the four species: the column loses what reaches the ground."""

    def get_quantity_amount(self, state):
        return sum(vertical_integral(state, state[name]) for name in (
            "specific_humidity", "cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio",
            "mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air"))

    def get_quantity_forcing(self, state):
        assert state["precipitation_amount"].values.min() > 0
        return -state["precipitation_amount"].values.sum()              # the step is one second

    def test_quantity_is_conserved(self):
        component = self.get_component_instance()
        state = self.get_model_state(component)
        before = self.get_quantity_amount(state)
        after = self.get_new_state_and_diagnostics(state, component, UnytTimeDelta(seconds=1))
        change = self.get_quantity_amount(after) - before
        assert np.isclose(change, self.get_quantity_forcing(after), rtol=0, atol=1e-12 * before)
