import numpy as np
from sympl import Stepper, get_constant, initialize_numpy_arrays_with_properties

from ..._core.condensibles import get_condensible_constants, require_liquid_condensible
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.saturation import huang_q_sat, saturation_params
from ..._core.surface_fluxes import (
    AIR_HUMIDITY_RESPONSE,
    AIR_TEMPERATURE_RESPONSE,
    bulk_conductance,
    bulk_flux_derivatives,
    bulk_fluxes,
    lowest_level_air_density,
    lowest_level_wind_speed,
)
from ..bare_soil_albedo import BareSoilAlbedo
from ..soil_properties import SoilProperties, _to_str_array
from ..surface_layer_diagnostics import SurfaceLayerDrag
from .kernels import (
    _best_subsurface_step,
    evaporation_efficiency,
    limited_evaporation_efficiency,
    soil_water_step,
    take_evaporation,
)

_KNOWN_SOIL_TYPE = "clay"   # stands in for the soil_type of cells SecondBEST does not own
AIR_RESPONSE = "air_response_resistance_to_surface_flux"
DQSAT_STEP = 0.01   # K, half-width of the centred difference of the saturation humidity

_OWN_INPUT_PROPERTIES = {
    "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
    "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
    "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
    "downwelling_shortwave_flux_in_air": {"dims": ["*", "interface_levels"], "units": "W m^-2"},
    "downwelling_longwave_flux_in_air": {"dims": ["*", "interface_levels"], "units": "W m^-2"},
    "upwelling_shortwave_flux_in_air": {"dims": ["*", "interface_levels"], "units": "W m^-2"},
    "upwelling_longwave_flux_in_air": {"dims": ["*", "interface_levels"], "units": "W m^-2"},
    "area_type": {"dims": ["*"], "units": "dimensionless"},
    "surface_temperature": {"dims": ["*"], "units": "degK"},
    "surface_air_pressure": {"dims": ["*"], "units": "Pa"},
    "soil_temperature": {"dims": ["soil_interface_levels", "*"], "units": "degK"},
    "soil_liquid_water_content": {"dims": ["soil_interface_levels", "*"], "units": "m^3/m^3"},
    "soil_ice_content": {"dims": ["soil_interface_levels", "*"], "units": "m^3/m^3"},
    "surface_snow_thickness": {"dims": ["*"], "units": "m"},
    "height_on_soil_interface_levels": {"dims": ["soil_interface_levels", "*"], "units": "m"},
    "surface_drag_coefficient_for_heat_in_air": {"dims": ["*"], "units": "dimensionless"},
    "surface_drag_coefficient_for_momentum_in_air": {"dims": ["*"], "units": "dimensionless"},
    "soil_porosity": {"dims": ["*"], "units": "dimensionless"},
    "soil_water_retention_exponent": {"dims": ["*"], "units": "dimensionless"},
    "soil_hydraulic_conductivity_at_saturation": {"dims": ["*"], "units": "m s^-1"},
    "soil_suction_at_saturation": {"dims": ["*"], "units": "Pa"},
    "thermal_conductivity_of_soil": {"dims": ["*"], "units": "W m^-1 K^-1"},
    "density_of_soil": {"dims": ["*"], "units": "kg m^-3"},
    "heat_capacity_of_soil": {"dims": ["*"], "units": "J kg^-1 degK^-1"},
}

_OWN_DIAGNOSTIC_PROPERTIES = {
    "surface_upward_sensible_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    "surface_upward_latent_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    "evaporation_rate": {"dims": ["*"], "units": "m s^-1"},
    "surface_evaporation_efficiency": {"dims": ["*"], "units": "dimensionless"},
}

SOIL_WATER = ("prognostic", "fixed")
RAIN = ("convective_precipitation_rate", "stratiform_precipitation_rate")
_WATER_DIAGNOSTIC_PROPERTIES = {
    "runoff_rate": {"dims": ["*"], "units": "m s^-1"},
    "subsurface_runoff_rate": {"dims": ["*"], "units": "m s^-1"},
}


class SecondBEST(Stepper):
    """Intermediate-complexity BEST bare-soil land surface model.

    Owns grid cells with ``area_type == "land"`` only; all other cells pass
    their prognostics through unchanged (the list also runs there, with a known
    ``soil_type`` in place of theirs, and its results are discarded). Its own diagnostics (the fluxes and the
    evaporation rate) are zero there; the quantities of the ``diagnostics``
    list (roughness, albedos, drag, soil properties) are NaN there, so a
    component that reads them off land fails loudly instead of using zero.

    Runs a user-supplied list of ``DiagnosticComponent`` instances
    (``diagnostics``; default ``[SoilProperties(), SurfaceLayerDrag(),
    BareSoilAlbedo()]``) before computing bulk surface fluxes via
    ``climt._core.surface_fluxes`` with BEST Section 8 evaporation efficiency
    and stepping the subsurface column implicitly (with explicit freeze/melt).
    Any required drag or soil field not produced by ``diagnostics`` is read
    from the model state.

    With ``air_response=True`` (needs ``implicit_surface_flux=True``) the state's
    ``air_response_resistance_to_surface_flux`` R, reported by a boundary layer built with
    ``report_air_response=True``, enters the fluxes and their derivatives of the skin solve
    as a resistance in series (``bulk_fluxes(..., air_response=R)``): the skin is implicit
    in the air's response too. beta is computed as before (from the potential evaporation
    without R), so no water comes from a dry soil whatever R. False (the default): R is not
    an input.

    Inside ``CoupledSurface`` the wrapper keeps the state's ``surface_evaporation_efficiency``
    (1.0 by default) on cells SecondBEST does not own.

    ``soil_water="prognostic"`` (the default) gives the soil a water budget. Rain
    (``convective_precipitation_rate`` and ``stratiform_precipitation_rate``) enters it, evaporation
    leaves its top layer, and liquid moves between the layers by diffusion and drainage
    (``kernels.soil_water_step``, after the heat step). In every column and step the water of the soil,
    liquid and ice, changes by rain less ``evaporation_rate``, ``runoff_rate`` (what does not enter or
    fit) and ``subsurface_runoff_rate`` (what leaves the bottom), to round-off. ``drains=False`` closes
    the bottom. The evaporation taken from the soil is the one reported with the latent heat flux, after
    the implicit correction. beta is limited so that the potential evaporation finds its water in
    the top layer (its liquid above 1 % of the pores, its ice, and the step's rain); if the
    correction asks for more than there is, the flux is cut and the heat stays in the soil. Liquid
    evaporates before ice. Ice that evaporates melts first, and the top layer pays its heat of fusion.

    ``soil_water="fixed"`` is SecondBEST without that budget: no rain enters, evaporation takes nothing,
    and soil water changes by freezing and melting only. Compare the two to switch off the feedback from
    a drying soil.

    What the water budget leaves out: all precipitation counts as liquid, as in ``BucketHydrology``, so
    snow brings no cold into the soil (climt issue 289). Water carries no heat when it enters, moves
    or leaves, and the heat capacity and conductivity of the soil do not depend on its water.

    The first level is the skin of the soil: surface temperature and evaporation are those of the whole
    top layer. The default soil grid has 4 levels over 2 m, a top layer of 0.67 m, too thick for
    a daily cycle; ``n_soil_interface_levels=20`` gives 0.1 m.

    ``minimum_wind_speed`` floors the wind in SecondBEST's own flux and
    evaporation calculation, and in the default ``SurfaceLayerDrag``. It does
    not reach a ``SurfaceLayerDrag`` you pass in ``diagnostics=``: give that
    one the same ``minimum_wind_speed``, or the drag coefficients and the
    fluxes use different floors.
    """

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics
    output_properties = {
        "surface_temperature": {"dims": ["*"], "units": "degK"},
        "soil_temperature": {"dims": ["soil_interface_levels", "*"], "units": "degK"},
        "soil_liquid_water_content": {"dims": ["soil_interface_levels", "*"], "units": "m^3/m^3"},
        "soil_ice_content": {"dims": ["soil_interface_levels", "*"], "units": "m^3/m^3"},
        "surface_snow_thickness": {"dims": ["*"], "units": "m"},
    }

    def __init__(self, diagnostics=None, minimum_wind_speed=1.0,
                 implicit_surface_flux=True, air_response=False,
                 soil_water="prognostic", drains=True, **kwargs):
        require_liquid_condensible("SecondBEST")
        if soil_water not in SOIL_WATER:
            raise ValueError(f"SecondBEST: soil_water must be one of {SOIL_WATER}, got {soil_water!r}")
        self._water_moves = soil_water == "prognostic"
        self._drains = bool(drains)
        self._saturation_params = saturation_params()
        self._min_wind = float(minimum_wind_speed)
        # Couple the top soil node to the turbulent fluxes implicitly (linearised about
        # the old surface temperature, drag and wetness held for the step); the fluxes
        # reported are the ones applied, so the atmosphere gets exactly what the soil got.
        self._implicit = bool(implicit_surface_flux)
        # The air's implicit response R (air_response_resistance_to_surface_flux), read from
        # the state: a resistance in series in the fluxes and their derivatives.
        self._air_response = bool(air_response)
        if self._air_response and not self._implicit:
            raise ValueError(
                "SecondBEST: air_response=True needs implicit_surface_flux=True; the response "
                "enters the flux the implicit skin solve applies")
        if diagnostics is None:
            self._diagnostics = [
                SoilProperties(),
                SurfaceLayerDrag(minimum_wind_speed=self._min_wind),
                BareSoilAlbedo(),
            ]
        else:
            self._diagnostics = list(diagnostics)
        own_inputs, own_diagnostics = _OWN_INPUT_PROPERTIES, _OWN_DIAGNOSTIC_PROPERTIES
        if self._water_moves:
            own_inputs = {**own_inputs, **{name: {"dims": ["*"], "units": "m s^-1"} for name in RAIN}}
            own_diagnostics = {**own_diagnostics, **_WATER_DIAGNOSTIC_PROPERTIES}
        merged_inputs, exposed_diags = merge_diagnostic_properties(
            own_inputs, self._diagnostics,
            parent_outputs={**own_diagnostics, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="SecondBEST",
        )
        if self._air_response:
            merged_inputs = {**merged_inputs, AIR_RESPONSE: {
                "dims": ["*"], "units": "m^2 s kg^-1"},
                AIR_TEMPERATURE_RESPONSE: {"dims": ["*"], "units": "K"},
                AIR_HUMIDITY_RESPONSE: {"dims": ["*"], "units": "kg kg^-1"}}
        self.input_properties = merged_inputs
        self._exposed_diagnostics = exposed_diags
        self.diagnostic_properties = {
            **exposed_diags,
            **own_diagnostics,
        }
        # Constants are read once, here, and passed to the kernels.
        self._g = float(get_constant("gravitational_acceleration", "m/s^2"))
        self._Lv = float(get_constant("latent_heat_of_vaporization", "J/kg"))
        self._Lf = float(get_constant("latent_heat_of_fusion", "J/kg"))
        self._Tf = float(get_constant("freezing_temperature_of_liquid_phase", "degK"))
        self._rho_w = float(get_constant("density_of_liquid_water", "kg/m^3"))
        self._cp = float(get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"))
        self._rd = float(get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1"))
        cc = get_condensible_constants()
        # bulk_fluxes' evaporation rate uses the active condensible's liquid density.
        self._rho_liquid = self._rho_w if cc.is_water else float(cc.rho_l)
        super(SecondBEST, self).__init__(**kwargs)

    @staticmethod
    def _land_field(state, list_out, land_mask, name):
        source = list_out if name in list_out else state
        return np.asarray(source[name], dtype=np.float64)[land_mask]

    def _list_outputs(self, state, land_mask):
        """The diagnostic list run on the whole grid. Members that depend on the grid
        (MonthlyAlbedo checks latitude and longitude against its file) need every
        cell; a type on a cell SecondBEST does not own is replaced by a known one
        first, so it is never read."""
        list_state = state
        if "soil_type" in state:
            soil_type = _to_str_array(state["soil_type"]).astype(object)
            soil_type[~land_mask] = _KNOWN_SOIL_TYPE
            list_state = {**state, "soil_type": soil_type.astype(str)}
        return {
            name: np.asarray(value)
            for name, value in run_diagnostics(self._diagnostics, list_state).items()
        }

    def _rain(self, state, land_mask):
        """All precipitation on the land cells, m/s."""
        return sum(np.asarray(state[name], dtype=np.float64)[land_mask] for name in RAIN)

    @staticmethod
    def _layer_thickness(state, land_mask):
        z = np.asarray(state["height_on_soil_interface_levels"], dtype=np.float64)[:, land_mask]
        return np.abs(z[1] - z[0]) if z.shape[0] > 1 else 0.5

    def _evaporation_stage(self, state, land_mask, list_out, dt):
        """Steps 3 and 4 up to beta, on the land cells: the one place beta is computed.
        ``dt`` is the step length in s, the diffusion-limited term of the soil's supply.
        With ``air_response=True`` the air values returned for the bulk formula are the no-flux
        ones, T1* = T1 - dT1 and q1* = q1 - dq1 (the boundary layer's
        ``air_temperature_response_to_surface_flux`` and
        ``specific_humidity_response_to_surface_flux``); the density is the state's. beta is
        computed from the potential evaporation against the state's q1, as with R = 0: where the
        soil limits evaporation, beta = E_max / PE, and the series formula
        E = beta g (q_sat - q1*) / (1 + beta g R) then reduces at a fixed point
        (q1 = q1* + R E) to E = beta g (q_sat - q1), the R = 0 flux. PE against q1* would lower
        beta and give E_max / (1 + beta g R) there instead."""
        g, Lv, Lf, rho_w = self._g, self._Lv, self._Lf, self._rho_w

        def field(name):
            return self._land_field(state, list_out, land_mask, name)

        u = np.asarray(state["eastward_wind"][0], dtype=np.float64)[land_mask]
        v = np.asarray(state["northward_wind"][0], dtype=np.float64)[land_mask]
        wind = lowest_level_wind_speed(v, u, minimum=self._min_wind)
        T_air = np.asarray(state["air_temperature"][0], dtype=np.float64)[land_mask]
        q_air = np.asarray(state["specific_humidity"][0], dtype=np.float64)[land_mask]
        p = np.asarray(state["air_pressure"][0], dtype=np.float64)[land_mask]
        p_surf = np.asarray(state["surface_air_pressure"], dtype=np.float64)[land_mask]
        rho = lowest_level_air_density(p, T_air, gas_constant=self._rd)
        q_state = q_air         # beta's potential evaporation takes the state's q1
        if self._air_response:
            T_air = T_air - np.asarray(state[AIR_TEMPERATURE_RESPONSE],
                                       dtype=np.float64)[land_mask]
            q_air = q_air - np.asarray(state[AIR_HUMIDITY_RESPONSE],
                                       dtype=np.float64)[land_mask]
        T_surf = np.asarray(state["surface_temperature"], dtype=np.float64)[land_mask]
        q_sat = huang_q_sat(T_surf, p_surf, self._saturation_params)
        dq_sat = (
            huang_q_sat(T_surf + DQSAT_STEP, p_surf, self._saturation_params)
            - huang_q_sat(T_surf - DQSAT_STEP, p_surf, self._saturation_params)
        ) / (2.0 * DQSAT_STEP)

        C_Dh = field("surface_drag_coefficient_for_heat_in_air")
        porosity = field("soil_porosity")
        retention_exp = field("soil_water_retention_exponent")
        k_sat = field("soil_hydraulic_conductivity_at_saturation")
        suction = field("soil_suction_at_saturation")
        K_H0 = rho_w * k_sat
        psi_0 = -suction / (rho_w * g)
        soil_Xw = np.asarray(state["soil_liquid_water_content"], dtype=np.float64)[:, land_mask]
        soil_Xi = np.asarray(state["soil_ice_content"], dtype=np.float64)[:, land_mask]
        W_Lu = soil_Xw[-1] / porosity
        W_Fu = soil_Xi[-1] / porosity

        potential_evap = bulk_conductance(rho, C_Dh, wind) * (q_sat - q_state)
        beta = evaporation_efficiency(
            W_Lu, W_Fu, potential_evap, porosity, retention_exp,
            K_H0, psi_0, dt, rho_w, Lv, Lf,
        )
        if self._water_moves:
            beta = limited_evaporation_efficiency(
                beta, potential_evap, soil_Xw, soil_Xi, self._rain(state, land_mask), porosity,
                self._layer_thickness(state, land_mask), dt, rho_w)
        return dict(wind=wind, rho=rho, T_air=T_air, q_air=q_air, T_surf=T_surf, q_sat=q_sat,
                    dq_sat=dq_sat, C_Dh=C_Dh, beta=beta)

    def array_call(self, state, timestep):
        outputs = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties
        )
        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties
        )
        # Pre-fill every prognostic from the input so non-land cells pass through unchanged.
        for name in self.output_properties:
            outputs[name][:] = state[name]

        # 1. Run the diagnostic list. Members that depend on the grid (MonthlyAlbedo
        # checks latitude and longitude against its file) need every cell, so the
        # list runs on the whole grid; a type on a cell SecondBEST does not own
        # is replaced by a known one first, so it is never read. The list's
        # quantities are NaN off land, so a component that reads them there
        # fails loudly instead of using zero.
        land_mask = _to_str_array(state["area_type"]) == "land"
        for name in self._exposed_diagnostics:
            diagnostics[name][...] = np.nan
        if not np.any(land_mask):
            return diagnostics, outputs
        list_out = self._list_outputs(state, land_mask)
        for name in self._exposed_diagnostics:
            diagnostics[name][land_mask] = list_out[name][land_mask]

        Lv, Lf, Tf, rho_w = self._Lv, self._Lf, self._Tf, self._rho_w
        # timestep.total_seconds() is a unyt_quantity under UnytBackend; coerce to float.
        dt = float(timestep.total_seconds())

        # 3-4. Floored wind, air density, q_sat, centred dq_sat, potential evaporation and beta.
        stage = self._evaporation_stage(state, land_mask, list_out, dt)
        wind, rho, T_air, q_air = stage["wind"], stage["rho"], stage["T_air"], stage["q_air"]
        T_surf, q_sat, dq_sat = stage["T_surf"], stage["q_sat"], stage["dq_sat"]
        C_Dh, beta = stage["C_Dh"], stage["beta"]
        kappa = self._land_field(state, list_out, land_mask, "thermal_conductivity_of_soil")
        cv = (self._land_field(state, list_out, land_mask, "density_of_soil")
              * self._land_field(state, list_out, land_mask, "heat_capacity_of_soil"))
        soil_T = np.asarray(state["soil_temperature"], dtype=np.float64)[:, land_mask]
        soil_Xw = np.asarray(state["soil_liquid_water_content"], dtype=np.float64)[:, land_mask]
        soil_Xi = np.asarray(state["soil_ice_content"], dtype=np.float64)[:, land_mask]
        response = (np.asarray(state[AIR_RESPONSE], dtype=np.float64)[land_mask]
                    if self._air_response else 0.0)
        bulk = bulk_fluxes(
            wind, T_surf, T_air, q_sat, q_air, rho,
            bulk_coefficient=C_Dh, latent_heat=Lv, beta=beta,
            heat_capacity=self._cp, liquid_density=self._rho_liquid,
            air_response=response,
        )
        shf = np.asarray(bulk["sensible_heat_flux"], dtype=np.float64)
        lhf = np.asarray(bulk["latent_heat_flux"], dtype=np.float64)
        evap = np.asarray(bulk["evaporation_rate"], dtype=np.float64)
        if self._implicit:
            d_sensible, d_latent = bulk_flux_derivatives(
                wind, rho, dq_sat,
                bulk_coefficient=C_Dh, latent_heat=Lv, beta=beta,
                heat_capacity=self._cp, air_response=response,
            )
            d_total = d_sensible + d_latent
        else:
            d_sensible = np.zeros_like(shf)
            d_latent = np.zeros_like(lhf)
            d_total = np.zeros_like(shf)

        # 5. Net surface flux and the step of the soil.
        net = (
            np.asarray(state["downwelling_shortwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            + np.asarray(state["downwelling_longwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - np.asarray(state["upwelling_shortwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - np.asarray(state["upwelling_longwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - shf
            - lhf
        )
        dz = self._layer_thickness(state, land_mask)
        soil_T, soil_Xw, soil_Xi, applied = _best_subsurface_step(
            soil_T, soil_Xw, soil_Xi, net, dt, dz, kappa, cv, Tf, Lf, rho_w, d_total, T_surf)

        # 6. Implicit flux correction matching the flux the subsurface applied.
        if self._implicit:
            pos = d_total > 0.0
            safe_d_total = np.where(pos, d_total, 1.0)
            change = np.where(pos, (net - applied) / safe_d_total, 0.0)
            shf = shf + d_sensible * change
            lhf = lhf + d_latent * change
            evap = np.where(pos, lhf / (Lv * rho_w), evap)

        # 7. The soil's water, with the evaporation the air receives.
        if self._water_moves:
            rain = self._rain(state, land_mask)
            asked = lhf / (Lv * rho_w)
            soil_T, soil_Xw, soil_Xi, evap = take_evaporation(
                soil_T, soil_Xw, soil_Xi, rain, asked, dz, dt, cv, Lv, Lf, rho_w)
            lhf = np.where(evap < asked, Lv * rho_w * evap, lhf)

            def soil(name):
                return self._land_field(state, list_out, land_mask, name)

            soil_Xw, runoff, drainage = soil_water_step(
                soil_Xw, soil_Xi, dz, dt, rain, evap, soil("soil_porosity"),
                soil("soil_water_retention_exponent"), soil("soil_hydraulic_conductivity_at_saturation"),
                soil("soil_suction_at_saturation") / (rho_w * self._g), drains=self._drains)
            diagnostics["runoff_rate"][land_mask] = runoff
            diagnostics["subsurface_runoff_rate"][land_mask] = drainage

        outputs["soil_temperature"][:, land_mask] = soil_T
        outputs["soil_liquid_water_content"][:, land_mask] = soil_Xw
        outputs["soil_ice_content"][:, land_mask] = soil_Xi
        outputs["surface_temperature"][land_mask] = soil_T[-1]

        diagnostics["surface_upward_sensible_heat_flux"][land_mask] = shf
        diagnostics["surface_upward_latent_heat_flux"][land_mask] = lhf
        diagnostics["evaporation_rate"][land_mask] = evap
        diagnostics["surface_evaporation_efficiency"][land_mask] = beta
        return diagnostics, outputs
