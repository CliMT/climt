import numpy as np
from sympl import (
    Stepper,
    get_constant,
    get_numpy_arrays_with_properties,
    initialize_numpy_arrays_with_properties,
    restore_data_arrays_with_properties,
)

from ..._core.condensibles import get_condensible_constants, require_liquid_condensible
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.surface_fluxes import (
    LATENT_FLUX_CORRECTION,
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION,
    SENSIBLE_FLUX_DERIVATIVE,
    bulk_conductance,
    bulk_flux_derivatives,
    bulk_fluxes,
    lowest_level_air_density,
    lowest_level_wind_speed,
)
from ..bare_soil_albedo import BareSoilAlbedo
from ..simcloud.component import SimCloud, huang_q_sat
from ..soil_properties import SoilProperties, _to_str_array
from ..surface_layer_diagnostics import SurfaceLayerDrag
from .kernels import _best_subsurface_step, evaporation_efficiency

_KNOWN_SOIL_TYPE = "clay"   # stands in for the soil_type of cells SecondBEST does not own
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

#: Inputs the step reads and ``surface_evaporation_efficiency`` does not: the radiation, the
#: soil column's temperature, the snow and the state's turbulent fluxes.
_NOT_NEEDED_FOR_EFFICIENCY = frozenset({
    "downwelling_shortwave_flux_in_air", "downwelling_longwave_flux_in_air",
    "upwelling_shortwave_flux_in_air", "upwelling_longwave_flux_in_air",
    "soil_temperature", "surface_snow_thickness", "height_on_soil_interface_levels",
    "surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux",
    "surface_upward_sensible_heat_flux_derivative",
    "surface_upward_latent_heat_flux_derivative",
})

_OWN_DIAGNOSTIC_PROPERTIES = {
    "surface_upward_sensible_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    "surface_upward_latent_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    "evaporation_rate": {"dims": ["*"], "units": "m s^-1"},
    "surface_evaporation_efficiency": {"dims": ["*"], "units": "dimensionless"},
}

SURFACE_FLUXES = ("model", "state")
_STATE_FLUX_INPUTS = {
    "surface_upward_sensible_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    "surface_upward_latent_heat_flux": {"dims": ["*"], "units": "W m^-2"},
    SENSIBLE_FLUX_DERIVATIVE: {"dims": ["*"], "units": "W m^-2 K^-1"},
    LATENT_FLUX_DERIVATIVE: {"dims": ["*"], "units": "W m^-2 K^-1"},
}
_STATE_DIAGNOSTIC_PROPERTIES = {
    SENSIBLE_FLUX_CORRECTION: {"dims": ["*"], "units": "W m^-2"},
    LATENT_FLUX_CORRECTION: {"dims": ["*"], "units": "W m^-2"},
    "surface_evaporation_efficiency": {"dims": ["*"], "units": "dimensionless"},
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

    ``surface_fluxes="state"`` (default ``"model"``) takes the turbulent fluxes
    and their derivatives from the state instead (``surface_upward_*_heat_flux``
    and ``surface_upward_*_heat_flux_derivative``, from a boundary layer in
    ``surface_fluxes="coupled"``; use ``Surface(..., fluxes="state")``). The
    top soil node is solved with the state's fluxes at the old surface
    temperature T0 and the derivatives, and the component reports, on land
    cells, ``surface_upward_sensible_heat_flux_correction`` and
    ``surface_upward_latent_heat_flux_correction`` (applied minus given, W m^-2,
    upward positive: ``derivative * (T_solve - T0)``, with ``T_solve`` the top
    temperature of the diffusion solve, before the freeze/melt adjustment) and
    ``surface_evaporation_efficiency``. It does not report the fluxes or
    ``evaporation_rate``, which are the state's (on coupled cells nothing writes
    ``evaporation_rate``: take P - E from the boundary layer's latent flux). Its default list then omits
    ``SurfaceLayerDrag``: the drag coefficients are the state's. SecondBEST has
    no water store the evaporation draws on (``BucketHydrology`` does).

    Standalone, outside ``CoupledSurface``, SecondBEST writes ``surface_evaporation_efficiency``
    as 0 off land (like its other diagnostics), so next to a coupled boundary layer it
    switches off the layer's evaporation over the sea; inside ``CoupledSurface`` the
    wrapper keeps the state's value (1.0 by default) on cells SecondBEST does not own.
    ``surface_evaporation_efficiency(state, timestep=None)`` gives beta without stepping;
    ``CoupledSurface.prime`` uses it (``timestep`` is the length of the step the soil will
    take, since beta depends on it; without it the diffusion-limited supply is dropped,
    a lower bound).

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
                 implicit_surface_flux=True, surface_fluxes="model", **kwargs):
        require_liquid_condensible("SecondBEST")
        if surface_fluxes not in SURFACE_FLUXES:
            raise ValueError("SecondBEST: surface_fluxes must be one of {}, got {!r}".format(
                SURFACE_FLUXES, surface_fluxes))
        self._from_state = surface_fluxes == "state"
        if self._from_state and not implicit_surface_flux:
            raise ValueError(
                "SecondBEST: surface_fluxes='state' couples the skin implicitly with the "
                "state's derivatives, so implicit_surface_flux=False is not allowed")
        self._saturation_params = SimCloud().params
        self._min_wind = float(minimum_wind_speed)
        # Couple the top soil node to the turbulent fluxes implicitly (linearised about
        # the old surface temperature, drag and wetness held for the step); the fluxes
        # reported are the ones applied, so the atmosphere gets exactly what the soil got.
        self._implicit = bool(implicit_surface_flux)
        if diagnostics is None and self._from_state:
            self._diagnostics = [SoilProperties(), BareSoilAlbedo()]
        elif diagnostics is None:
            self._diagnostics = [
                SoilProperties(),
                SurfaceLayerDrag(minimum_wind_speed=self._min_wind),
                BareSoilAlbedo(),
            ]
        else:
            self._diagnostics = list(diagnostics)
        own_inputs = dict(_OWN_INPUT_PROPERTIES)
        own_diagnostics = dict(_OWN_DIAGNOSTIC_PROPERTIES)
        if self._from_state:
            own_inputs.update(_STATE_FLUX_INPUTS)
            own_diagnostics = dict(_STATE_DIAGNOSTIC_PROPERTIES)
        merged_inputs, exposed_diags = merge_diagnostic_properties(
            own_inputs, self._diagnostics,
            parent_outputs={**own_diagnostics, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="SecondBEST",
        )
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

    def _evaporation_stage(self, state, land_mask, list_out, dt):
        """Steps 3 and 4 up to beta, on the land cells: the one place beta is computed.
        ``dt`` is the step length in s; ``inf`` drops the diffusion-limited term of the
        soil's supply."""
        g, Lv, Lf, rho_w = self._g, self._Lv, self._Lf, self._rho_w

        def field(name):
            return self._land_field(state, list_out, land_mask, name)

        u = np.asarray(state["eastward_wind"][0], dtype=np.float64)[land_mask]
        v = np.asarray(state["northward_wind"][0], dtype=np.float64)[land_mask]
        wind = np.maximum(lowest_level_wind_speed(v, u), self._min_wind)
        T_air = np.asarray(state["air_temperature"][0], dtype=np.float64)[land_mask]
        q_air = np.asarray(state["specific_humidity"][0], dtype=np.float64)[land_mask]
        p = np.asarray(state["air_pressure"][0], dtype=np.float64)[land_mask]
        p_surf = np.asarray(state["surface_air_pressure"], dtype=np.float64)[land_mask]
        rho = lowest_level_air_density(p, T_air, gas_constant=self._rd)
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

        potential_evap = bulk_conductance(rho, C_Dh, wind) * (q_sat - q_air)
        beta = evaporation_efficiency(
            W_Lu, W_Fu, potential_evap, porosity, retention_exp,
            K_H0, psi_0, dt, rho_w, Lv, Lf,
        )
        return dict(wind=wind, rho=rho, T_air=T_air, q_air=q_air, T_surf=T_surf, q_sat=q_sat,
                    dq_sat=dq_sat, C_Dh=C_Dh, beta=beta)

    def surface_evaporation_efficiency(self, state, timestep=None):
        """``surface_evaporation_efficiency`` (beta) of ``state`` on the land cells, 1.0 elsewhere,
        without stepping: the function ``array_call`` uses (BEST section 8).

        ``CoupledSurface.prime`` calls it so that a coupled boundary layer's first call
        sees the soil's beta and not the registry default of 1. ``timestep`` is the length
        of the step the soil will take (beta depends on it through the diffusion-limited
        supply). Without it that term is dropped, which gives a lower bound of beta
        (never evaporating from dry soil). Returns a quantity on the dims of ``area_type``.
        """
        needed = {name: prop for name, prop in self.input_properties.items()
                  if name not in _NOT_NEEDED_FOR_EFFICIENCY}
        raw = get_numpy_arrays_with_properties(state, needed)
        land_mask = _to_str_array(raw["area_type"]) == "land"
        beta = np.ones(land_mask.shape)
        if np.any(land_mask):
            list_out = self._list_outputs(raw, land_mask)
            dt = np.inf if timestep is None else float(timestep.total_seconds())
            beta[land_mask] = self._evaporation_stage(raw, land_mask, list_out, dt)["beta"]
        props = {"surface_evaporation_efficiency": {"dims": ["*"], "units": "dimensionless"}}
        return restore_data_arrays_with_properties(
            {"surface_evaporation_efficiency": beta}, props, state, needed
        )["surface_evaporation_efficiency"]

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
        bulk = bulk_fluxes(
            wind, T_surf, T_air, q_sat, q_air, rho,
            bulk_coefficient=C_Dh, latent_heat=Lv, beta=beta,
            heat_capacity=self._cp, liquid_density=self._rho_liquid,
        )
        shf = np.asarray(bulk["sensible_heat_flux"], dtype=np.float64)
        lhf = np.asarray(bulk["latent_heat_flux"], dtype=np.float64)
        evap = np.asarray(bulk["evaporation_rate"], dtype=np.float64)
        if self._from_state:
            shf = np.asarray(state["surface_upward_sensible_heat_flux"],
                             dtype=np.float64)[land_mask]
            lhf = np.asarray(state["surface_upward_latent_heat_flux"],
                             dtype=np.float64)[land_mask]
            d_sensible = np.asarray(state[SENSIBLE_FLUX_DERIVATIVE],
                                    dtype=np.float64)[land_mask]
            d_latent = np.asarray(state[LATENT_FLUX_DERIVATIVE],
                                  dtype=np.float64)[land_mask]
            d_total = d_sensible + d_latent
        elif self._implicit:
            d_sensible, d_latent = bulk_flux_derivatives(
                wind, rho, dq_sat,
                bulk_coefficient=C_Dh, latent_heat=Lv, beta=beta,
                heat_capacity=self._cp,
            )
            d_total = d_sensible + d_latent
        else:
            d_sensible = np.zeros_like(shf)
            d_latent = np.zeros_like(lhf)
            d_total = np.zeros_like(shf)

        # 5. Net surface flux and per-column subsurface solve.
        net = (
            np.asarray(state["downwelling_shortwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            + np.asarray(state["downwelling_longwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - np.asarray(state["upwelling_shortwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - np.asarray(state["upwelling_longwave_flux_in_air"], dtype=np.float64)[land_mask, 0]
            - shf
            - lhf
        )
        z = np.asarray(state["height_on_soil_interface_levels"], dtype=np.float64)[:, land_mask]
        land_idx = np.flatnonzero(land_mask)
        dz = np.abs(z[1] - z[0]) if z.shape[0] > 1 else np.full(land_idx.shape, 0.5)
        applied = np.empty_like(net)
        for k, col in enumerate(land_idx):
            T_new, X_w_new, X_i_new, app = _best_subsurface_step(
                np.array(soil_T[:, k], dtype=np.float64),
                np.array(soil_Xw[:, k], dtype=np.float64),
                np.array(soil_Xi[:, k], dtype=np.float64),
                float(net[k]), dt, float(dz[k]),
                float(kappa[k]), float(cv[k]), Tf, Lf, rho_w,
                float(d_total[k]), float(T_surf[k]),
            )
            outputs["soil_temperature"][:, col] = T_new
            outputs["soil_liquid_water_content"][:, col] = X_w_new
            outputs["soil_ice_content"][:, col] = X_i_new
            outputs["surface_temperature"][col] = T_new[-1]
            applied[k] = app

        # 6. Implicit flux correction matching the flux the subsurface applied.
        if self._from_state:
            # applied minus given, upward positive: d (T_solve - T0), with T_solve the
            # top temperature of the diffusion solve (before the freeze/melt adjustment).
            pos = d_total > 0.0
            safe_d_total = np.where(pos, d_total, 1.0)
            change = np.where(pos, (net - applied) / safe_d_total, 0.0)
            diagnostics[SENSIBLE_FLUX_CORRECTION][land_mask] = d_sensible * change
            diagnostics[LATENT_FLUX_CORRECTION][land_mask] = d_latent * change
            diagnostics["surface_evaporation_efficiency"][land_mask] = beta
            return diagnostics, outputs
        if self._implicit:
            pos = d_total > 0.0
            safe_d_total = np.where(pos, d_total, 1.0)
            change = np.where(pos, (net - applied) / safe_d_total, 0.0)
            shf = shf + d_sensible * change
            lhf = lhf + d_latent * change
            evap = np.where(pos, lhf / (Lv * rho_w), evap)

        diagnostics["surface_upward_sensible_heat_flux"][land_mask] = shf
        diagnostics["surface_upward_latent_heat_flux"][land_mask] = lhf
        diagnostics["evaporation_rate"][land_mask] = evap
        diagnostics["surface_evaporation_efficiency"][land_mask] = beta
        return diagnostics, outputs
