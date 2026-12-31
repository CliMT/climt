import numpy as np
from sympl import Stepper, get_constant

from ..._core.condensibles import get_condensible_constants, require_liquid_condensible
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.jax_support import array_namespace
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


def _saturation_humidity(temperature, pressure, params, xp):
    if xp is np:
        return huang_q_sat(temperature, pressure, params)
    from ..._core.saturation_jax import huang_q_sat_and_slope_jax

    return huang_q_sat_and_slope_jax(temperature, pressure, params)[0]


def _with_land(xp, everywhere, land, values):
    """``everywhere`` with ``values`` on the cells ``land``, the last axis."""
    if xp is np:
        out = np.array(everywhere, dtype=np.float64)
        out[..., land] = values
        return out
    return xp.asarray(everywhere, dtype=np.float64).at[..., land].set(values)


def dew_forms(excess):
    """Where the air is as moist as saturation at the ground or more, ``excess`` = q_sat - q1 (BEST Eq. 8.5)."""
    return excess <= 0.0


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

    Dew forms at the potential rate, beta = 1 (BEST Eq. 8.5), on any ground, dry, full or frozen, and for both values of
    ``soil_water``. What decides is the sign of q_sat - q1 at the end of the implicit solve, that is, of the flux the air
    receives: the step is solved with the soil's limit for beta, and again with beta = 1 where that ends with dew. So
    a dry soil that warms past the saturation of the air within a step does not evaporate like a lake. beta jumps
    there, from the limit (0 in dry soil) to 1; as a function of the end state the flux does not, for it is 0 on both
    sides. As a function of the start state it does: the limit comes from the potential evaporation at the start, so in a
    step that begins with dew and ends without, unfrozen soil, even wet soil, exchanges no water, and one that begins
    a hair drier does. With steps of an hour that is about 0.15 mm on a sunny humid morning; with 10 minutes it is
    small. Dew enters the top layer as liquid with the heat of
    vaporisation. In frozen soil it freezes in the next step and gives its heat of fusion then. What finds no
    room in the pores runs off.

    ``soil_water="fixed"`` keeps the soil's water constant apart from freezing and melting: no rain enters and
    evaporation takes nothing. Compare the two to switch off the feedback from
    a drying soil.

    What the water budget leaves out: all precipitation counts as liquid, as in ``BucketHydrology``, so
    snow brings no cold into the soil (climt issue 289). Water carries no heat when it enters, moves
    or leaves, and the heat capacity and conductivity of the soil do not depend on its water.

    Depths and shares of volume are those of the planet's condensible as a liquid, water or, on Titan, methane, with its
    own density, latent heats and freezing point. The hydraulic properties of ``SoilProperties`` are those
    of water: give a component with others in ``diagnostics``.

    The first level is the skin of the soil: surface temperature and evaporation are those of the whole
    top layer. The default soil grid has 4 levels over 2 m, a top layer of 0.67 m, too thick for
    a daily cycle; ``n_soil_interface_levels=20`` gives 0.1 m.

    Runs on JAX when any state value is a ``jax.Array`` (64-bit required), from the same source.
    ``area_type`` and ``soil_type`` stay NumPy string arrays. Every member of ``diagnostics`` must then
    have ``has_jax_kernel``, as the default ones do.

    ``minimum_wind_speed`` floors the wind in SecondBEST's own flux and
    evaporation calculation, and in the default ``SurfaceLayerDrag``. It does
    not reach a ``SurfaceLayerDrag`` you pass in ``diagnostics=``: give that
    one the same ``minimum_wind_speed``, or the drag coefficients and the
    fluxes use different floors.
    """

    has_jax_kernel = True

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
        self._rho_l = float(get_constant("density_of_liquid_water", "kg/m^3"))
        self._cp = float(get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"))
        self._rd = float(get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1"))
        cc = get_condensible_constants()
        if not cc.is_water:
            # What every component has for the active condensible: the latent heat with which a boundary layer turns
            # the flux into vapour, and the density with which rain is a depth of liquid.
            self._Lv, self._rho_l = float(cc.Lv), float(cc.rho_l)
        super(SecondBEST, self).__init__(**kwargs)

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
        return run_diagnostics(self._diagnostics, list_state)

    def _evaporation_stage(self, field, rain, dz, dt, xp):
        """Steps 3 and 4 up to beta, on the land cells: the one place the soil's limit for beta is computed.
        (Where dew forms, ``_step_land`` replaces it by 1.)
        ``field(name, at)`` gives a quantity there. ``dt`` is the step length in s, the diffusion-limited term
        of the soil's supply.
        With ``air_response=True`` the air values returned for the bulk formula are the no-flux
        ones, T1* = T1 - dT1 and q1* = q1 - dq1 (the boundary layer's
        ``air_temperature_response_to_surface_flux`` and
        ``specific_humidity_response_to_surface_flux``); the density is the state's. beta is
        computed from the potential evaporation against the state's q1, as with R = 0: where the
        soil limits evaporation, beta = E_max / PE, and the series formula
        E = beta g (q_sat - q1*) / (1 + beta g R) then reduces at a fixed point
        (q1 = q1* + R E) to E = beta g (q_sat - q1), the R = 0 flux. PE against q1* would lower
        beta and give E_max / (1 + beta g R) there instead."""
        g, Lv, Lf, rho_l = self._g, self._Lv, self._Lf, self._rho_l
        wind = lowest_level_wind_speed(
            field("northward_wind", 0), field("eastward_wind", 0), xp=xp, minimum=self._min_wind)
        T_air = field("air_temperature", 0)
        q_air = field("specific_humidity", 0)
        p_surf = field("surface_air_pressure")
        rho = lowest_level_air_density(field("air_pressure", 0), T_air, gas_constant=self._rd)
        q_state = q_air         # beta's potential evaporation takes the state's q1
        if self._air_response:
            T_air = T_air - field(AIR_TEMPERATURE_RESPONSE)
            q_air = q_air - field(AIR_HUMIDITY_RESPONSE)
        T_surf = field("surface_temperature")

        def q_sat_at(temperature):
            return _saturation_humidity(temperature, p_surf, self._saturation_params, xp)

        q_sat = q_sat_at(T_surf)
        dq_sat = (q_sat_at(T_surf + DQSAT_STEP) - q_sat_at(T_surf - DQSAT_STEP)) / (2.0 * DQSAT_STEP)

        C_Dh = field("surface_drag_coefficient_for_heat_in_air")
        porosity = field("soil_porosity")
        K_H0 = rho_l * field("soil_hydraulic_conductivity_at_saturation")
        psi_0 = -field("soil_suction_at_saturation") / (rho_l * g)
        soil_Xw, soil_Xi = field("soil_liquid_water_content"), field("soil_ice_content")

        potential_evap = bulk_conductance(rho, C_Dh, wind) * (q_sat - q_state)
        beta = evaporation_efficiency(
            soil_Xw[-1] / porosity, soil_Xi[-1] / porosity, potential_evap, porosity,
            field("soil_water_retention_exponent"), K_H0, psi_0, dt, rho_l, Lv, Lf,
        )
        if self._water_moves:
            beta = limited_evaporation_efficiency(
                beta, potential_evap, soil_Xw, soil_Xi, rain, porosity, dz, dt, rho_l)
        return dict(wind=wind, rho=rho, T_air=T_air, q_air=q_air, T_surf=T_surf, q_sat=q_sat,
                    dq_sat=dq_sat, C_Dh=C_Dh, beta=beta)

    def _namespace(self, state):
        xp = array_namespace(*state.values())
        if xp is not np:
            for member in self._diagnostics:
                if not getattr(member, "has_jax_kernel", False):
                    raise NotImplementedError(
                        f"SecondBEST's diagnostics option has no JAX path for {type(member).__name__}")
        return xp

    def array_call(self, state, timestep):
        xp = self._namespace(state)
        land_mask = _to_str_array(state["area_type"]) == "land"
        land = np.flatnonzero(land_mask)

        # 1. Run the diagnostic list. Members that depend on the grid (MonthlyAlbedo
        # checks latitude and longitude against its file) need every cell, so the
        # list runs on the whole grid; a type on a cell SecondBEST does not own
        # is replaced by a known one first, so it is never read. The list's
        # quantities are NaN off land, so a component that reads them there
        # fails loudly instead of using zero. Its own diagnostics are 0 there.
        list_out, on_land = {}, {}
        if land.size:
            list_out = self._list_outputs(state, land_mask)

            def field(name, at=...):
                return xp.asarray((list_out if name in list_out else state)[name][at], dtype=np.float64)[..., land]

            on_land = {name: field(name) for name in self._exposed_diagnostics}
            on_land.update(self._step_land(field, float(timestep.total_seconds()), xp))

        diagnostics = {}
        for name in self.diagnostic_properties:
            off_land = np.nan if name in self._exposed_diagnostics else 0.0
            shape = np.shape(list_out.get(name, land_mask))
            diagnostics[name] = _with_land(xp, xp.full(shape, off_land), land, on_land.get(name, off_land))
        # Cells that are not land pass their prognostics through unchanged, and land its snow.
        outputs = {name: (_with_land(xp, state[name], land, on_land[name]) if name in on_land
                          else xp.array(state[name], dtype=np.float64))
                   for name in self.output_properties}
        return diagnostics, outputs

    def _step_land(self, field, dt, xp):
        """The land cells after ``dt`` seconds, ``{name: values}`` of the outputs and of the own diagnostics.
        ``field(name, at=...)`` gives a quantity on these cells, of its part ``at``."""
        Lv, Lf, Tf, rho_l = self._Lv, self._Lf, self._Tf, self._rho_l
        z = field("height_on_soil_interface_levels")
        dz = xp.abs(z[1] - z[0]) if z.shape[0] > 1 else 0.5
        rain = sum(field(name) for name in RAIN) if self._water_moves else None

        # 3-4. Floored wind, air density, q_sat, centred dq_sat, potential evaporation and beta.
        stage = self._evaporation_stage(field, rain, dz, dt, xp)
        wind, rho, T_air, q_air = stage["wind"], stage["rho"], stage["T_air"], stage["q_air"]
        T_surf, q_sat, dq_sat = stage["T_surf"], stage["q_sat"], stage["dq_sat"]
        kappa = field("thermal_conductivity_of_soil")
        cv = field("density_of_soil") * field("heat_capacity_of_soil")
        response = field(AIR_RESPONSE) if self._air_response else 0.0
        at_surface = np.s_[:, 0]
        radiation = (
            field("downwelling_shortwave_flux_in_air", at_surface)
            + field("downwelling_longwave_flux_in_air", at_surface)
            - field("upwelling_shortwave_flux_in_air", at_surface)
            - field("upwelling_longwave_flux_in_air", at_surface)
        )

        def exchange(beta):
            """The step of the soil's heat with this beta: the soil after it, the fluxes the air receives, and
            q_sat - q1 at the end of the solve, whose sign is that of the evaporation."""
            bulk = bulk_fluxes(
                wind, T_surf, T_air, q_sat, q_air, rho,
                bulk_coefficient=stage["C_Dh"], latent_heat=Lv, beta=beta,
                heat_capacity=self._cp, liquid_density=self._rho_l,
                air_response=response,
            )
            shf, lhf, evap = bulk["sensible_heat_flux"], bulk["latent_heat_flux"], bulk["evaporation_rate"]
            if self._implicit:
                d_sensible, d_latent = bulk_flux_derivatives(
                    wind, rho, dq_sat,
                    bulk_coefficient=stage["C_Dh"], latent_heat=Lv, beta=beta,
                    heat_capacity=self._cp, air_response=response,
                )
                d_total = d_sensible + d_latent
            else:
                d_sensible = d_latent = d_total = xp.zeros_like(shf)

            # 5. Net surface flux and the step of the soil.
            net = radiation - shf - lhf
            soil_T, soil_Xw, soil_Xi, applied = _best_subsurface_step(
                field("soil_temperature"), field("soil_liquid_water_content"), field("soil_ice_content"),
                net, dt, dz, kappa, cv, Tf, Lf, rho_l, d_total, T_surf)

            # 6. Implicit flux correction matching the flux the subsurface applied.
            excess = q_sat - q_air
            if self._implicit:
                pos = d_total > 0.0
                safe_d_total = xp.where(pos, d_total, 1.0)
                change = xp.where(pos, (net - applied) / safe_d_total, 0.0)
                shf = shf + d_sensible * change
                lhf = lhf + d_latent * change
                evap = xp.where(pos, lhf / (Lv * rho_l), evap)
                excess = excess + dq_sat * change
            return (soil_T, soil_Xw, soil_Xi, shf, lhf, evap, beta), excess

        # The latent flux at the end of the step, beta (q_sat - q1) with the soil's limit for beta above 0 and
        # beta = 1 below, is continuous in the skin's temperature and rises with it. So one of the two solves fits its
        # own sign, and the first tells which: if it ends with dew, so does the one with beta = 1.
        result, excess = exchange(stage["beta"])
        dew = dew_forms(excess)
        if xp is not np or dew.any():
            with_dew, _ = exchange(xp.ones_like(T_surf))
            result = tuple(xp.where(dew, a, b) for a, b in zip(with_dew, result))
        soil_T, soil_Xw, soil_Xi, shf, lhf, evap, beta = result

        # 7. The soil's water, with the evaporation the air receives.
        water = {}
        if self._water_moves:
            asked = lhf / (Lv * rho_l)
            soil_T, soil_Xw, soil_Xi, evap = take_evaporation(
                soil_T, soil_Xw, soil_Xi, rain, asked, dz, dt, cv, Lv, Lf, rho_l)
            lhf = xp.where(evap < asked, Lv * rho_l * evap, lhf)
            soil_Xw, runoff, drainage = soil_water_step(
                soil_Xw, soil_Xi, dz, dt, rain, evap, field("soil_porosity"),
                field("soil_water_retention_exponent"), field("soil_hydraulic_conductivity_at_saturation"),
                field("soil_suction_at_saturation") / (rho_l * self._g), drains=self._drains)
            water = {"runoff_rate": runoff, "subsurface_runoff_rate": drainage}

        return {
            "soil_temperature": soil_T,
            "soil_liquid_water_content": soil_Xw,
            "soil_ice_content": soil_Xi,
            "surface_temperature": soil_T[-1],
            "surface_upward_sensible_heat_flux": shf,
            "surface_upward_latent_heat_flux": lhf,
            "evaporation_rate": evap,
            "surface_evaporation_efficiency": beta,
            **water,
        }
