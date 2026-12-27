import numpy as np
from sympl import Stepper, get_constant

from ..._core import ensure_contiguous_state
from ..._core.condensibles import get_condensible_constants
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.parameters import per_column
from ..._core.surface_fluxes import bulk_fluxes
from .drag import ReedJablonowskiDrag
from .kernel import SimplePhysicsFlags, SimplePhysicsParams, simple_physics_kernel

_CH_NAME = "surface_drag_coefficient_for_heat_in_air"
_CM_NAME = "surface_drag_coefficient_for_momentum_in_air"

_OWN_INPUT_PROPERTIES = {
    "air_temperature": {
        "dims": ["mid_levels", "*"],
        "units": "degK",
    },
    "air_pressure": {
        "dims": ["mid_levels", "*"],
        "units": "Pa",
    },
    "air_pressure_on_interface_levels": {
        "dims": ["interface_levels", "*"],
        "units": "Pa",
    },
    "surface_air_pressure": {
        "dims": ["*"],
        "units": "Pa",
    },
    "surface_temperature": {
        "dims": ["*"],
        "units": "degK",
    },
    "specific_humidity": {
        "dims": ["mid_levels", "*"],
        "units": "kg/kg",
    },
    "northward_wind": {
        "dims": ["mid_levels", "*"],
        "units": "m s^-1",
    },
    "eastward_wind": {
        "dims": ["mid_levels", "*"],
        "units": "m s^-1",
    },
    "surface_specific_humidity": {
        "dims": ["*"],
        "units": "kg/kg",
    },
    "latitude": {
        "dims": ["*"],
        "units": "degrees_north",
    },
    _CH_NAME: {
        "dims": ["*"],
        "units": "dimensionless",
    },
    _CM_NAME: {
        "dims": ["*"],
        "units": "dimensionless",
    },
}

_OWN_DIAGNOSTIC_PROPERTIES = {
    "stratiform_precipitation_rate": {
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
}

# Physical constants read once in __init__: params field -> units. For a
# condensible other than water, the vapour gas constant, latent heat and
# liquid density come from its profile instead (see __init__).
_CONSTANT_UNITS = {
    "gravitational_acceleration": "m/s^2",
    "heat_capacity_of_dry_air_at_constant_pressure": "J/kg/degK",
    "gas_constant_of_dry_air": "J/kg/degK",
    "gas_constant_of_vapor_phase": "J/kg/degK",
    "latent_heat_of_condensation": "J/kg",
    "planetary_radius": "m",
    "planetary_rotation_rate": "s^-1",
    "density_of_liquid_water": "kg/m^3",
}


class SimplePhysics(Stepper):
    """
    Interface to the simple physics package.

    Reed and Jablonowski 2012:
    title = {Idealized tropical cyclone simulations of intermediate complexity: a test case for {AGCMs}}
    journal = {Journal of Advances in Modeling Earth Systems}

    The condensing species is the active condensible
    (``climt.load_atmospheric_properties``). For water the package is the
    Reed and Jablonowski formulation unchanged. For any other condensible,
    saturation follows the Clausius-Clapeyron curve through the profile's
    saturation reference point with the latent heat L there, at the surface
    as well as aloft (the Buck water and ice fits are water-only).

    Surface drag coefficients come from ``diagnostics`` (default
    ``[ReedJablonowskiDrag()]``). When a component in ``diagnostics`` produces
    a drag coefficient, its output is exposed in ``diagnostic_properties``,
    removed from ``input_properties``, and used in place of any value already
    in ``state``. When ``diagnostics=[]``, both drag coefficients are read
    from ``state``. The diagnostics list runs unconditionally (even when
    ``surface_fluxes=False``) so every declared diagnostic is returned.

    Physical constants are read once, at construction: after changing a
    constant (``climt.set_constants_from_dict``, ``sympl.set_constant``),
    construct a new ``SimplePhysics`` for the change to take effect.

    Its boundary layer keeps the numerics of the published package and does
    not use climt-fv's, as the other boundary layers do: it mixes potential
    temperature, with a density without the vapour's part, after the surface
    fluxes have changed the lowest layer. A comparison with them is therefore
    not one of the schemes' diffusivities alone.

    """

    per_column_parameters = SimplePhysicsParams._fields

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics

    output_properties = {
        "air_temperature": {"units": "degK"},
        "specific_humidity": {"units": "kg/kg"},
        "northward_wind": {"units": "m s^-1"},
        "eastward_wind": {"units": "m s^-1"},
    }

    def __init__(
        self,
        simulate_cyclone=False,
        large_scale_condensation=True,
        boundary_layer=True,
        surface_fluxes=True,
        use_external_surface_temperature=True,
        use_external_surface_specific_humidity=False,
        top_of_boundary_layer=85000.0,
        boundary_layer_influence_height=20000.0,
        diagnostics=None,
        **kwargs
    ):
        """
        Args:

            simulate_cyclone (bool):
                Option indicating whether the package must
                simulate a tropical cyclone. This was the original test case this
                physics package was used for. With an internal surface
                temperature, True gives the constant SST of the tropical
                cyclone test (302.15 K); False gives the latitude-dependent
                SST of the moist baroclinic wave test.
                Default value is False.

            large_scale_condensation (bool):
                Option indicating whether the package
                must add moisture and heating tendencies due to large scale condensation.
                Default value is True.

            boundary_layer (bool):
                Option indicating whether the package must simulate
                a simple boundary layer. **It is recommended that this option remain True
                unless another boundary layer component is being used**.
                Default value is True.

            surface_fluxes (bool):
                Option indicating whether the package must calculate
                surface fluxes. **It is recommended that this option remain True unless the
                fluxes are being calculated by another component**.
                Default value is True.

            use_external_surface_temperature (bool):
                Option indicating whether the package
                must use surface temperature available in the model state.
                If False, an internally generated surface temperature is used.
                Default value is True.

            top_of_boundary_layer (float):
                The nominal top of the boundary layer in :math:`Pa`.

            boundary_layer_influence_height (float):
                The decay of the influence of the boundary layer above
                :code:`top_of_boundary_layer` in :math:`Pa`. The influence
                reduces to :math:`1/e` times the boundary layer value at
                a pressure given by :code:`top_of_boundary_layer+boundary_layer_influence_height`.

            diagnostics:
                Optional list of ``DiagnosticComponent`` instances producing
                surface drag coefficients (and any extra diagnostics).
                ``None`` defaults to ``[ReedJablonowskiDrag()]``. ``[]`` reads
                ``surface_drag_coefficient_for_heat_in_air`` and
                ``surface_drag_coefficient_for_momentum_in_air`` from the model
                state. Outputs from ``diagnostics`` take precedence over values
                already in ``state``. To customize the Reed & Jablonowski drag
                coefficients, pass a configured ``ReedJablonowskiDrag`` in
                ``diagnostics``.
        """
        if diagnostics is None:
            self._diagnostics = [ReedJablonowskiDrag()]
        else:
            self._diagnostics = list(diagnostics)

        merged_inputs, exposed_diags = merge_diagnostic_properties(
            _OWN_INPUT_PROPERTIES, self._diagnostics,
            parent_outputs={**_OWN_DIAGNOSTIC_PROPERTIES, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="SimplePhysics",
        )
        self.input_properties = merged_inputs
        self._exposed_diagnostics = exposed_diags
        self.diagnostic_properties = {
            **exposed_diags,
            **_OWN_DIAGNOSTIC_PROPERTIES,
        }

        cc = get_condensible_constants()
        self._flags = SimplePhysicsFlags(
            water_surface_saturation=cc.is_water,
            simulate_cyclone=bool(simulate_cyclone),
            large_scale_condensation=bool(large_scale_condensation),
            boundary_layer=bool(boundary_layer),
            surface_fluxes=bool(surface_fluxes),
            use_external_surface_temperature=bool(use_external_surface_temperature),
            use_external_surface_specific_humidity=bool(
                use_external_surface_specific_humidity
            ),
        )
        self._params = SimplePhysicsParams(
            top_of_boundary_layer=top_of_boundary_layer,
            boundary_layer_influence_height=boundary_layer_influence_height,
            **self._physical_constants(cc)
        )
        # (params, ncol, per_column(params, ncol)) from the last call.
        self._column_params = None
        super(SimplePhysics, self).__init__(**kwargs)

    @staticmethod
    def _physical_constants(cc):
        constants = {
            name: get_constant(name, units)
            for name, units in _CONSTANT_UNITS.items()
        }
        if not cc.is_water:
            constants.update(
                gas_constant_of_vapor_phase=cc.Rv,
                latent_heat_of_condensation=cc.Lv,
                density_of_liquid_water=cc.rho_l,
                saturation_reference_temperature=float(cc.cond.T_sat_ref),
                saturation_reference_pressure=100.0 * float(cc.cond.p_sat_ref),
            )
        return constants

    def _per_column_params(self, ncol):
        """``per_column(self._params, ncol)``, rebuilt only when ncol changes.

        Building it costs more than the kernel at one column, so it is
        cached. The params are fixed at construction; the identity check
        only guards against ``_params`` being replaced.
        """
        cached = self._column_params
        if cached is None or cached[0] is not self._params or cached[1] != ncol:
            cached = (self._params, ncol, per_column(self._params, ncol))
            self._column_params = cached
        return cached[2]

    @ensure_contiguous_state
    def array_call(self, state, timestep):
        """
        Calculate surface and boundary layer tendencies.

        Args:
            state (dict):
                The model state dictionary

            timestep (timedelta):
                The model timestep

        Returns:
            state (dict), diagnostics(dict) :

            * The updated model state.
            * diagnostics for Simple Physics
        """
        ncol = state["air_temperature"].shape[1]
        list_out = run_diagnostics(self._diagnostics, state)
        c_h = np.ascontiguousarray(
            (list_out if _CH_NAME in list_out else state)[_CH_NAME],
            dtype=np.float64,
        ).reshape(ncol)
        c_m = np.ascontiguousarray(
            (list_out if _CM_NAME in list_out else state)[_CM_NAME],
            dtype=np.float64,
        ).reshape(ncol)
        (
            t_out,
            u_out,
            v_out,
            q_out,
            precip_out,
            wind_sfc,
            tsurf_sfc,
            t_shf,
            qsats_sfc,
            q_lhf,
            rho_shf,
            rho_lhf,
        ) = simple_physics_kernel(
            state["eastward_wind"],
            state["northward_wind"],
            state["air_temperature"],
            state["specific_humidity"],
            state["air_pressure"],
            state["air_pressure_on_interface_levels"],
            state["surface_air_pressure"],
            state["surface_temperature"],
            state["surface_specific_humidity"],
            state["latitude"],
            c_h,
            c_m,
            timestep.total_seconds(),
            self._per_column_params(ncol),
            self._flags,
        )
        if self._flags.surface_fluxes:
            shf_fluxes = bulk_fluxes(
                wind_speed=wind_sfc,
                surface_temperature=tsurf_sfc,
                air_temperature=t_shf,
                surface_specific_humidity=qsats_sfc,
                air_specific_humidity=q_lhf,
                air_density=rho_shf,
                bulk_coefficient=c_h,
                latent_heat=self._params.latent_heat_of_condensation,
                heat_capacity=self._params.heat_capacity_of_dry_air_at_constant_pressure,
                liquid_density=self._params.density_of_liquid_water,
            )
            lhf_fluxes = bulk_fluxes(
                wind_speed=wind_sfc,
                surface_temperature=tsurf_sfc,
                air_temperature=t_shf,
                surface_specific_humidity=qsats_sfc,
                air_specific_humidity=q_lhf,
                air_density=rho_lhf,
                bulk_coefficient=c_h,
                latent_heat=self._params.latent_heat_of_condensation,
                heat_capacity=self._params.heat_capacity_of_dry_air_at_constant_pressure,
                liquid_density=self._params.density_of_liquid_water,
            )
            sensible_heat_flux = shf_fluxes["sensible_heat_flux"]
            latent_heat_flux = lhf_fluxes["latent_heat_flux"]
            latent_heat_flux[latent_heat_flux < 0] = 0
        else:
            sensible_heat_flux = np.zeros(ncol)
            latent_heat_flux = np.zeros(ncol)
        new_state = {
            "eastward_wind": u_out,
            "northward_wind": v_out,
            "air_temperature": t_out,
            "specific_humidity": q_out,
        }
        diagnostics = {
            "stratiform_precipitation_rate": precip_out,
            "surface_upward_sensible_heat_flux": sensible_heat_flux,
            "surface_upward_latent_heat_flux": latent_heat_flux,
        }
        for name in self._exposed_diagnostics:
            diagnostics[name] = np.asarray(list_out[name])
        return diagnostics, new_state
