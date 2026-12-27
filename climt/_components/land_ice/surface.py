"""LandIceSurface: LandIce stepped on the land-ice columns of a model state."""
import numpy as np
from sympl import DataArray, Stepper, get_constant

from ..._core.jax_support import is_jax_array, require_x64
from ..._core.surface_fluxes import (AIR_HUMIDITY_RESPONSE, AIR_TEMPERATURE_RESPONSE,
                                     LATENT_FLUX_DERIVATIVE, SENSIBLE_FLUX_DERIVATIVE,
                                     bulk_flux_derivatives, bulk_fluxes,
                                     lowest_level_air_density, lowest_level_wind_speed)
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.saturation import huang_q_sat, saturation_params
from ..surface_layer_diagnostics.drag import ConstantDrag
from .component import LandIce

RRTMG_ALBEDOS = ('surface_albedo_for_direct_shortwave', 'surface_albedo_for_diffuse_shortwave',
                 'surface_albedo_for_direct_near_infrared', 'surface_albedo_for_diffuse_near_infrared')
FLUXES = ('downwelling_shortwave_flux_in_air', 'upwelling_shortwave_flux_in_air',
          'downwelling_longwave_flux_in_air', 'upwelling_longwave_flux_in_air')
TURBULENT_FLUXES = ('surface_upward_sensible_heat_flux', 'surface_upward_latent_heat_flux')
AIR = ('air_temperature', 'specific_humidity', 'northward_wind', 'eastward_wind', 'air_pressure')
AIR_UNITS = ('degK', 'kg/kg', 'm s^-1', 'm s^-1', 'Pa')
DQSAT_STEP = 0.01   # K, half-width of the centred difference of the saturation humidity
AIR_RESPONSE = 'air_response_resistance_to_surface_flux'
DRAG_COEFFICIENT = 'surface_drag_coefficient_for_heat_in_air'


class LandIceSurface(Stepper):
    """climt's LandIce, stepped on the land-ice columns (Antarctica, Greenland) only.

    The Earth driver's ``LandIceColumns``, moved into climt with the physics
    unchanged. LandIce writes a surface temperature for every column it is
    given, so it runs on the packed columns whose ``area_type`` is in
    ``area_types``; that set of columns is fixed on the first call. Each column
    is ``thickness`` of ice with no snow, its base held at ``base_temperature``.
    The column temperatures (``land_ice_levels, land_ice_columns``) and the
    ice thickness (``land_ice_columns``) live in the state.

    The layers must be thin: the surface fluxes come from the previous step's
    surface temperature, and LandIce's top node behaves like a skin,
    Ts = T_below + F dz / k, so an error in Ts is multiplied every step by
    (dF/dTs) dz / k, about 4.5 with 0.5 m layers and about 0.5 with the
    default 0.05 m layers.

    With ``implicit_fluxes=True`` it computes its own turbulent fluxes, the
    shared bulk formula with Huang saturation humidity at the skin, and couples
    the skin implicitly: the fluxes are linearised about the old skin
    temperature and solved with the column (``LandIce(implicit_surface_flux=
    True)``), stable however strong the wind. The emitted longwave stays at the
    skin temperature of the last radiation call, which multiplies an error by
    -4 sigma T^3 dz / k per call in calm air: 0.1 with the default layers,
    unstable above about 0.5 m. It reports the fluxes it applied, and the
    matching evaporation, as diagnostics; use it as ``Surface(...,
    fluxes="model")`` so the atmosphere gets exactly those (energy and water
    are conserved).

    The albedo stays ``albedo`` while melting: no snowfall brightens a melted
    surface again.

    Off the owned columns, ``surface_temperature`` and the albedos are returned
    as given (new arrays) and ``land_ice_ground_heat_flux`` is 0. With
    ``albedo_names=()`` (grey radiation, no albedos in the state) no albedo
    fields are read or written. Nothing it is given is mutated.

    With ``implicit_fluxes=True`` it runs on JAX when any state value is a
    ``jax.Array`` (64-bit required), with the constants at construction;
    ``area_type`` stays a NumPy string array, which fixes the packed columns.
    Every member of ``diagnostics`` must then have ``has_jax_kernel`` (as
    ``ConstantDrag`` does). With ``implicit_fluxes=False`` there is no JAX path.
    """

    input_properties = {}       # set per instance: depends on albedo_names
    diagnostic_properties = {}
    output_properties = {
        'surface_temperature': {'dims': ['*'], 'units': 'degK'},
        'land_ice_column_temperature': {'dims': ['land_ice_levels', 'land_ice_columns'], 'units': 'degK'},
        'land_ice_thickness': {'dims': ['land_ice_columns'], 'units': 'm'},
    }

    def __init__(self, thickness=100.0, levels=2000, albedo=0.6, base_temperature=250.0,
                 area_types=('land_ice',), albedo_names=RRTMG_ALBEDOS, implicit_fluxes=False,
                 diagnostics=None, air_response=False, minimum_wind_speed=0.0, **kwargs):
        """
        Args:
            thickness (float): ice thickness in m.
            levels (int): number of ice levels (layer depth = thickness / (levels - 1)).
            albedo (float): bare-ice albedo, also while melting.
            base_temperature (float): column base temperature (K), and the start temperature.
            area_types (tuple of str): the ``area_type`` values whose columns are land ice.
            albedo_names (tuple of str): albedo fields to set on the land-ice columns;
                ``()`` for grey runs.
            implicit_fluxes (bool): True: compute the turbulent fluxes here and couple
                the skin implicitly (see the class docstring). False: take the state's
                turbulent fluxes and apply them as given (explicit skin).
            diagnostics (list or None): used with ``implicit_fluxes=True``. Components that
                make ``surface_drag_coefficient_for_heat_in_air``, run in order on the input
                state; ``None`` gives ``[ConstantDrag()]`` (0.0011), ``[]`` reads the drag
                coefficient from the state (a boundary layer's). Their outputs are used and
                not reported, so the state keeps the boundary layer's drag coefficient.
            air_response (bool): True: read ``air_response_resistance_to_surface_flux`` R
                from the state (a boundary layer built with ``report_air_response=True``)
                and use it as a resistance in series in the fluxes and their derivatives,
                so the skin is implicit in the air's response too, with the air's no-flux
                values T1* and q1* (the lowest layer's minus the boundary layer's
                ``air_temperature_response_to_surface_flux`` and
                ``specific_humidity_response_to_surface_flux``, also read from the state).
                Needs ``implicit_fluxes=True``. False: none of the three is an input.
            minimum_wind_speed (float): used with ``implicit_fluxes=True``. The least wind
                (m s^-1) the bulk fluxes use; 0: none. 2 m/s keeps the skin stable for any
                layer thickness at the default drag (see "What is implicit at the skin, and
                calm air" in the user guide).
        """
        self._thickness = thickness
        self._levels = levels
        self._base_temperature = base_temperature
        self._area_types = tuple(area_types)
        self._albedo_names = tuple(albedo_names)
        self._mask = None
        if implicit_fluxes not in (True, False):
            raise ValueError("LandIceSurface: implicit_fluxes must be True or False, "
                             "got {!r}".format(implicit_fluxes))
        self._implicit = implicit_fluxes is True
        self.has_jax_kernel = self._implicit
        if air_response and not self._implicit:
            raise ValueError("LandIceSurface: air_response=True needs implicit_fluxes=True; the "
                             "response enters the flux the implicit skin solve applies")
        self._air_response = bool(air_response)
        self._min_wind = float(minimum_wind_speed)
        if self._min_wind and not self._implicit:
            raise ValueError("LandIceSurface: minimum_wind_speed needs implicit_fluxes=True; "
                             "otherwise the fluxes are the state's")
        self._ice = LandIce(maximum_snow_ice_height=10 * thickness, albedo_ice=albedo, albedo_melt=albedo,
                            implicit_surface_flux=self._implicit)
        self._saturation_params = saturation_params()
        self._conductivity = get_constant('thermal_conductivity_of_solid_phase_as_ice', 'W/m/degK')
        # For the JAX path; the NumPy path looks these up at each call.
        self._jax_constants = dict(
            gas_constant=get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1'),
            heat_capacity=get_constant(
                'heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'),
            latent_heat=self._latent_heat,
            liquid_density=self._rho_water)
        self.input_properties = {
            **{name: {'dims': ['interface_levels', '*'], 'units': 'W m^-2'} for name in FLUXES},
            **({name: {'dims': ['mid_levels', '*'], 'units': units}
                for name, units in zip(AIR, AIR_UNITS)} if self._implicit else
               {name: {'dims': ['*'], 'units': 'W m^-2'} for name in TURBULENT_FLUXES}),
            **({'surface_air_pressure': {'dims': ['*'], 'units': 'Pa'},
                DRAG_COEFFICIENT: {'dims': ['*'], 'units': 'dimensionless'}} if self._implicit else {}),
            **({AIR_RESPONSE: {'dims': ['*'], 'units': 'm^2 s kg^-1'},
                AIR_TEMPERATURE_RESPONSE: {'dims': ['*'], 'units': 'K'},
                AIR_HUMIDITY_RESPONSE: {'dims': ['*'], 'units': 'kg kg^-1'}}
               if self._air_response else {}),
            'area_type': {'dims': ['*'], 'units': 'dimensionless'},
            'surface_temperature': {'dims': ['*'], 'units': 'degK'},
            'land_ice_column_temperature': {'dims': ['land_ice_levels', 'land_ice_columns'], 'units': 'degK'},
            'land_ice_thickness': {'dims': ['land_ice_columns'], 'units': 'm'},
            **{name: {'dims': ['*'], 'units': 'dimensionless'} for name in self._albedo_names},
        }
        self.diagnostic_properties = {
            'land_ice_ground_heat_flux': {'dims': ['*'], 'units': 'W m^-2'},
            **{name: {'dims': ['*'], 'units': 'dimensionless'} for name in self._albedo_names},
        }
        if self._implicit:
            self.diagnostic_properties.update({
                **{name: {'dims': ['*'], 'units': 'W m^-2'} for name in TURBULENT_FLUXES},
                'evaporation_rate': {'dims': ['*'], 'units': 'm s^-1'},
            })
        self._diagnostics = [ConstantDrag()] if diagnostics is None else list(diagnostics)
        if self._implicit:
            self.input_properties, _ = merge_diagnostic_properties(
                self.input_properties, self._diagnostics,
                parent_outputs=self.diagnostic_properties,
                list_supplied=LIST_SUPPLIED_QUANTITIES, parent_name="LandIceSurface")
        elif diagnostics is not None:
            raise ValueError(
                "LandIceSurface: diagnostics= makes the drag coefficient of the fluxes it "
                "computes (implicit_fluxes=True); with implicit_fluxes={!r} the fluxes are the "
                "state's and the list would be ignored".format(implicit_fluxes))
        super().__init__(**kwargs)

    def _linearised_fluxes(self, state, m, skin, list_out=None, xp=np):
        """Bulk sensible and latent fluxes at ``skin`` (the old top temperature) on the
        owned columns, and their derivatives with respect to it. ``xp`` is the array
        module; with ``jax.numpy`` the constants are those at construction."""
        if xp is np:
            def owned(value):
                return np.asarray(value, dtype=float)[m]
            saturation = huang_q_sat
            constants = dict(gas_constant=None, heat_capacity=None,
                             latent_heat=self._latent_heat, liquid_density=None)
        else:
            from ..._core.saturation_jax import huang_q_sat_and_slope_jax
            columns = np.flatnonzero(m)

            def owned(value):
                return xp.asarray(value)[columns]

            def saturation(temperature, pressure, params):
                return huang_q_sat_and_slope_jax(temperature, pressure, params)[0]
            constants = self._jax_constants
        air = {name: owned(state[name][0]) for name in AIR}
        surface_pressure = owned(state['surface_air_pressure'])
        source = list_out if list_out and DRAG_COEFFICIENT in list_out else state
        drag = owned(source[DRAG_COEFFICIENT])
        wind = lowest_level_wind_speed(air['northward_wind'], air['eastward_wind'], xp=xp,
                                       minimum=self._min_wind)
        density = lowest_level_air_density(air['air_pressure'], air['air_temperature'],
                                           gas_constant=constants['gas_constant'])
        q_sat = saturation(skin, surface_pressure, self._saturation_params)
        dq_sat = (saturation(skin + DQSAT_STEP, surface_pressure, self._saturation_params)
                  - saturation(skin - DQSAT_STEP, surface_pressure, self._saturation_params)
                  ) / (2.0 * DQSAT_STEP)
        response = owned(state[AIR_RESPONSE]) if self._air_response else 0.0
        # The no-flux values T1* = T1 - dT1 and q1* = q1 - dq1 of the boundary layer's response.
        air_temperature, air_humidity = air['air_temperature'], air['specific_humidity']
        if self._air_response:
            air_temperature = air_temperature - owned(state[AIR_TEMPERATURE_RESPONSE])
            air_humidity = air_humidity - owned(state[AIR_HUMIDITY_RESPONSE])
        bulk = bulk_fluxes(wind, skin, air_temperature, q_sat, air_humidity,
                           density, bulk_coefficient=drag,
                           latent_heat=constants['latent_heat'],
                           heat_capacity=constants['heat_capacity'],
                           liquid_density=constants['liquid_density'],
                           air_response=response)
        d_sensible, d_latent = bulk_flux_derivatives(wind, density, dq_sat,
                                                     bulk_coefficient=drag,
                                                     latent_heat=constants['latent_heat'],
                                                     heat_capacity=constants['heat_capacity'],
                                                     air_response=response)
        return {TURBULENT_FLUXES[0]: bulk['sensible_heat_flux'],
                TURBULENT_FLUXES[1]: bulk['latent_heat_flux'],
                'derivative_sensible': d_sensible, 'derivative_latent': d_latent}

    @property
    def _latent_heat(self):
        return get_constant('latent_heat_of_condensation', 'J kg^-1')

    @property
    def _rho_water(self):
        return get_constant('density_of_liquid_water', 'kg m^-3')

    def _owned(self, area_type):
        mask = np.isin(np.asarray(area_type).astype(str), self._area_types)
        if self._mask is None:
            self._mask = mask
        return self._mask

    def initial_fields(self, state):
        """Starting column temperature, thickness and land-ice surface temperature.

        The whole column and the owned cells' ``surface_temperature`` start at
        ``base_temperature``; the thickness is ``thickness``. Returns new
        DataArrays; ``state`` is not changed.
        """
        mask = np.isin(np.asarray(state['area_type'].values).astype(str), self._area_types)
        n = int(mask.sum())
        surface = state['surface_temperature']
        surface_values = surface.to_units('degK').values.copy()
        surface_values[mask] = self._base_temperature
        return {
            'land_ice_column_temperature': DataArray(
                np.full((self._levels, n), self._base_temperature),
                dims=('land_ice_levels', 'land_ice_columns'), attrs={'units': 'K'}),
            'land_ice_thickness': DataArray(np.full(n, self._thickness), dims=('land_ice_columns',),
                                            attrs={'units': 'm'}),
            'surface_temperature': DataArray(surface_values, dims=surface.dims, coords=surface.coords,
                                             attrs={'units': 'K'}),
        }

    def array_call(self, state, timestep):
        jax = any(is_jax_array(value) for value in state.values())
        if jax:
            if not self._implicit:
                raise NotImplementedError(
                    "LandIceSurface's implicit_fluxes=False has no JAX path")
            require_x64(*state.values())
            import jax.numpy as xp

            for member in self._diagnostics:
                if not getattr(member, "has_jax_kernel", False):
                    raise NotImplementedError(
                        "LandIceSurface's diagnostics option has no JAX path "
                        f"for {type(member).__name__}")
            latent_heat = self._jax_constants['latent_heat']
            rho_water = self._jax_constants['liquid_density']
        else:
            xp = np
            latent_heat, rho_water = self._latent_heat, self._rho_water

        m = self._owned(state['area_type'])
        n = int(m.sum())
        columns = np.flatnonzero(m)

        def put(base, values):
            """A new array: ``base`` with ``values`` on the owned columns."""
            if jax:
                return xp.asarray(base).at[columns].set(values)
            full = np.array(base, copy=True)
            full[m] = values
            return full

        temperature = state['land_ice_column_temperature']
        raw = {name: state[name][:, columns].T for name in FLUXES}
        if self._implicit:
            skin = xp.array(temperature[-1], dtype=float)
            list_out = run_diagnostics(self._diagnostics, state)
            linear = self._linearised_fluxes(state, m, skin, list_out, xp=xp)
            raw.update({name: linear[name] for name in TURBULENT_FLUXES})
            raw[SENSIBLE_FLUX_DERIVATIVE] = linear['derivative_sensible']
            raw[LATENT_FLUX_DERIVATIVE] = linear['derivative_latent']
        else:
            for name in TURBULENT_FLUXES:
                raw[name] = state[name][m]
        raw.update({
            'land_ice_thickness': xp.array(state['land_ice_thickness'], copy=True),
            'surface_snow_thickness': np.zeros(n),
            'area_type': np.full(n, 'land_ice'),
            'snow_and_ice_temperature': xp.array(temperature, copy=True),
            'soil_surface_temperature': np.full(n, self._base_temperature),
            'height_on_ice_interface_levels': np.repeat(
                np.linspace(0.0, self._thickness, self._levels)[:, None], n, axis=1),
        })
        ice_diagnostics, ice_outputs = self._ice.array_call(raw, timestep)
        new_temperature = xp.array(ice_outputs['snow_and_ice_temperature'], copy=True)
        surface_temperature = put(state['surface_temperature'], ice_outputs['surface_temperature'])
        diagnostics = {}
        for name in self._albedo_names:
            diagnostics[name] = put(state[name], ice_diagnostics['surface_albedo_for_direct_shortwave'])
        dz = self._thickness / (self._levels - 1)
        zeros = xp.zeros(surface_temperature.shape)
        # upward heat flux into the top layer from the ice below
        diagnostics['land_ice_ground_heat_flux'] = put(
            zeros, self._conductivity * (new_temperature[-2] - new_temperature[-1]) / dz)
        if self._implicit:
            change = xp.asarray(ice_outputs['surface_temperature'], dtype=float) - skin
            sensible = linear[TURBULENT_FLUXES[0]] + linear['derivative_sensible'] * change
            latent = linear[TURBULENT_FLUXES[1]] + linear['derivative_latent'] * change
            for name, values in zip(TURBULENT_FLUXES + ('evaporation_rate',),
                                    (sensible, latent, latent / (latent_heat * rho_water))):
                diagnostics[name] = put(zeros, values)
        outputs = {
            'surface_temperature': surface_temperature,
            'land_ice_column_temperature': new_temperature,
            'land_ice_thickness': xp.array(ice_outputs['land_ice_thickness'], copy=True),
        }
        return diagnostics, outputs
