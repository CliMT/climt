"""LandIceSurface: LandIce stepped on the land-ice columns of a model state."""
import numpy as np
from sympl import DataArray, Stepper, get_constant

from .component import LandIce

RRTMG_ALBEDOS = ('surface_albedo_for_direct_shortwave', 'surface_albedo_for_diffuse_shortwave',
                 'surface_albedo_for_direct_near_infrared', 'surface_albedo_for_diffuse_near_infrared')
FLUXES = ('downwelling_shortwave_flux_in_air', 'upwelling_shortwave_flux_in_air',
          'downwelling_longwave_flux_in_air', 'upwelling_longwave_flux_in_air')
TURBULENT_FLUXES = ('surface_upward_sensible_heat_flux', 'surface_upward_latent_heat_flux')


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

    The albedo stays ``albedo`` while melting: no snowfall brightens a melted
    surface again.

    Off the owned columns, ``surface_temperature`` and the albedos are returned
    as given (new arrays) and ``land_ice_ground_heat_flux`` is 0. With
    ``albedo_names=()`` (grey radiation, no albedos in the state) no albedo
    fields are read or written. Nothing it is given is mutated.
    """

    input_properties = {}       # set per instance: depends on albedo_names
    diagnostic_properties = {}
    output_properties = {
        'surface_temperature': {'dims': ['*'], 'units': 'degK'},
        'land_ice_column_temperature': {'dims': ['land_ice_levels', 'land_ice_columns'], 'units': 'degK'},
        'land_ice_thickness': {'dims': ['land_ice_columns'], 'units': 'm'},
    }

    def __init__(self, thickness=100.0, levels=2000, albedo=0.6, base_temperature=250.0,
                 area_types=('land_ice',), albedo_names=RRTMG_ALBEDOS, **kwargs):
        """
        Args:
            thickness (float): ice thickness in m.
            levels (int): number of ice levels (layer depth = thickness / levels).
            albedo (float): bare-ice albedo, also while melting.
            base_temperature (float): column base temperature (K), and the start temperature.
            area_types (tuple of str): the ``area_type`` values whose columns are land ice.
            albedo_names (tuple of str): albedo fields to set on the land-ice columns;
                ``()`` for grey runs.
        """
        self._thickness = thickness
        self._levels = levels
        self._base_temperature = base_temperature
        self._area_types = tuple(area_types)
        self._albedo_names = tuple(albedo_names)
        self._mask = None
        self._ice = LandIce(maximum_snow_ice_height=10 * thickness, albedo_ice=albedo, albedo_melt=albedo)
        self._conductivity = get_constant('thermal_conductivity_of_solid_phase_as_ice', 'W/m/degK')
        self.input_properties = {
            **{name: {'dims': ['interface_levels', '*'], 'units': 'W m^-2'} for name in FLUXES},
            **{name: {'dims': ['*'], 'units': 'W m^-2'} for name in TURBULENT_FLUXES},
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
        super().__init__(**kwargs)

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
        m = self._owned(state['area_type'])
        n = int(m.sum())
        temperature = state['land_ice_column_temperature']
        raw = {name: state[name][:, m].T for name in FLUXES}
        for name in TURBULENT_FLUXES:
            raw[name] = state[name][m]
        raw.update({
            'land_ice_thickness': np.array(state['land_ice_thickness'], copy=True),
            'surface_snow_thickness': np.zeros(n),
            'area_type': np.full(n, 'land_ice'),
            'snow_and_ice_temperature': np.array(temperature, copy=True),
            'soil_surface_temperature': np.full(n, self._base_temperature),
            'height_on_ice_interface_levels': np.repeat(
                np.linspace(0.0, self._thickness, self._levels)[:, None], n, axis=1),
        })
        ice_diagnostics, ice_outputs = self._ice.array_call(raw, timestep)
        new_temperature = np.array(ice_outputs['snow_and_ice_temperature'], copy=True)
        surface_temperature = np.array(state['surface_temperature'], copy=True)
        surface_temperature[m] = ice_outputs['surface_temperature']
        diagnostics = {}
        for name in self._albedo_names:
            values = np.array(state[name], copy=True)
            values[m] = ice_diagnostics['surface_albedo_for_direct_shortwave']
            diagnostics[name] = values
        dz = self._thickness / self._levels
        ground = np.zeros(surface_temperature.shape)
        # upward heat flux into the top layer from the ice below
        ground[m] = self._conductivity * (new_temperature[-2] - new_temperature[-1]) / dz
        diagnostics['land_ice_ground_heat_flux'] = ground
        outputs = {
            'surface_temperature': surface_temperature,
            'land_ice_column_temperature': new_temperature,
            'land_ice_thickness': np.array(ice_outputs['land_ice_thickness'], copy=True),
        }
        return diagnostics, outputs
