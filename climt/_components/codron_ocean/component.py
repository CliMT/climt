"""The Codron (2012) two-layer "dynamical slab" ocean as a sympl Stepper."""
import copy

import numpy as np
from sympl import Stepper, get_constant

from ..._core.jax_support import is_jax_array, require_x64
from ..simcloud.condensation import huang_condensation_params, huang_q_sat
from .geometry import build_ocean_grid, to_model_order, to_ocean_order
from .kernels import (
    REGISTRY_DEFAULTS,
    OceanParameters,
    _SWITCH_FIELDS,
    max_stable_substep,
    ocean_step,
)

_JAX_PARAMETER_FIELDS = tuple(
    name for name in OceanParameters._fields if name not in _SWITCH_FIELDS
)
_DIFFUSION_BOUND_FIELDS = (
    "horizontal_diffusivity",
    "diffusivity_reference_depth",
    "mixed_layer_depth",
    "deep_layer_depth",
)

_LATLON = ["lat", "lon"]


def _field(units):
    return {"dims": _LATLON, "units": units}


class CodronOcean(Stepper):
    """Two-layer ocean with Ekman, Sverdrup and Gent-McWilliams transports.

    The surface layer (depth ``mixed_layer_depth``, temperature
    ``surface_temperature``) and the deep layer (depth ``deep_layer_depth``,
    temperature ``deep_ocean_temperature``) exchange heat through wind-driven
    and Gent-McWilliams mass fluxes on the faces of the atmosphere's grid,
    diffuse horizontally and mix when unstable (Codron 2012, Case 7b
    defaults). Only ``area_type == "sea"`` cells take part; land and sea-ice
    cells keep their values.

    Each call advances one coupling interval ``timestep``, forced by the mean
    ``surface_net_downward_heat_flux`` and wind stress over that interval.
    The ocean couples neighbouring columns, so it is stepped on the whole
    (lat, lon) grid by ``build_column_model(state, ..., steppers=[ocean])``
    and is refused with ``Scenarios``. It is never put in
    ``GFSDynamicalCore``'s component list.

    ``CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
    convective_adjustment=False)`` is a pure slab ocean.

    In a single column it must be configured as a slab (``ekman=False,
    gent_mcwilliams=False, diffusion=False``); nothing enforces it.
    """

    input_properties = {
        "latitude": _field("degrees_north"),
        "longitude": _field("degrees_east"),
        "area_type": _field("dimensionless"),
        "surface_temperature": _field("degK"),
        "deep_ocean_temperature": _field("degK"),
        "surface_net_downward_heat_flux": _field("W m^-2"),
        "surface_downward_eastward_stress": _field("N m^-2"),
        "surface_downward_northward_stress": _field("N m^-2"),
        "surface_air_pressure": _field("Pa"),
        "surface_specific_humidity": _field("kg/kg"),
    }

    output_properties = {
        "surface_temperature": _field("degK"),
        "deep_ocean_temperature": _field("degK"),
    }

    diagnostic_properties = {
        "surface_specific_humidity": _field("kg/kg"),
        "ocean_heat_convergence_from_ekman": _field("W m^-2"),
        "ocean_heat_convergence_from_gent_mcwilliams": _field("W m^-2"),
        "ocean_heat_convergence_from_diffusion": _field("W m^-2"),
        "ocean_upward_mass_flux": _field("kg m^-2 s^-1"),
        "ocean_mixed_layer_heat_convergence": _field("W m^-2"),
        "ocean_freezing_floor_heat_flux": _field("W m^-2"),
    }

    # Read by build_column_model's scenario guard: the transports couple
    # neighbouring columns, so independent scenario columns are refused.
    couples_columns = True
    # A JAX array anywhere in the state selects kernels_jax.ocean_step_jax.
    has_jax_kernel = True

    def __init__(self, mixed_layer_depth=50.0, deep_layer_depth=150.0,
                 ekman_friction=1e-5, ekman=True, sverdrup=True,
                 gent_mcwilliams=True, substep_seconds=3600.0,
                 gm_diffusivity=2000.0, gm_max_slope=2e-3,
                 gm_vertical_scale=500.0, gm_minimum_stratification=0.25,
                 horizontal_diffusivity=8000.0,
                 diffusivity_reference_depth=50.0, diffusion=True,
                 convective_adjustment=True, minimum_temperature=None,
                 prescribed_heat_convergence=False, **kwargs):
        """
        Args:
            mixed_layer_depth (float): Surface-layer depth Hs, m.
            deep_layer_depth (float): Deep-layer depth Hd, m.
            ekman_friction (float): ε, s^-1; sets the near-equator weight.
            ekman (bool): Apply the wind-driven (Ekman) transport.
            sverdrup (bool): Add the curl-driven (Sverdrup) term near the
                equator; False gives Codron's Eq. 3 exactly.
            gent_mcwilliams (bool): Apply the Gent-McWilliams transport.
            substep_seconds (float): Longest transport/diffusion sub-step, s.
            gm_diffusivity (float): κ, m^2 s^-1.
            gm_max_slope (float): Largest isopycnal slope σ_max.
            gm_vertical_scale (float): L_gm, m.
            gm_minimum_stratification (float): Floor on Ts - Td at faces, K.
            horizontal_diffusivity (float): D, m^2 s^-1.
            diffusivity_reference_depth (float): L_ref, m; the diffusivity
                applied is D · L_ref / (Hs + Hd).
            diffusion (bool): Apply horizontal diffusion.
            convective_adjustment (bool): Mix the layers where Td > Ts.
            minimum_temperature (float or None): Floor on both layer
                temperatures, K, applied last in each step; the heat it adds
                is reported as ``ocean_freezing_floor_heat_flux``. None
                (default) applies no floor.
            prescribed_heat_convergence (bool): Read the input
                ``ocean_heat_transport_convergence`` (W m^-2), the prescribed
                q-flux (the name ``SlabSurface`` reads), and add it to the
                mixed layer with the surface flux.

        The density and heat capacity of sea water are the registry's
        ``density_of_sea_water`` and ``heat_capacity_of_sea_water``, read when
        the component is built; change them with ``sympl.set_constant``.
        """
        self._params = OceanParameters(
            mixed_layer_depth=float(mixed_layer_depth),
            deep_layer_depth=float(deep_layer_depth),
            ekman_friction=float(ekman_friction),
            ekman=bool(ekman),
            sverdrup=bool(sverdrup),
            gent_mcwilliams=bool(gent_mcwilliams),
            substep_seconds=float(substep_seconds),
            gm_diffusivity=float(gm_diffusivity),
            gm_max_slope=float(gm_max_slope),
            gm_vertical_scale=float(gm_vertical_scale),
            gm_minimum_stratification=float(gm_minimum_stratification),
            horizontal_diffusivity=float(horizontal_diffusivity),
            diffusivity_reference_depth=float(diffusivity_reference_depth),
            diffusion=bool(diffusion),
            convective_adjustment=bool(convective_adjustment),
            minimum_temperature=(float("-inf") if minimum_temperature is None
                                 else float(minimum_temperature)),
        )
        self._prescribed = bool(prescribed_heat_convergence)
        if self._prescribed:
            self.input_properties = dict(
                self.input_properties,
                ocean_heat_transport_convergence=_field("W m^-2"))
        self._grid = None
        self._grid_key = None
        self._jax_grid = None
        self._sat_params = huang_condensation_params()
        super(CodronOcean, self).__init__(**kwargs)

    #: Traced fields that are physical constants read from the registry when the
    #: component is built. They stay out of ``jax_parameters()`` (so a model's
    #: ``params`` hold only tunable numbers) but ``with_jax_parameters`` accepts them.
    jax_constant_fields = tuple(REGISTRY_DEFAULTS)

    def jax_parameters(self):
        """Return the OceanParameters fields traced by the JAX kernel."""
        return {name: float(getattr(self._params, name)) for name in _JAX_PARAMETER_FIELDS
                if name not in self.jax_constant_fields}

    def with_jax_parameters(self, values):
        """Return a shallow copy with the named JAX parameters replaced."""
        cls = type(self)
        for name in values:
            if name not in _JAX_PARAMETER_FIELDS:
                raise ValueError(
                    "{} does not declare {!r} as a JAX parameter; "
                    "declared: {}".format(cls.__name__, name, ", ".join(_JAX_PARAMETER_FIELDS))
                )
        new = copy.copy(self)
        new._params = self._params._replace(**values)
        return new

    #: Inputs read host-side, as NumPy, to build the ocean grid. Compiled
    #: builders pass them as static arrays and never trace them.
    host_inputs = ("latitude", "longitude", "area_type")

    def prepare_grid(self, state):
        """Build (or reuse) the ocean grid for ``state``'s ``host_inputs``.

        Compiled builders call it once when they are built, so an unstable
        ``substep_seconds`` is refused then, and the grid is cached for the run.
        """
        return self._ocean_grid(state)

    def _ocean_grid(self, state):
        """The cached OceanGrid, rebuilt when the grid or land-sea mask changes."""
        latitude = np.asarray(state["latitude"], dtype=float)
        longitude = np.asarray(state["longitude"], dtype=float)
        area_type = np.asarray(state["area_type"]).astype(str)
        radius = get_constant("planetary_radius", "m")
        rotation_rate = get_constant("planetary_rotation_rate", "s^-1")
        key = self._grid_key
        if (key is None
                or not np.array_equal(key[0], latitude)
                or not np.array_equal(key[1], longitude)
                or not np.array_equal(key[2], area_type)
                or key[3] != (radius, rotation_rate)):
            grid = build_ocean_grid(latitude, longitude, area_type,
                                    radius, rotation_rate)
            if self._params.diffusion and not any(
                    is_jax_array(getattr(self._params, name))
                    for name in _DIFFUSION_BOUND_FIELDS):
                bound = max_stable_substep(grid, self._params)
                if self._params.substep_seconds > bound:
                    nlat, nlon = grid.sea.shape
                    raise ValueError(
                        "CodronOcean: substep_seconds={} s is unstable for explicit "
                        "diffusion on this {} x {} (nlon x nlat) grid; the largest "
                        "stable substep_seconds is {:.1f} s.".format(
                            self._params.substep_seconds, nlon, nlat, bound))
            self._grid = grid
            self._jax_grid = None
            self._grid_key = (latitude.copy(), longitude.copy(), area_type.copy(),
                              (radius, rotation_rate))
        return self._grid

    def array_call(self, state, timestep):
        use_jax = any(is_jax_array(v) for v in state.values())
        if use_jax:
            require_x64(*state.values())
        # Built host-side from NumPy latitude, longitude and area_type; this
        # also runs the diffusion stability guard on either path.
        grid = self._ocean_grid(state)
        # A plain float: UnytTimeDelta.total_seconds() is a unyt quantity.
        dt = float(timestep.total_seconds())
        if use_jax:
            return self._array_call_jax(state, grid, dt)

        def ocean(name):
            return to_ocean_order(np.asarray(state[name], dtype=float), grid)

        def model(x):
            return np.ascontiguousarray(to_model_order(x, grid))

        forcing = {
            "net_downward_heat_flux": ocean("surface_net_downward_heat_flux"),
            "tau_x": ocean("surface_downward_eastward_stress"),
            "tau_y": ocean("surface_downward_northward_stress"),
        }
        if self._prescribed:
            forcing["prescribed_heat_convergence"] = ocean(
                "ocean_heat_transport_convergence")
        ts, td, diags = ocean_step(ocean("surface_temperature"),
                                   ocean("deep_ocean_temperature"),
                                   forcing, grid, self._params, dt)
        ts, td = model(ts), model(td)

        q_old = np.asarray(state["surface_specific_humidity"], dtype=float)
        q_sat = huang_q_sat(ts, np.asarray(state["surface_air_pressure"], dtype=float),
                            self._sat_params)
        sea = model(grid.sea) > 0

        diagnostics = {
            "surface_specific_humidity": np.where(sea, q_sat, q_old),
            "ocean_heat_convergence_from_ekman": model(diags["ekman"]),
            "ocean_heat_convergence_from_gent_mcwilliams":
                model(diags["gent_mcwilliams"]),
            "ocean_heat_convergence_from_diffusion": model(diags["diffusion"]),
            "ocean_upward_mass_flux": model(diags["upward_mass_flux"]),
            "ocean_mixed_layer_heat_convergence": model(diags["mixed_layer"]),
            "ocean_freezing_floor_heat_flux": model(diags["floor"]),
        }
        outputs = {"surface_temperature": ts, "deep_ocean_temperature": td}
        return diagnostics, outputs

    def _array_call_jax(self, state, grid, dt):
        """``array_call`` on JAX arrays. The latitude flips stay outside ``jit``:
        ``to_ocean_order``/``to_model_order`` slice the arrays host-side."""
        import jax.numpy as jnp

        from ..simcloud.condensation_jax import huang_q_sat_and_slope_jax
        from .kernels_jax import grid_to_jax, ocean_step_jax

        if self._jax_grid is None:
            self._jax_grid = grid_to_jax(grid)
        jgrid = self._jax_grid

        def ocean(name):
            return to_ocean_order(jnp.asarray(state[name], dtype=float), grid)

        def model(x):
            return to_model_order(x, grid)

        forcing = {
            "net_downward_heat_flux": ocean("surface_net_downward_heat_flux"),
            "tau_x": ocean("surface_downward_eastward_stress"),
            "tau_y": ocean("surface_downward_northward_stress"),
        }
        if self._prescribed:
            forcing["prescribed_heat_convergence"] = ocean(
                "ocean_heat_transport_convergence")
        ts, td, diags = ocean_step_jax(ocean("surface_temperature"),
                                       ocean("deep_ocean_temperature"),
                                       forcing, jgrid, self._params, dt)
        ts, td = model(ts), model(td)

        q_old = jnp.asarray(state["surface_specific_humidity"], dtype=float)
        p_surf = jnp.asarray(state["surface_air_pressure"], dtype=float)
        sea = model(grid.sea) > 0
        # Evaluate q_sat on finite stand-ins off the sea, so a NaN land value
        # cannot reach the gradient through the branch jnp.where discards.
        q_sat, _ = huang_q_sat_and_slope_jax(
            jnp.where(sea, ts, 300.0),
            jnp.where(sea, p_surf, 1.0e5),
            self._sat_params,
        )

        diagnostics = {
            "surface_specific_humidity": jnp.where(sea, q_sat, q_old),
            "ocean_heat_convergence_from_ekman": model(diags["ekman"]),
            "ocean_heat_convergence_from_gent_mcwilliams":
                model(diags["gent_mcwilliams"]),
            "ocean_heat_convergence_from_diffusion": model(diags["diffusion"]),
            "ocean_upward_mass_flux": model(diags["upward_mass_flux"]),
            "ocean_mixed_layer_heat_convergence": model(diags["mixed_layer"]),
            "ocean_freezing_floor_heat_flux": model(diags["floor"]),
        }
        outputs = {"surface_temperature": ts, "deep_ocean_temperature": td}
        return diagnostics, outputs
