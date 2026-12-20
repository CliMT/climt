import copy
from typing import NamedTuple

import numpy as np
from sympl import Stepper, get_constant, initialize_numpy_arrays_with_properties

from ..._core.backend import jit_compile, prange
from ..._core.condensibles import get_condensible_constants
from ..._core.jax_support import is_jax_array, require_x64
from ..simple_boundary_layer.component import _FLUX_MODES, _diffuse_profile
from .stability import interface_c, mixing_length, stability_function, surface_c


class StableBoundaryLayerParams(NamedTuple):
    Rd: float
    Cp: float
    g: float
    k: float
    Lv: float
    eps_v: float
    z0: float
    P0: float
    b: float
    c_star_m: float
    c_star_h: float
    R: float
    lam: float
    gust: float
    s_min: float


@jit_compile(parallel=True)
def _stable_boundary_layer_kernel(
    air_temperature, surface_temperature, air_pressure, air_pressure_int,
    surface_pressure, specific_humidity, surface_humidity, northward_wind,
    eastward_wind, sensible_heat_flux, latent_heat_flux,
    new_air_temperature, new_specific_humidity, new_northward_wind,
    new_eastward_wind, north_wind_stress, east_wind_stress,
    applied_sensible_flux, applied_latent_flux,
    params, num_cols, timestep, flux_mode, diffuse_dse, long_tail,
):
    Rd = params.Rd
    Cp = params.Cp
    g = params.g
    k = params.k
    eps_v = params.eps_v
    kappa = Rd / Cp

    for col in prange(num_cols):
        T = air_temperature[:, col]
        p = air_pressure[:, col]
        p_int = air_pressure_int[:, col]
        q = specific_humidity[:, col]
        v = northward_wind[:, col]
        u = eastward_wind[:, col]
        ps = surface_pressure[col]
        Ts = surface_temperature[col]
        qs = surface_humidity[col]
        nlev = T.shape[0]

        # Heights of the mid levels above the surface (hypsometric).
        z_mid = np.zeros(nlev)
        z_mid[0] = Rd * (1.0 + eps_v * q[0]) * T[0] / g * np.log(ps / p[0])
        for i in range(1, nlev):
            T_int = 0.5 * (T[i - 1] + T[i])
            q_int = 0.5 * (q[i - 1] + q[i])
            z_mid[i] = z_mid[i - 1] + (
                Rd * (1.0 + eps_v * q_int) * T_int / g * np.log(p[i - 1] / p[i]))
        if diffuse_dse:
            geopotential_T = g * z_mid / Cp
        else:
            geopotential_T = np.zeros(nlev)

        theta_v = T * np.power(params.P0 / p, kappa) * (1.0 + eps_v * q)
        theta_v_s = Ts * np.power(params.P0 / ps, kappa) * (1.0 + eps_v * qs)

        # Interfaces between mid levels i and i + 1: density, Ri, K (eqs. 21-24).
        n = nlev - 1
        rho = np.zeros(n)
        K_m = np.zeros(n)
        K_h = np.zeros(n)
        for i in range(n):
            T_int = 0.5 * (T[i] + T[i + 1])
            q_int = 0.5 * (q[i] + q[i + 1])
            rho[i] = p_int[i + 1] / (Rd * (1.0 + eps_v * q_int) * T_int)
            dz = z_mid[i + 1] - z_mid[i]
            z = 0.5 * (z_mid[i] + z_mid[i + 1])
            du = u[i + 1] - u[i]
            dv = v[i + 1] - v[i]
            shear = np.sqrt((du * du + dv * dv) / (dz * dz) + params.s_min * params.s_min)
            theta_mean = 0.5 * (theta_v[i] + theta_v[i + 1])
            Ri = g * (theta_v[i + 1] - theta_v[i]) / (theta_mean * shear * shear * dz)
            length = mixing_length(z, k, params.lam)
            # Eq. 24 takes the lower level as z; l takes the interface height.
            c_m = interface_c(length, z_mid[i], z_mid[i + 1], params.b, params.c_star_m)
            c_h = interface_c(length, z_mid[i], z_mid[i + 1], params.b, params.c_star_h)
            K_m[i] = length * length * shear * stability_function(Ri, c_m, params.b, long_tail)
            K_h[i] = length * length * shear * stability_function(Ri, c_h, params.b, long_tail)

        # Surface layer (eqs. 11-14, 20): bulk Ri at the lowest mid level.
        z1 = z_mid[0]
        wind = np.sqrt(u[0] * u[0] + v[0] * v[0] + params.gust * params.gust)
        log_z = np.log(z1 / params.z0)
        a2 = k * k / (log_z * log_z)
        Ri_B = g * z1 * (theta_v[0] - theta_v_s) / (theta_v_s * wind * wind)
        C_m = a2 * stability_function(
            Ri_B, surface_c(a2, z1, params.z0, params.b, params.c_star_m), params.b, long_tail)
        C_h = a2 * stability_function(
            Ri_B, surface_c(a2, z1, params.z0, params.b, params.c_star_h), params.b,
            long_tail) / params.R
        rho_1 = p[0] / (Rd * (1.0 + eps_v * q[0]) * T[0])
        conductance_m = rho_1 * C_m * wind
        conductance_h = rho_1 * C_h * wind

        dp0 = p_int[0] - p_int[1]
        beta_m = g * conductance_m * timestep / dp0
        beta_h = g * conductance_h * timestep / dp0
        if flux_mode == 1:
            exchange_h = beta_h
            source_T = beta_h * Ts
            source_q = beta_h * qs
        elif flux_mode == 2:
            exchange_h = 0.0
            source_T = g * timestep * sensible_heat_flux[col] / (Cp * dp0)
            source_q = g * timestep * latent_heat_flux[col] / (params.Lv * dp0)
        else:
            exchange_h = 0.0
            source_T = 0.0
            source_q = 0.0
        exchange_m = 0.0 if flux_mode == 0 else beta_m

        new_air_temperature[:, col] = _diffuse_profile(
            T + geopotential_T, p, p_int, rho, K_h, timestep, g, exchange_h, source_T,
        ) - geopotential_T
        new_specific_humidity[:, col] = _diffuse_profile(
            q, p, p_int, rho, K_h, timestep, g, exchange_h, source_q)
        new_northward_wind[:, col] = _diffuse_profile(
            v, p, p_int, rho, K_m, timestep, g, exchange_m, 0.0)
        new_eastward_wind[:, col] = _diffuse_profile(
            u, p, p_int, rho, K_m, timestep, g, exchange_m, 0.0)

        applied_sensible_flux[col] = Cp * conductance_h * (
            Ts - new_air_temperature[0, col] - geopotential_T[0])
        applied_latent_flux[col] = params.Lv * conductance_h * (
            qs - new_specific_humidity[0, col])
        north_wind_stress[col] = conductance_m * new_northward_wind[0, col]
        east_wind_stress[col] = conductance_m * new_eastward_wind[0, col]


_STABLE_FUNCTIONS = ('long_tail', 'louis1979')


class StableBoundaryLayer(Stepper):
    """A boundary layer that stays coupled to the surface under strong stability.

    Written by Shijil Amin (MS thesis, IISER Pune, 2025, Sect. 2.2) for the
    night side of tidally locked planets, where ``SimpleBoundaryLayer``
    (Frierson et al. 2006) cuts the surface off from the air: its drag goes to
    zero once the bulk Richardson number passes its critical value, and its
    diffusion stops at a diagnosed boundary-layer top.

    The physics is Louis (1979). One stability function F(Ri) scales the
    neutral surface exchange coefficient (bulk Ri of the lowest level,
    eqs. 11-14, 20) and the diffusivity ``K = l^2 |dv/dz| F(Ri)`` at every
    interface (local Ri, eqs. 21-24), with Blackadar's mixing length. There is
    no boundary-layer top: K becomes small where the air is stable.

    Changes from Louis (1979) and from Shijil's original code (see the user
    guide):

    * ``stable_function='long_tail'`` (default):
      ``F = 1 / (1 + 2 b' Ri / sqrt(1 + Ri))``. Louis's eq. 15,
      ``1 / (1 + b' Ri)^2`` (``'louis1979'``), has the same slope at
      neutral but falls as ``Ri^-2``, so the downward heat flux peaks at
      ``b' Ri = 1`` and then falls as the inversion strengthens. With the long
      tail it keeps growing.
    * Eq. 24 is used with its units misprint corrected:
      ``((z + dz)/z)^(1/3)``, not ``(z + dz/z)^(1/3)``.
    * Calm air: the wind and the shear get ``gustiness`` and
      ``minimum_shear`` added in quadrature (smooth), in place of Shijil's
      5 m/s floors. The shear floor is per metre, so the background mixing
      does not depend on layer thickness.
    * Heat and moisture use ``C* = 5.3`` and the neutral ratio ``R = 0.74``
      (Louis's values), momentum ``C* = 7.4``. No Ri clamps, flux caps or
      zeroing of small diffusivities.

    Surface fluxes enter as in ``SimpleBoundaryLayer`` (``surface_fluxes``
    ``'bulk'``, ``'external'`` or ``None``), applied implicitly by the same
    solver, and heat is diffused as dry static energy by default.
    """

    has_jax_kernel = True

    input_properties = {
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa'},
        'air_pressure_on_interface_levels': {
            'dims': ['interface_levels', '*'], 'units': 'Pa'},
        'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'surface_air_pressure': {'dims': ['*'], 'units': 'Pa'},
        'surface_temperature': {'dims': ['*'], 'units': 'degK'},
        'surface_specific_humidity': {'dims': ['*'], 'units': 'kg/kg'},
    }

    output_properties = {
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
    }

    diagnostic_properties = {
        'surface_downward_northward_stress': {'dims': ['*'], 'units': 'Pa'},
        'surface_downward_eastward_stress': {'dims': ['*'], 'units': 'Pa'},
    }

    def __init__(self, surface_fluxes='bulk', roughness_length=3.21e-5,
                 stability_constant=9.4,
                 louis_c_star_momentum=7.4, louis_c_star_heat=5.3,
                 neutral_drag_ratio=0.74, asymptotic_mixing_length=100.0,
                 gustiness=1.0, minimum_shear=1e-3, stable_function='long_tail',
                 diffuse='dry_static_energy', **kwargs):
        """
        Args:
            surface_fluxes: ``'bulk'``, ``'external'`` or ``None``, as in
                ``SimpleBoundaryLayer``. In ``'external'`` mode momentum still
                uses this component's drag.
            roughness_length: z0 (m).
            stability_constant: Louis's b; the stable branch uses b' = b/2,
                which keeps F and dF/dRi continuous at Ri = 0.
            louis_c_star_momentum, louis_c_star_heat: Louis's C* in the
                unstable coefficient c (eqs. 20, 24).
            neutral_drag_ratio: R, the ratio of the neutral momentum and heat
                exchange coefficients; heat and moisture use a^2 F / R.
            asymptotic_mixing_length: lambda (m) in l = kz / (1 + kz/lambda).
            gustiness: velocity (m/s) added in quadrature to the lowest-level
                wind.
            minimum_shear: shear (s^-1) added in quadrature to the resolved
                shear at every interface.
            stable_function: ``'long_tail'`` or ``'louis1979'``.
            diffuse: ``'dry_static_energy'`` or ``'temperature'``.
        """
        if surface_fluxes not in _FLUX_MODES:
            raise ValueError(
                "surface_fluxes must be 'bulk', 'external' or None, got %r"
                % (surface_fluxes,))
        if stable_function not in _STABLE_FUNCTIONS:
            raise ValueError(
                "stable_function must be 'long_tail' or 'louis1979', got %r"
                % (stable_function,))
        if not gustiness > 0.0 or not minimum_shear > 0.0:
            raise ValueError(
                "gustiness and minimum_shear must be positive (calm air divides "
                "by them), got %r and %r" % (gustiness, minimum_shear))
        if diffuse not in ('temperature', 'dry_static_energy'):
            raise ValueError(
                "diffuse must be 'temperature' or 'dry_static_energy', got %r"
                % (diffuse,))
        self._surface_fluxes = surface_fluxes
        self._flux_mode = _FLUX_MODES[surface_fluxes]
        self._long_tail = stable_function == 'long_tail'
        self._diffuse_dse = diffuse == 'dry_static_energy'
        self._z0 = roughness_length
        self._b = stability_constant
        self._c_star_m = louis_c_star_momentum
        self._c_star_h = louis_c_star_heat
        self._R = neutral_drag_ratio
        self._lam = asymptotic_mixing_length
        self._gust = gustiness
        self._s_min = minimum_shear

        if surface_fluxes == 'bulk':
            self.diagnostic_properties = dict(self.diagnostic_properties)
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                self.diagnostic_properties[name] = {'dims': ['*'], 'units': 'W m^-2'}
        elif surface_fluxes == 'external':
            self.input_properties = dict(self.input_properties)
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                self.input_properties[name] = {'dims': ['*'], 'units': 'W m^-2'}
        rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        condensible = get_condensible_constants()
        self._params = StableBoundaryLayerParams(
            Rd=rd,
            Cp=get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'),
            g=get_constant('gravitational_acceleration', 'm s^-2'),
            k=get_constant('von_karman_constant', 'dimensionless'),
            Lv=condensible.Lv,
            eps_v=condensible.Rv / rd - 1.0,
            z0=self._z0,
            # Cancels out of the Richardson numbers; read so no constant is a keyword.
            P0=get_constant('reference_air_pressure', 'Pa'), b=self._b, c_star_m=self._c_star_m,
            c_star_h=self._c_star_h, R=self._R, lam=self._lam, gust=self._gust,
            s_min=self._s_min,
        )
        super(StableBoundaryLayer, self).__init__(**kwargs)

    #: Traced fields that are physical constants read from the registry when the
    #: component is built. They stay out of ``jax_parameters()`` (so a model's
    #: ``params`` hold only tunable numbers) but ``with_jax_parameters`` accepts them.
    jax_constant_fields = ("Rd", "Cp", "g", "k", "Lv", "eps_v", "P0")

    def jax_parameters(self):
        """Return the StableBoundaryLayerParams fields traced by the JAX kernel."""
        return {
            name: float(getattr(self._params, name))
            for name in StableBoundaryLayerParams._fields
            if name not in self.jax_constant_fields
        }

    def with_jax_parameters(self, values):
        """Return a shallow copy with the named JAX parameters replaced."""
        cls = type(self)
        declared = StableBoundaryLayerParams._fields
        for name in values:
            if name not in declared:
                raise ValueError(
                    "{} does not declare {!r} as a JAX parameter; "
                    "declared: {}".format(cls.__name__, name, ", ".join(declared))
                )
        new = copy.copy(self)
        new._params = self._params._replace(**values)
        return new

    def array_call(self, state, timestep):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            return self._array_call_jax(state, timestep)

        num_cols = state['air_temperature'].shape[1]
        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties)
        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties)

        zeros = np.zeros(num_cols)
        if self._flux_mode == 2:
            sensible = state['surface_upward_sensible_heat_flux']
            latent = state['surface_upward_latent_heat_flux']
        else:
            sensible = latent = zeros
        if self._flux_mode == 1:
            applied_sensible = diagnostics['surface_upward_sensible_heat_flux']
            applied_latent = diagnostics['surface_upward_latent_heat_flux']
        else:
            applied_sensible = np.zeros(num_cols)
            applied_latent = np.zeros(num_cols)

        _stable_boundary_layer_kernel(
            state['air_temperature'], state['surface_temperature'],
            state['air_pressure'], state['air_pressure_on_interface_levels'],
            state['surface_air_pressure'], state['specific_humidity'],
            state['surface_specific_humidity'], state['northward_wind'],
            state['eastward_wind'], sensible, latent,
            new_state['air_temperature'], new_state['specific_humidity'],
            new_state['northward_wind'], new_state['eastward_wind'],
            diagnostics['surface_downward_northward_stress'],
            diagnostics['surface_downward_eastward_stress'],
            applied_sensible, applied_latent,
            self._params, num_cols,
            # A plain float: Pyodide has no numba, and a unyt quantity would
            # carry seconds into the solver's dimensionless diagonal.
            float(timestep.total_seconds()),
            self._flux_mode, self._diffuse_dse, self._long_tail,
        )
        return diagnostics, new_state

    def _array_call_jax(self, state, timestep):
        import jax.numpy as jnp

        from .kernels_jax import stable_boundary_layer_jax

        T = jnp.asarray(state['air_temperature'])
        orig_shape = T.shape
        nlev = orig_shape[0]
        col_shape = orig_shape[1:]
        T_2d = T.reshape(nlev, -1)
        ncol = T_2d.shape[1]

        zeros = jnp.zeros((ncol,), dtype=T.dtype)
        if self._flux_mode == 2:
            sensible = jnp.asarray(state['surface_upward_sensible_heat_flux']).reshape(ncol)
            latent = jnp.asarray(state['surface_upward_latent_heat_flux']).reshape(ncol)
        else:
            sensible = latent = zeros

        res = stable_boundary_layer_jax(
            T_2d,
            jnp.asarray(state['surface_temperature']).reshape(ncol),
            jnp.asarray(state['air_pressure']).reshape(nlev, ncol),
            jnp.asarray(state['air_pressure_on_interface_levels']).reshape(nlev + 1, ncol),
            jnp.asarray(state['surface_air_pressure']).reshape(ncol),
            jnp.asarray(state['specific_humidity']).reshape(nlev, ncol),
            jnp.asarray(state['surface_specific_humidity']).reshape(ncol),
            jnp.asarray(state['northward_wind']).reshape(nlev, ncol),
            jnp.asarray(state['eastward_wind']).reshape(nlev, ncol),
            sensible,
            latent,
            self._params,
            float(timestep.total_seconds()),
            self._flux_mode,
            self._diffuse_dse,
            self._long_tail,
        )

        new_state = {
            'air_temperature': res['air_temperature'].reshape(orig_shape),
            'specific_humidity': res['specific_humidity'].reshape(orig_shape),
            'northward_wind': res['northward_wind'].reshape(orig_shape),
            'eastward_wind': res['eastward_wind'].reshape(orig_shape),
        }
        diagnostics = {
            'surface_downward_northward_stress':
                res['surface_downward_northward_stress'].reshape(col_shape),
            'surface_downward_eastward_stress':
                res['surface_downward_eastward_stress'].reshape(col_shape),
        }
        if self._flux_mode == 1:
            diagnostics['surface_upward_sensible_heat_flux'] = (
                res['surface_upward_sensible_heat_flux'].reshape(col_shape)
            )
            diagnostics['surface_upward_latent_heat_flux'] = (
                res['surface_upward_latent_heat_flux'].reshape(col_shape)
            )
        return diagnostics, new_state
