import copy

import numpy as np
from sympl import Stepper, get_constant, initialize_numpy_arrays_with_properties

from ..._core.backend import jit_compile, prange
from ..._core.condensibles import get_condensible_constants
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.jax_support import is_jax_array, require_x64
from ..._core.surface_fluxes import (
    LATENT_FLUX_CORRECTION,
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION,
    SENSIBLE_FLUX_DERIVATIVE,
    bulk_conductance,
    bulk_flux_derivatives,
    bulk_fluxes,
    bulk_stress,
)
from ..simcloud.condensation import huang_condensation_params, huang_q_sat
from ..simple_boundary_layer.component import (
    _EVAP_EFF_NAME,
    _FLUX_MODES,
    DQSAT_STEP,
    _diffuse_profile,
    _diffuse_profile_with_response,
)
from .drag import LouisDrag
from .stability import (
    _STABLE_FUNCTIONS,
    StableBoundaryLayerParams,
    interface_c,
    mixing_length,
    stability_function,
)

_DEFAULTS = StableBoundaryLayerParams._field_defaults
_CM_NAME = 'surface_drag_coefficient_for_momentum_in_air'
_CH_NAME = 'surface_drag_coefficient_for_heat_in_air'
_DRAG_PARAM_ATTRS = {
    'Rd': '_Rd',
    'Cp': '_Cp',
    'g': '_g',
    'k': '_k',
    'eps_v': '_eps_v',
    'P0': '_P0',
    'b': '_b',
    'c_star_m': '_c_star_m',
    'c_star_h': '_c_star_h',
    'R': '_R',
    'gust': '_gust',
}

_OWN_INPUT_PROPERTIES = {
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
    _CM_NAME: {'dims': ['*'], 'units': 'dimensionless'},
    _CH_NAME: {'dims': ['*'], 'units': 'dimensionless'},
}

_OWN_DIAGNOSTIC_PROPERTIES = {
    'surface_downward_northward_stress': {'dims': ['*'], 'units': 'Pa'},
    'surface_downward_eastward_stress': {'dims': ['*'], 'units': 'Pa'},
}


@jit_compile(parallel=True)
def _stable_boundary_layer_kernel(
    air_temperature, surface_temperature, air_pressure, air_pressure_int,
    surface_pressure, specific_humidity, surface_humidity, northward_wind,
    eastward_wind, sensible_heat_flux, latent_heat_flux,
    evap_efficiency, q_sat_arr, sens_corr, lat_corr,
    cond_m_arr, cond_h_arr,
    new_air_temperature, new_specific_humidity, new_northward_wind,
    new_eastward_wind, geo_0_arr, r_T_arr, r_q_arr,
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

        # Surface layer conductance computed by bulk_conductance in array_call.
        cond_m = cond_m_arr[col]
        cond_h = cond_h_arr[col]

        dp0 = p_int[0] - p_int[1]
        beta_m = g * cond_m * timestep / dp0
        beta_h = g * cond_h * timestep / dp0
        if flux_mode == 1:
            exchange_h = beta_h
            exchange_q = beta_h
            source_T = beta_h * Ts
            source_q = beta_h * qs
        elif flux_mode == 2:
            exchange_h = 0.0
            exchange_q = 0.0
            source_T = g * timestep * sensible_heat_flux[col] / (Cp * dp0)
            source_q = g * timestep * latent_heat_flux[col] / (params.Lv * dp0)
        elif flux_mode == 3:
            # Upward-positive corrections (F_up_applied - F_up_given) enter
            # the lowest level's RHS with a plus sign (Polcher et al. 1998;
            # Best et al. 2004).
            exchange_h = beta_h
            exchange_q = evap_efficiency[col] * beta_h
            source_T = beta_h * Ts + g * timestep * sens_corr[col] / (Cp * dp0)
            source_q = (
                exchange_q * q_sat_arr[col]
                + g * timestep * lat_corr[col] / (params.Lv * dp0)
            )
        else:
            exchange_h = 0.0
            exchange_q = 0.0
            source_T = 0.0
            source_q = 0.0
        exchange_m = 0.0 if flux_mode == 0 else beta_m

        if flux_mode == 3:
            new_s, r_T = _diffuse_profile_with_response(
                T + geopotential_T, p, p_int, rho, K_h, timestep, g, exchange_h, source_T,
            )
            new_air_temperature[:, col] = new_s - geopotential_T
            new_q, r_q = _diffuse_profile_with_response(
                q, p, p_int, rho, K_h, timestep, g, exchange_q, source_q,
            )
            new_specific_humidity[:, col] = new_q
            r_T_arr[col] = r_T
            r_q_arr[col] = r_q
        else:
            new_air_temperature[:, col] = _diffuse_profile(
                T + geopotential_T, p, p_int, rho, K_h, timestep, g, exchange_h, source_T,
            ) - geopotential_T
            new_specific_humidity[:, col] = _diffuse_profile(
                q, p, p_int, rho, K_h, timestep, g, exchange_q, source_q)
        new_northward_wind[:, col] = _diffuse_profile(
            v, p, p_int, rho, K_m, timestep, g, exchange_m, 0.0)
        new_eastward_wind[:, col] = _diffuse_profile(
            u, p, p_int, rho, K_m, timestep, g, exchange_m, 0.0)

        geo_0_arr[col] = geopotential_T[0]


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
    ``'bulk'``, ``'external'``, ``'coupled'`` or ``None``), applied implicitly
    by the same solver, and heat is diffused as dry static energy by default.

    In ``'coupled'`` mode (Polcher et al. 1998, Global and Planetary Change
    19, 261-276; Best et al. 2004, J. Hydrometeorol. 5, 1271-1278), the
    component exposes the implicit surface-coupling linearisation around the
    input ``surface_temperature``:

    * Extra inputs: ``surface_evaporation_efficiency`` (``beta``),
      ``surface_upward_sensible_heat_flux_correction``, and
      ``surface_upward_latent_heat_flux_correction``. Corrections follow the
      upward-positive CF sign convention (``F_up_applied - F_up_given``,
      W m^-2) and enter the lowest level's right-hand side as
      ``+g dt correction_sh / (Cp dp_0)`` (in temperature / dry-static-energy
      units) and ``+g dt correction_lh / (Lv dp_0)`` (for specific humidity),
      so ``Delta H_atm - F_sh dt == correction_sh dt`` and
      ``Lv Delta M_q - F_lh dt == correction_lh dt`` to round-off.
    * Humidity exchange scales both the implicit exchange coefficient and the
      saturation source by ``beta`` (``exchange_q = beta * beta_h``,
      ``source_q = exchange_q * q_sat(T_s, p_s) + ...``), with ``q_sat`` from
      ``huang_q_sat`` and ``dq_sat/dT_s`` from a centred difference of
      half-width ``DQSAT_STEP = 0.01`` K. When ``beta = 1``, corrections are
      zero, and ``surface_specific_humidity == q_sat(T_s, p_s)``, the air
      update matches ``'bulk'`` bit for bit. In ``'coupled'`` the layer computes
      ``q_sat`` itself and does not use ``surface_specific_humidity`` for the
      flux (the field is still declared as an input, and ``'bulk'`` reads it).
    * The correction is added at every call until the surface steps again.
      That conserves energy for a surface stepped once per call or per
      interval, and counts it twice if the layer substeps, is wrapped in
      ``UpdateFrequencyWrapper`` or is called more than once per surface step.
      Under ``'coupled'`` every surface should take ``fluxes="state"``: a
      ``"bulk"`` or ``"model"`` surface applies its own flux while the air gets
      this layer's, a leak at the interface.
    * Diagnostics include the post-solve implicit fluxes evaluated at the old
      ``surface_temperature`` and their derivatives holding drag
      coefficients and diffusivities fixed:
      ``surface_upward_sensible_heat_flux_derivative = Cp * cond_h * (1 - r_T)``
      and
      ``surface_upward_latent_heat_flux_derivative = Lv * beta * cond_h * (1 - r_q) * dq_sat/dT_s``,
      where ``r_T`` and ``r_q`` are the lowest-level implicit responses from
      ``_diffuse_profile_with_response``.

    Surface drag coefficients come from ``diagnostics`` (default
    ``[LouisDrag(...)]`` constructed with this component's constants). Any
    drag coefficient not produced by ``diagnostics`` is read from the model
    state. When passing a custom ``diagnostics`` list, pass a non-default
    value for ``gustiness`` or the Louis constants to both
    ``StableBoundaryLayer`` and ``LouisDrag``.
    """

    has_jax_kernel = True

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics

    output_properties = {
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
    }

    def __init__(
        self,
        surface_fluxes='bulk',
        stability_constant=_DEFAULTS['b'],
        louis_c_star_momentum=_DEFAULTS['c_star_m'],
        louis_c_star_heat=_DEFAULTS['c_star_h'],
        neutral_drag_ratio=_DEFAULTS['R'],
        asymptotic_mixing_length=_DEFAULTS['lam'],
        gustiness=_DEFAULTS['gust'],
        minimum_shear=_DEFAULTS['s_min'],
        stable_function='long_tail',
        diffuse='dry_static_energy',
        diagnostics=None,
        **kwargs,
    ):
        """
        Args:
            surface_fluxes: ``'bulk'``, ``'external'``, ``'coupled'`` or
                ``None``. In ``'external'`` mode momentum still uses the drag
                coefficients; ``'coupled'`` adds ``surface_evaporation_efficiency``
                and upward-positive flux-correction inputs and reports the
                implicit flux derivatives alongside the post-solve fluxes.
            stability_constant: Louis's b; the stable branch uses b' = b/2,
                which keeps F and dF/dRi continuous at Ri = 0.
            louis_c_star_momentum, louis_c_star_heat: Louis's C* in the
                unstable coefficient c (eqs. 20, 24).
            neutral_drag_ratio: R, the ratio of the neutral momentum and heat
                exchange coefficients; heat and moisture use a^2 F / R.
            asymptotic_mixing_length: lambda (m) in l = kz / (1 + kz/lambda).
            gustiness: velocity (m/s) added in quadrature to the lowest-level
                wind used in the surface conductance. When passing a custom
                ``diagnostics`` list, pass any non-default ``gustiness`` or
                Louis constants to both ``StableBoundaryLayer`` and
                ``LouisDrag``.
            minimum_shear: shear (s^-1) added in quadrature to the resolved
                shear at every interface.
            stable_function: ``'long_tail'`` or ``'louis1979'``.
            diffuse: ``'dry_static_energy'`` or ``'temperature'``.
            diagnostics: Optional list of ``DiagnosticComponent`` instances
                producing surface drag coefficients (and any extra
                diagnostics). ``None`` defaults to ``[LouisDrag(...)]`` built
                with this component's constants. ``[]`` reads both drag
                coefficients from the model state.
        """
        if surface_fluxes not in _FLUX_MODES:
            raise ValueError(
                "surface_fluxes must be 'bulk', 'external', 'coupled' or None, got %r"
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
        self._b = stability_constant
        self._c_star_m = louis_c_star_momentum
        self._c_star_h = louis_c_star_heat
        self._R = neutral_drag_ratio
        self._lam = asymptotic_mixing_length
        self._gust = gustiness
        self._s_min = minimum_shear

        own_inputs = dict(_OWN_INPUT_PROPERTIES)
        own_diagnostics = dict(_OWN_DIAGNOSTIC_PROPERTIES)
        if surface_fluxes == 'bulk':
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                own_diagnostics[name] = {'dims': ['*'], 'units': 'W m^-2'}
        elif surface_fluxes == 'external':
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                own_inputs[name] = {'dims': ['*'], 'units': 'W m^-2'}
        elif surface_fluxes == 'coupled':
            own_inputs[_EVAP_EFF_NAME] = {'dims': ['*'], 'units': 'dimensionless'}
            own_inputs[SENSIBLE_FLUX_CORRECTION] = {'dims': ['*'], 'units': 'W m^-2'}
            own_inputs[LATENT_FLUX_CORRECTION] = {'dims': ['*'], 'units': 'W m^-2'}
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                own_diagnostics[name] = {'dims': ['*'], 'units': 'W m^-2'}
            own_diagnostics[SENSIBLE_FLUX_DERIVATIVE] = {
                'dims': ['*'], 'units': 'W m^-2 K^-1'}
            own_diagnostics[LATENT_FLUX_DERIVATIVE] = {
                'dims': ['*'], 'units': 'W m^-2 K^-1'}

        self._has_default_drag = diagnostics is None
        if diagnostics is None:
            self._diagnostics = [
                LouisDrag(
                    stability_constant=self._b,
                    louis_c_star_momentum=self._c_star_m,
                    louis_c_star_heat=self._c_star_h,
                    neutral_drag_ratio=self._R,
                    gustiness=self._gust,
                    stable_function=stable_function,
                )
            ]
        else:
            self._diagnostics = list(diagnostics)

        merged_inputs, exposed_diags = merge_diagnostic_properties(
            own_inputs, self._diagnostics,
            parent_outputs={**own_diagnostics, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="StableBoundaryLayer",
        )
        self.input_properties = merged_inputs
        self._exposed_diagnostics = exposed_diags
        self.diagnostic_properties = {
            **exposed_diags,
            **own_diagnostics,
        }

        rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        condensible = get_condensible_constants()
        self._rho_l = (
            get_constant('density_of_liquid_water', 'kg m^-3')
            if condensible.is_water
            else condensible.rho_l
        )
        self._params = StableBoundaryLayerParams(
            Rd=rd,
            Cp=get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'),
            g=get_constant('gravitational_acceleration', 'm s^-2'),
            k=get_constant('von_karman_constant', 'dimensionless'),
            Lv=condensible.Lv,
            eps_v=condensible.Rv / rd - 1.0,
            # Cancels out of the Richardson numbers; read so no constant is a keyword.
            P0=get_constant('reference_air_pressure', 'Pa'),
            b=self._b,
            c_star_m=self._c_star_m,
            c_star_h=self._c_star_h,
            R=self._R,
            lam=self._lam,
            gust=self._gust,
            s_min=self._s_min,
        )
        self._sat_params = (
            huang_condensation_params() if surface_fluxes == 'coupled' else None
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
        """Return a shallow copy with the named JAX parameters replaced.

        When ``diagnostics`` was defaulted to ``[LouisDrag(...)]``, the copy's
        default ``LouisDrag`` is also shallow-copied with any shared parameters
        updated so gradients and parameter overrides remain consistent.
        """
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
        if self._has_default_drag:
            drag_updates = {
                _DRAG_PARAM_ATTRS[name]: val
                for name, val in values.items()
                if name in _DRAG_PARAM_ATTRS
            }
            if drag_updates:
                new_drag = copy.copy(self._diagnostics[0])
                for attr, val in drag_updates.items():
                    setattr(new_drag, attr, val)
                new._diagnostics = [new_drag]
        return new

    def array_call(self, state, timestep):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            return self._array_call_jax(state, timestep)

        list_out = run_diagnostics(self._diagnostics, state)
        num_cols = state['air_temperature'].shape[1]
        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties)
        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties)
        for name in self._exposed_diagnostics:
            diagnostics[name][:] = np.asarray(list_out[name])

        c_m = np.asarray(
            (list_out if _CM_NAME in list_out else state)[_CM_NAME],
            dtype=np.float64,
        ).reshape(num_cols)
        c_h = np.asarray(
            (list_out if _CH_NAME in list_out else state)[_CH_NAME],
            dtype=np.float64,
        ).reshape(num_cols)

        zeros = np.zeros(num_cols)
        if self._flux_mode == 2:
            sensible = state['surface_upward_sensible_heat_flux']
            latent = state['surface_upward_latent_heat_flux']
        else:
            sensible = latent = zeros

        if self._flux_mode == 3:
            ts = np.asarray(state['surface_temperature'], dtype=np.float64).reshape(num_cols)
            ps = np.asarray(state['surface_air_pressure'], dtype=np.float64).reshape(num_cols)
            q_sat_s = huang_q_sat(ts, ps, self._sat_params)
            dq_sat = (
                huang_q_sat(ts + DQSAT_STEP, ps, self._sat_params)
                - huang_q_sat(ts - DQSAT_STEP, ps, self._sat_params)
            ) / (2.0 * DQSAT_STEP)
            evap_efficiency = np.asarray(
                state[_EVAP_EFF_NAME], dtype=np.float64
            ).reshape(num_cols)
            sens_corr = np.asarray(
                state[SENSIBLE_FLUX_CORRECTION], dtype=np.float64
            ).reshape(num_cols)
            lat_corr = np.asarray(
                state[LATENT_FLUX_CORRECTION], dtype=np.float64
            ).reshape(num_cols)
        else:
            q_sat_s = dq_sat = evap_efficiency = sens_corr = lat_corr = zeros

        t0 = state['air_temperature'][0]
        q0 = state['specific_humidity'][0]
        u0 = state['eastward_wind'][0]
        v0 = state['northward_wind'][0]
        p0 = state['air_pressure'][0]
        wind = np.sqrt(u0 * u0 + v0 * v0 + self._params.gust * self._params.gust)
        rho_1 = p0 / (self._params.Rd * (1.0 + self._params.eps_v * q0) * t0)
        cond_m = bulk_conductance(rho_1, c_m, wind)
        cond_h = bulk_conductance(rho_1, c_h, wind)
        geo_0 = np.zeros(num_cols)
        r_T = np.zeros(num_cols)
        r_q = np.zeros(num_cols)

        _stable_boundary_layer_kernel(
            state['air_temperature'], state['surface_temperature'],
            state['air_pressure'], state['air_pressure_on_interface_levels'],
            state['surface_air_pressure'], state['specific_humidity'],
            state['surface_specific_humidity'], state['northward_wind'],
            state['eastward_wind'], sensible, latent,
            evap_efficiency, q_sat_s, sens_corr, lat_corr,
            cond_m, cond_h,
            new_state['air_temperature'], new_state['specific_humidity'],
            new_state['northward_wind'], new_state['eastward_wind'],
            geo_0, r_T, r_q,
            self._params, num_cols,
            # A plain float: Pyodide has no numba, and a unyt quantity would
            # carry seconds into the solver's dimensionless diagonal.
            float(timestep.total_seconds()),
            self._flux_mode, self._diffuse_dse, self._long_tail,
        )
        if self._flux_mode in (1, 3):
            qs_flux = q_sat_s if self._flux_mode == 3 else state['surface_specific_humidity']
            beta_flux = evap_efficiency if self._flux_mode == 3 else 1.0
            fluxes = bulk_fluxes(
                wind_speed=wind,
                surface_temperature=state['surface_temperature'],
                air_temperature=new_state['air_temperature'][0] + geo_0,
                surface_specific_humidity=qs_flux,
                air_specific_humidity=new_state['specific_humidity'][0],
                air_density=rho_1,
                bulk_coefficient=c_h,
                latent_heat=self._params.Lv,
                beta=beta_flux,
                heat_capacity=self._params.Cp,
                liquid_density=self._rho_l,
            )
            diagnostics['surface_upward_sensible_heat_flux'][:] = (
                fluxes['sensible_heat_flux']
            )
            diagnostics['surface_upward_latent_heat_flux'][:] = (
                fluxes['latent_heat_flux']
            )
        if self._flux_mode == 3:
            d_sh_bare, d_lh_bare = bulk_flux_derivatives(
                wind_speed=wind,
                air_density=rho_1,
                saturation_humidity_derivative=dq_sat,
                bulk_coefficient=c_h,
                latent_heat=self._params.Lv,
                beta=evap_efficiency,
                heat_capacity=self._params.Cp,
            )
            diagnostics[SENSIBLE_FLUX_DERIVATIVE][:] = d_sh_bare * (1.0 - r_T)
            diagnostics[LATENT_FLUX_DERIVATIVE][:] = d_lh_bare * (1.0 - r_q)
        east_stress, north_stress = bulk_stress(
            wind,
            new_state['eastward_wind'][0],
            new_state['northward_wind'][0],
            rho_1,
            c_m,
        )
        diagnostics['surface_downward_eastward_stress'][:] = east_stress
        diagnostics['surface_downward_northward_stress'][:] = north_stress
        return diagnostics, new_state

    def _array_call_jax(self, state, timestep):
        import jax.numpy as jnp

        from .kernels_jax import stable_boundary_layer_jax

        list_out = run_diagnostics(self._diagnostics, state)
        T = jnp.asarray(state['air_temperature'])
        orig_shape = T.shape
        nlev = orig_shape[0]
        col_shape = orig_shape[1:]
        T_2d = T.reshape(nlev, -1)
        ncol = T_2d.shape[1]

        c_m = jnp.asarray(
            (list_out if _CM_NAME in list_out else state)[_CM_NAME]
        ).reshape(ncol)
        c_h = jnp.asarray(
            (list_out if _CH_NAME in list_out else state)[_CH_NAME]
        ).reshape(ncol)

        zeros = jnp.zeros((ncol,), dtype=T.dtype)
        if self._flux_mode == 2:
            sensible = jnp.asarray(state['surface_upward_sensible_heat_flux']).reshape(ncol)
            latent = jnp.asarray(state['surface_upward_latent_heat_flux']).reshape(ncol)
        else:
            sensible = latent = zeros

        if self._flux_mode == 3:
            evap_efficiency = jnp.asarray(state[_EVAP_EFF_NAME]).reshape(ncol)
            sens_corr = jnp.asarray(state[SENSIBLE_FLUX_CORRECTION]).reshape(ncol)
            lat_corr = jnp.asarray(state[LATENT_FLUX_CORRECTION]).reshape(ncol)
        else:
            evap_efficiency = sens_corr = lat_corr = None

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
            c_m,
            c_h,
            self._params,
            float(timestep.total_seconds()),
            self._flux_mode,
            self._diffuse_dse,
            self._long_tail,
            liquid_density=self._rho_l,
            evap_efficiency=evap_efficiency,
            sens_corr=sens_corr,
            lat_corr=lat_corr,
            sat_params=self._sat_params,
            dqsat_step=DQSAT_STEP,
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
        if self._flux_mode in (1, 3):
            diagnostics['surface_upward_sensible_heat_flux'] = (
                res['surface_upward_sensible_heat_flux'].reshape(col_shape)
            )
            diagnostics['surface_upward_latent_heat_flux'] = (
                res['surface_upward_latent_heat_flux'].reshape(col_shape)
            )
        if self._flux_mode == 3:
            diagnostics[SENSIBLE_FLUX_DERIVATIVE] = (
                res[SENSIBLE_FLUX_DERIVATIVE].reshape(col_shape)
            )
            diagnostics[LATENT_FLUX_DERIVATIVE] = (
                res[LATENT_FLUX_DERIVATIVE].reshape(col_shape)
            )
        for name in self._exposed_diagnostics:
            diagnostics[name] = jnp.asarray(list_out[name]).reshape(col_shape)
        return diagnostics, new_state
