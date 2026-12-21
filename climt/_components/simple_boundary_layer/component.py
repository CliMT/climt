from typing import NamedTuple

import numpy as np
from sympl import (
    Stepper,
    get_constant,
    initialize_numpy_arrays_with_properties,
)

from ..._core.backend import jit_compile, prange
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
    bulk_stress,
)
from ..._core.tridiagonal import solve_tridiagonal
from ..._core.condensibles import get_condensible_constants


class BoundaryLayerParams(NamedTuple):
    Rd: float
    Cp: float
    g: float
    k: float
    P0: float
    Lv: float
    fb: float = 0.1
    Ric: float = 1.0


_DEFAULTS = BoundaryLayerParams._field_defaults
_CM_NAME = 'surface_drag_coefficient_for_momentum_in_air'
_CH_NAME = 'surface_drag_coefficient_for_heat_in_air'
_Z0_NAME = 'surface_roughness_length'

_OWN_INPUT_PROPERTIES = {
    'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
    'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
    'air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa'},
    'air_pressure_on_interface_levels': {
        'dims': ['interface_levels', '*'], 'units': 'Pa',
    },
    'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
    'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
    'surface_air_pressure': {'dims': ['*'], 'units': 'Pa'},
    'surface_temperature': {'dims': ['*'], 'units': 'degK'},
    'surface_specific_humidity': {'dims': ['*'], 'units': 'kg/kg'},
    _Z0_NAME: {'dims': ['*'], 'units': 'm'},
    _CM_NAME: {'dims': ['*'], 'units': 'dimensionless'},
    _CH_NAME: {'dims': ['*'], 'units': 'dimensionless'},
}

_OWN_DIAGNOSTIC_PROPERTIES = {
    'surface_downward_northward_stress': {'dims': ['*'], 'units': 'Pa'},
    'surface_downward_eastward_stress': {'dims': ['*'], 'units': 'Pa'},
    'boundary_layer_height': {'dims': ['*'], 'units': 'm'},
}


@jit_compile
def surface_richardson_number(
    T_int0, q_int0, p_int1, Ts, qs, ps, z0_height, wind_speed, Rd, Cp, g, P0
):
    """Surface-layer bulk Richardson number Ri_a (Frierson et al. 2006).

    ``T_int0``, ``q_int0``, and ``p_int1`` are evaluated at the lowest interior
    interface (index 1 of interface levels, between mid levels 0 and 1);
    ``z0_height`` is its hypsometric height above the surface, and
    ``wind_speed`` is the interface wind speed floored at 1 m s^-1.
    """
    pot_virt_temp0 = (
        T_int0 * np.power(P0 / p_int1, Rd / Cp) * (1.0 + 0.608 * q_int0)
    )
    pot_virt_temp_surf = (
        Ts * np.power(P0 / ps, Rd / Cp) * (1.0 + 0.608 * qs)
    )
    return (
        g * z0_height * (pot_virt_temp0 - pot_virt_temp_surf)
        / (pot_virt_temp_surf * wind_speed * wind_speed)
    )


@jit_compile
def _richardson_diffusivity(Ri_a, u_fric, C, z, z0, params):
    """Surface-layer diffusion coefficient K_b (thesis Eqn 2.8).

    Uses the *surface-layer* Richardson number ``Ri_a`` in the multiplier
    (NOT the local Ri of canonical Frierson 2006 Eqn 2.6), so K_b is
    continuous at ``Ri_a == 0`` and decays 1 -> 0 as ``Ri_a -> Ric``.
    """
    base = params.k * u_fric * np.sqrt(C) * z
    if Ri_a <= 0:
        return base
    if Ri_a >= params.Ric:
        return 0.0
    return base / (
        1.0
        + Ri_a / params.Ric * np.log(z / z0) / (1.0 - Ri_a / params.Ric)
    )


@jit_compile
def _diffuse_profile(
    profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
):
    """Implicit vertical diffusion of ``profile`` with a surface boundary term.

    Assembles the tridiagonal system and solves it with the shared Thomas
    solver. ``rho``/``diff`` have length ``num_layers - 1``.

    The lowest layer carries the surface boundary condition. With
    ``dp0 = p_int[0] - p_int[1]`` the layer-0 mass:

    * ``surface_exchange`` is the implicit bulk-exchange coefficient
      ``beta = g * rho_s * C * |v| * dt / dp0``, added to ``diag[0]``. It makes
      an unknown-dependent flux ``rho_s C |v| (X_s - X_0)`` backward-Euler.
    * ``surface_source`` is the explicit right-hand-side addition: ``beta * X_s``
      for that bulk flux, or ``g * dt * F / dp0`` for a prescribed flux ``F``
      (positive upward into the atmosphere).

    Both zero reproduces the no-flux solve.
    """
    num_layers = profile.shape[0]
    diag_m = np.zeros(num_layers)
    diag_p = np.zeros(num_layers)
    diag = np.zeros(num_layers)
    for i in range(num_layers):
        if i != 0:
            diag_m[i] = (
                g * g * rho[i - 1] * rho[i - 1] * diff[i - 1] * dt
                / (p[i - 1] - p[i])
                / (p_int[i] - p_int[i + 1])
            )
        if i != num_layers - 1:
            diag_p[i] = (
                g * g * rho[i] * rho[i] * diff[i] * dt
                / (p[i] - p[i + 1])
                / (p_int[i] - p_int[i + 1])
            )
        diag[i] = 1.0 + diag_m[i] + diag_p[i]
    diag[0] = diag[0] + surface_exchange
    rhs = profile.copy()
    rhs[0] = rhs[0] + surface_source
    return solve_tridiagonal(-diag_m[1:], diag, -diag_p[:-1], rhs)


@jit_compile
def _diffuse_profile_with_response(
    profile, p, p_int, rho, diff, dt, g, surface_exchange, surface_source
):
    """Implicit vertical diffusion returning the lowest level's surface response.

    Assembles the same tridiagonal system as :func:`_diffuse_profile` and
    solves it for two right-hand sides via ``solve_tridiagonal``: the state
    ``rhs`` (giving ``new_profile``) and ``surface_exchange * e_0`` (whose
    first entry is ``response = d(new_profile[0]) / d(X_s)``, the implicit
    sensitivity of level 0 to the surface value ``X_s`` when
    ``surface_source = surface_exchange * X_s``).
    """
    num_layers = profile.shape[0]
    diag_m = np.zeros(num_layers)
    diag_p = np.zeros(num_layers)
    diag = np.zeros(num_layers)
    for i in range(num_layers):
        if i != 0:
            diag_m[i] = (
                g * g * rho[i - 1] * rho[i - 1] * diff[i - 1] * dt
                / (p[i - 1] - p[i])
                / (p_int[i] - p_int[i + 1])
            )
        if i != num_layers - 1:
            diag_p[i] = (
                g * g * rho[i] * rho[i] * diff[i] * dt
                / (p[i] - p[i + 1])
                / (p_int[i] - p_int[i + 1])
            )
        diag[i] = 1.0 + diag_m[i] + diag_p[i]
    diag[0] = diag[0] + surface_exchange
    rhs = profile.copy()
    rhs[0] = rhs[0] + surface_source
    new_profile = solve_tridiagonal(-diag_m[1:], diag, -diag_p[:-1], rhs)
    unit_rhs = np.zeros(num_layers)
    unit_rhs[0] = surface_exchange
    response_profile = solve_tridiagonal(
        -diag_m[1:], diag, -diag_p[:-1], unit_rhs
    )
    return new_profile, response_profile[0]


@jit_compile(parallel=True)
def _boundary_layer_kernel(
    air_temperature, surface_temperature, air_pressure, air_pressure_int,
    surface_pressure, specific_humidity, surface_humidity, northward_wind,
    eastward_wind, sensible_heat_flux, latent_heat_flux,
    evap_efficiency, q_sat_arr, sens_corr, lat_corr,
    C_m_arr, cond_m_arr, cond_h_arr, z0_arr,
    new_air_temperature, new_specific_humidity, new_northward_wind,
    new_eastward_wind, boundary_height, geo_0_arr, r_T_arr, r_q_arr,
    params, num_cols, timestep, flux_mode, diffuse_dse,
):
    Rd = params.Rd
    Cp = params.Cp
    g = params.g
    fb = params.fb
    P0 = params.P0
    Ri_c = params.Ric
    Lv = params.Lv

    for col in prange(num_cols):
        col_T = air_temperature[:, col]
        col_Ts = surface_temperature[col]
        col_p = air_pressure[:, col]
        col_p_int = air_pressure_int[:, col]
        col_ps = surface_pressure[col]
        col_q = specific_humidity[:, col]
        col_qs = surface_humidity[col]
        col_v = northward_wind[:, col]
        col_u = eastward_wind[:, col]

        col_v_int = 0.5 * (col_v[1:] + col_v[:-1])
        col_u_int = 0.5 * (col_u[1:] + col_u[:-1])
        col_T_int = 0.5 * (col_T[1:] + col_T[:-1])
        col_q_int = 0.5 * (col_q[1:] + col_q[:-1])
        col_rho = col_p_int[1:-1] / (
            Rd * (1.0 + 0.608 * col_q_int) * col_T_int
        )

        n = col_T_int.shape[0]

        pot_virt_temp = (
            col_T_int
            * np.power(P0 / col_p_int[1:-1], Rd / Cp)
            * (1.0 + 0.608 * col_q_int)
        )

        z = np.zeros(n)
        z[0] = (
            Rd * (1.0 + 0.608 * col_q[0]) * col_T[0] / g
        ) * np.log(col_ps / col_p_int[1:-1][0])
        for i in range(1, n):
            z[i] = z[i - 1] + (
                Rd * (1.0 + 0.608 * col_q[i]) * col_T[i] / g
            ) * np.log(col_p_int[1:-1][i - 1] / col_p_int[1:-1][i])

        # Height of each mid level, for dry static energy s = Cp T + g z.
        z_mid = np.zeros(n + 1)
        z_mid[0] = (
            Rd * (1.0 + 0.608 * col_q[0]) * col_T[0] / g
        ) * np.log(col_ps / col_p[0])
        for i in range(1, n + 1):
            z_mid[i] = z_mid[i - 1] + (
                Rd * (1.0 + 0.608 * col_q_int[i - 1]) * col_T_int[i - 1] / g
            ) * np.log(col_p[i - 1] / col_p[i])
        if diffuse_dse:
            geopotential_T = g * z_mid / Cp
        else:
            geopotential_T = np.zeros(n + 1)

        wind_int = np.sqrt(col_v_int * col_v_int + col_u_int * col_u_int)
        for i in range(wind_int.shape[0]):
            if wind_int[i] < 1.0:
                wind_int[i] = 1.0

        Ri_a = surface_richardson_number(
            col_T_int[0], col_q_int[0], col_p_int[1],
            col_Ts, col_qs, col_ps, z[0], wind_int[0],
            Rd, Cp, g, P0,
        )
        C_m = C_m_arr[col]
        z0 = z0_arr[col]

        count = 0
        Rich = np.zeros(n)
        for i in range(n):
            Rich[i] = (
                g * z[i] * (pot_virt_temp[i] - pot_virt_temp[0])
                / (pot_virt_temp[0] * wind_int[i] * wind_int[i])
            )
            if Rich[i] > Ri_c:
                count = i + 1
                break
        h = z[count - 1]
        boundary_height[col] = h

        u_fric = wind_int[0]

        dp0 = col_p_int[0] - col_p_int[1]
        cond_m = cond_m_arr[col]
        cond_h = cond_h_arr[col]
        beta_m = g * cond_m * timestep / dp0
        beta_h = g * cond_h * timestep / dp0

        if flux_mode == 1:
            scalar_exchange = beta_h
            humidity_exchange = beta_h
            source_T = beta_h * col_Ts
            source_q = beta_h * col_qs
        elif flux_mode == 2:
            scalar_exchange = 0.0
            humidity_exchange = 0.0
            source_T = g * timestep * sensible_heat_flux[col] / (Cp * dp0)
            source_q = g * timestep * latent_heat_flux[col] / (Lv * dp0)
        elif flux_mode == 3:
            # Upward-positive corrections (F_up_applied - F_up_given) enter
            # the lowest level's RHS with a plus sign.
            scalar_exchange = beta_h
            humidity_exchange = evap_efficiency[col] * beta_h
            source_T = beta_h * col_Ts + g * timestep * sens_corr[col] / (Cp * dp0)
            source_q = (
                humidity_exchange * q_sat_arr[col]
                + g * timestep * lat_corr[col] / (Lv * dp0)
            )
        else:
            scalar_exchange = 0.0
            humidity_exchange = 0.0
            source_T = 0.0
            source_q = 0.0

        if flux_mode == 0:
            wind_exchange = 0.0
        else:
            wind_exchange = beta_m

        diff = np.zeros(n)
        for i in range(count):
            if z[i] < fb * h:
                diff[i] = _richardson_diffusivity(
                    Ri_a, u_fric, C_m, z[i], z0, params
                )
            else:
                diff[i] = (
                    _richardson_diffusivity(Ri_a, u_fric, C_m, fb * h, z0, params)
                    * z[i] / (h * fb)
                    * np.power(1.0 - (z[i] - fb * h) / ((1.0 - fb) * h), 2)
                )

        if flux_mode == 3:
            new_s, r_T = _diffuse_profile_with_response(
                col_T + geopotential_T, col_p, col_p_int, col_rho, diff,
                timestep, g, scalar_exchange, source_T,
            )
            new_air_temperature[:, col] = new_s - geopotential_T
            new_q, r_q = _diffuse_profile_with_response(
                col_q, col_p, col_p_int, col_rho, diff, timestep, g,
                humidity_exchange, source_q,
            )
            new_specific_humidity[:, col] = new_q
            r_T_arr[col] = r_T
            r_q_arr[col] = r_q
        else:
            new_air_temperature[:, col] = _diffuse_profile(
                col_T + geopotential_T, col_p, col_p_int, col_rho, diff,
                timestep, g, scalar_exchange, source_T,
            ) - geopotential_T
            new_specific_humidity[:, col] = _diffuse_profile(
                col_q, col_p, col_p_int, col_rho, diff, timestep, g,
                humidity_exchange, source_q,
            )
        new_northward_wind[:, col] = _diffuse_profile(
            col_v, col_p, col_p_int, col_rho, diff, timestep, g,
            wind_exchange, 0.0,
        )
        new_eastward_wind[:, col] = _diffuse_profile(
            col_u, col_p, col_p_int, col_rho, diff, timestep, g,
            wind_exchange, 0.0,
        )

        geo_0_arr[col] = geopotential_T[0]


_FLUX_MODES = {None: 0, 'bulk': 1, 'external': 2, 'coupled': 3}
_EVAP_EFF_NAME = 'surface_evaporation_efficiency'
DQSAT_STEP = 0.01   # K, half-width of the centred difference of the saturation humidity


class SimpleBoundaryLayer(Stepper):
    """A simple boundary-layer scheme that exchanges heat, moisture and
    momentum with the surface and diffuses them through the boundary layer.

    This is the surface-flux / boundary-layer formulation of
    Frierson, Held & Zurita-Gotor (2006), with the surface-layer diffusion
    coefficient modified (thesis Eqn 2.8) to use the surface-layer Richardson
    number in its multiplier, making it continuous at ``Ri_a == 0``.

    Diffusivities come from a simplified Monin-Obukhov theory with a K-profile
    capped by a critical Richardson number. Heat is diffused as dry static
    energy ``Cp T + g z`` (the surface at ``Cp T_s``), as in Frierson et al.,
    so a well-mixed boundary layer is dry-adiabatic. ``diffuse='temperature'``
    restores the old behaviour of diffusing ``T`` itself, which pulls a mixed
    layer toward isothermal and leaves a stable layer near the ground that
    only a convective adjustment can undo. How the surface enters the lowest
    model level is set by ``surface_fluxes``:

    * ``'bulk'`` (default) -- the component computes the bulk fluxes itself
      from its own exchange coefficient ``C``, the interface wind speed and the
      surface density, and applies them implicitly. It reports the applied heat
      and moisture fluxes as ``surface_upward_sensible_heat_flux`` and
      ``surface_upward_latent_heat_flux`` diagnostics. Momentum uses a no-slip
      surface value, which turns the wind-stress calculation into real drag.
    * ``'external'`` -- the two flux quantities become required *inputs* and are
      applied as prescribed fluxes, so a surface component's fluxes reach the
      atmosphere. Momentum still uses the internal bulk drag.
    * ``'coupled'`` -- as ``'bulk'``, for a surface that is solved implicitly
      against the air (Polcher et al. 1998, Global and Planetary Change 19,
      261-276; Best et al. 2004, J. Hydrometeorol. 5, 1271-1278). Extra
      inputs: ``surface_evaporation_efficiency`` (beta) and the upward-positive
      corrections ``surface_upward_sensible_heat_flux_correction`` and
      ``surface_upward_latent_heat_flux_correction`` (applied minus given
      flux, W m^-2), which enter the lowest level as
      ``+g dt correction_sh / (Cp dp_0)`` and ``+g dt correction_lh / (Lv dp_0)``.
      The humidity exchange and saturation source are scaled by beta
      (``q_sat`` from ``huang_q_sat``, slope by a centred difference of
      half-width ``DQSAT_STEP``). Besides the two fluxes it reports their
      derivatives with respect to ``surface_temperature``, holding the drag
      coefficients and diffusivities fixed and including the air's implicit
      response. In this mode the layer computes ``q_sat`` itself and does not
      use ``surface_specific_humidity`` for the flux (the field is still
      declared as an input, and ``'bulk'`` reads it). With beta = 1, zero
      corrections and ``surface_specific_humidity == q_sat(T_s, p_s)`` it
      equals ``'bulk'`` bit for bit. The correction is added at every call
      until the surface steps again, which conserves energy for a surface
      stepped once per call or per interval, and counts it twice if the layer
      substeps, is wrapped in ``UpdateFrequencyWrapper`` or is called more
      than once per surface step. Under it every surface should take
      ``fluxes="state"``; a ``"bulk"`` or ``"model"`` surface applies its own
      flux while the air gets this layer's, a leak at the interface.
    * ``None`` -- no surface exchange; no-flux boundaries, and every column
      integral is conserved exactly. This requires a separate component to have
      already applied the surface fluxes.

    Every surface-flux diagnostic -- the two above plus
    ``surface_downward_northward_stress`` and
    ``surface_downward_eastward_stress`` (the stress the air exerts on the
    surface; CF's names, which the surface models read) -- reports the flux
    the solve actually delivered, evaluated with the post-solve layer-0 value,
    so the column budgets close to round-off. In ``None`` mode the stresses are
    advisory: they are diagnosed but nothing applies them.

    Surface drag coefficients come from ``diagnostics`` (default
    ``[FriersonDrag(critical_richardson_number=...)]``). When a component in
    ``diagnostics`` produces a drag coefficient (or
    ``surface_roughness_length``), its output is exposed in
    ``diagnostic_properties``, removed from ``input_properties``, and used in
    place of any value already in ``state``. When ``diagnostics=[]``, both drag
    coefficients are read from ``state``. ``surface_roughness_length`` remains
    an input of ``SimpleBoundaryLayer`` unless supplied by ``diagnostics``,
    because the surface-layer diffusivity still uses ``ln(z / z0)``. When
    passing a custom ``diagnostics`` list, pass a non-default
    ``critical_richardson_number`` to both ``SimpleBoundaryLayer`` and
    ``FriersonDrag``.

    Do not pair ``'bulk'`` with another component that also applies surface
    fluxes -- they will be applied twice.
    """

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics

    output_properties = {
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
    }

    def __init__(self, surface_fluxes='bulk',
                 specific_fraction=_DEFAULTS['fb'],
                 reference_pressure=100000,
                 critical_richardson_number=_DEFAULTS['Ric'],
                 diffuse='dry_static_energy',
                 diagnostics=None, **kwargs):
        """
        Args:
            surface_fluxes: how surface fluxes enter the lowest model level.

                * ``'bulk'`` (default): the component computes Frierson (2006)
                  bulk fluxes of heat, moisture and momentum from the surface
                  exchange coefficients and applies them implicitly. It then
                  reports the applied heat and moisture fluxes as diagnostics.
                * ``'external'``: ``surface_upward_sensible_heat_flux`` and
                  ``surface_upward_latent_heat_flux`` become required inputs and
                  are applied as prescribed fluxes. Momentum still uses the
                  bulk drag coefficients.
                * ``None``: no surface exchange at all. The diffusion has
                  no-flux boundaries and conserves every column integral. A
                  separate surface-flux component must supply the fluxes.

                Pairing ``'bulk'`` with a component that already applies
                surface fluxes -- ``SimplePhysics(surface_fluxes=True)``, which
                is its default -- applies them twice.
            specific_fraction: surface-layer fraction fb of the boundary
                layer depth.
            reference_pressure: reference pressure P0 (Pa) for potential
                temperature.
            critical_richardson_number: critical Richardson number Ric that
                caps the diffusion and sets the boundary-layer top. When
                passing a custom ``diagnostics`` list, pass a non-default
                value to both ``SimpleBoundaryLayer`` and ``FriersonDrag``.
            diffuse: the heat variable diffused.

                * ``'dry_static_energy'`` (default): ``Cp T + g z``, with
                  heights from the hypsometric equation held fixed over the
                  step. Column enthalpy is conserved as before, and the bulk
                  sensible flux is ``Cp rho C |v| (T_s - T_0 - g z_0 / Cp)``.
                * ``'temperature'``: ``T`` itself, the scheme's behaviour
                  before 2026-09. Kept for reproducing old results.
            diagnostics: Optional list of ``DiagnosticComponent`` instances
                producing surface drag coefficients (and any extra
                diagnostics). ``None`` defaults to
                ``[FriersonDrag(critical_richardson_number=...)]``. ``[]``
                reads both drag coefficients from the model state. Outputs
                from ``diagnostics`` take precedence over values already in
                ``state``.
        """
        if diffuse not in ('temperature', 'dry_static_energy'):
            raise ValueError(
                "diffuse must be 'temperature' or 'dry_static_energy', got %r"
                % (diffuse,)
            )
        self._diffuse_dse = diffuse == 'dry_static_energy'
        if surface_fluxes not in _FLUX_MODES:
            raise ValueError(
                "surface_fluxes must be 'bulk', 'external', 'coupled' or None, got %r"
                % (surface_fluxes,)
            )
        self._surface_fluxes = surface_fluxes
        self._flux_mode = _FLUX_MODES[surface_fluxes]
        # A physical constant: the registry's, as SecondBEST reads it.
        self._k = get_constant("von_karman_constant", "dimensionless")
        self._fb = specific_fraction
        self._P0 = reference_pressure
        self._Ric = critical_richardson_number

        own_inputs = dict(_OWN_INPUT_PROPERTIES)
        own_diagnostics = dict(_OWN_DIAGNOSTIC_PROPERTIES)
        if surface_fluxes in ('bulk', 'coupled'):
            # Instance-level override: only bulk mode reports the fluxes it
            # applied. In 'external' mode these names are inputs, so they must
            # not also be diagnostics.
            own_diagnostics['surface_upward_sensible_heat_flux'] = {
                'dims': ['*'], 'units': 'W m^-2',
            }
            own_diagnostics['surface_upward_latent_heat_flux'] = {
                'dims': ['*'], 'units': 'W m^-2',
            }
        elif surface_fluxes == 'external':
            # Instance-level override: only external mode consumes fluxes
            # computed by a separate surface component. The fluxes were
            # computed with that component's own drag coefficient (e.g.
            # a ConstantDrag's), which differs from
            # this component's Monin-Obukhov C. That inconsistency is inherent
            # to the modular split and is not reconciled here.
            own_inputs['surface_upward_sensible_heat_flux'] = {
                'dims': ['*'], 'units': 'W m^-2',
            }
            own_inputs['surface_upward_latent_heat_flux'] = {
                'dims': ['*'], 'units': 'W m^-2',
            }

        if surface_fluxes == 'coupled':
            own_inputs[_EVAP_EFF_NAME] = {'dims': ['*'], 'units': 'dimensionless'}
            own_inputs[SENSIBLE_FLUX_CORRECTION] = {'dims': ['*'], 'units': 'W m^-2'}
            own_inputs[LATENT_FLUX_CORRECTION] = {'dims': ['*'], 'units': 'W m^-2'}
            own_diagnostics[SENSIBLE_FLUX_DERIVATIVE] = {
                'dims': ['*'], 'units': 'W m^-2 K^-1'}
            own_diagnostics[LATENT_FLUX_DERIVATIVE] = {
                'dims': ['*'], 'units': 'W m^-2 K^-1'}

        if diagnostics is None:
            from .drag import FriersonDrag

            self._diagnostics = [
                FriersonDrag(
                    critical_richardson_number=critical_richardson_number,
                )
            ]
        else:
            self._diagnostics = list(diagnostics)

        merged_inputs, exposed_diags = merge_diagnostic_properties(
            own_inputs, self._diagnostics,
            parent_outputs={**own_diagnostics, **self.output_properties},
            list_supplied=LIST_SUPPLIED_QUANTITIES,
            parent_name="SimpleBoundaryLayer",
        )
        self.input_properties = merged_inputs
        self._exposed_diagnostics = exposed_diags
        self.diagnostic_properties = {
            **exposed_diags,
            **own_diagnostics,
        }

        self._update_constants()
        if surface_fluxes == 'coupled':
            from ..simcloud.condensation import huang_condensation_params

            self._sat_params = huang_condensation_params()
        else:
            self._sat_params = None
        super(SimpleBoundaryLayer, self).__init__(**kwargs)

    def _update_constants(self):
        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._Cp = get_constant(
            'heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'
        )
        self._g = get_constant('gravitational_acceleration', 'm s^-2')
        # Latent heat and liquid density of the active condensible: sympl's for
        # water, the profile's for any other (see climt._core.condensibles).
        condensible = get_condensible_constants()
        self._Lv = condensible.Lv
        self._rho_l = (
            get_constant('density_of_liquid_water', 'kg m^-3')
            if condensible.is_water
            else condensible.rho_l
        )

    def array_call(self, state, timestep):
        """Diffuse temperature, humidity and wind profiles for each column."""
        list_out = run_diagnostics(self._diagnostics, state)
        num_cols = state['air_temperature'].shape[1]

        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties
        )
        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties
        )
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
        z0 = np.asarray(
            (list_out if _Z0_NAME in list_out else state)[_Z0_NAME],
            dtype=np.float64,
        ).reshape(num_cols)

        params = BoundaryLayerParams(
            Rd=self._Rd, Cp=self._Cp, g=self._g, k=self._k,
            P0=self._P0, Lv=self._Lv, fb=self._fb, Ric=self._Ric,
        )

        # numba needs real arrays for every branch, so unused slots are zeros.
        zeros = np.zeros(num_cols)
        if self._flux_mode == 2:
            sensible_flux = state['surface_upward_sensible_heat_flux']
            latent_flux = state['surface_upward_latent_heat_flux']
        else:
            sensible_flux = zeros
            latent_flux = zeros

        if self._flux_mode == 3:
            from ..simcloud.condensation import huang_q_sat

            ts = np.asarray(state['surface_temperature'], dtype=np.float64).reshape(num_cols)
            ps = np.asarray(state['surface_air_pressure'], dtype=np.float64).reshape(num_cols)
            q_sat_s = huang_q_sat(ts, ps, self._sat_params)
            dq_sat = (
                huang_q_sat(ts + DQSAT_STEP, ps, self._sat_params)
                - huang_q_sat(ts - DQSAT_STEP, ps, self._sat_params)
            ) / (2.0 * DQSAT_STEP)
            evap_efficiency = np.asarray(
                state[_EVAP_EFF_NAME], dtype=np.float64).reshape(num_cols)
            sens_corr = np.asarray(
                state[SENSIBLE_FLUX_CORRECTION], dtype=np.float64).reshape(num_cols)
            lat_corr = np.asarray(
                state[LATENT_FLUX_CORRECTION], dtype=np.float64).reshape(num_cols)
        else:
            q_sat_s = dq_sat = evap_efficiency = sens_corr = lat_corr = zeros
        r_T = np.zeros(num_cols)
        r_q = np.zeros(num_cols)

        t_int_0 = 0.5 * (state['air_temperature'][1] + state['air_temperature'][0])
        q_int_0 = 0.5 * (state['specific_humidity'][1] + state['specific_humidity'][0])
        u_int_0 = 0.5 * (state['eastward_wind'][1] + state['eastward_wind'][0])
        v_int_0 = 0.5 * (state['northward_wind'][1] + state['northward_wind'][0])
        rho_s = state['air_pressure_on_interface_levels'][1] / (
            self._Rd * (1.0 + 0.608 * q_int_0) * t_int_0
        )
        wind_0 = np.maximum(
            np.sqrt(v_int_0 * v_int_0 + u_int_0 * u_int_0), 1.0
        )
        cond_m = bulk_conductance(rho_s, c_m, wind_0)
        cond_h = bulk_conductance(rho_s, c_h, wind_0)
        geo_0 = np.zeros(num_cols)

        _boundary_layer_kernel(
            state['air_temperature'],
            state['surface_temperature'],
            state['air_pressure'],
            state['air_pressure_on_interface_levels'],
            state['surface_air_pressure'],
            state['specific_humidity'],
            state['surface_specific_humidity'],
            state['northward_wind'],
            state['eastward_wind'],
            sensible_flux,
            latent_flux,
            evap_efficiency, q_sat_s, sens_corr, lat_corr,
            c_m,
            cond_m,
            cond_h,
            z0,
            new_state['air_temperature'],
            new_state['specific_humidity'],
            new_state['northward_wind'],
            new_state['eastward_wind'],
            diagnostics['boundary_layer_height'],
            geo_0, r_T, r_q,
            params,
            num_cols,
            # A plain float, not the unyt_quantity UnytTimeDelta.total_seconds()
            # returns: numba strips the units on the way in, but Pyodide has no
            # numba, and the pure-Python kernel then adds seconds to the
            # dimensionless tridiagonal diagonal in _diffuse_profile. Same
            # coercion, same reason, as sea_ice/component.py.
            float(timestep.total_seconds()),
            self._flux_mode,
            self._diffuse_dse,
        )

        if self._flux_mode in (1, 3):
            coupled = self._flux_mode == 3
            fluxes = bulk_fluxes(
                wind_speed=wind_0,
                surface_temperature=state['surface_temperature'],
                air_temperature=new_state['air_temperature'][0] + geo_0,
                surface_specific_humidity=(
                    q_sat_s if coupled else state['surface_specific_humidity']),
                air_specific_humidity=new_state['specific_humidity'][0],
                air_density=rho_s,
                bulk_coefficient=c_h,
                latent_heat=self._Lv,
                beta=evap_efficiency if coupled else 1.0,
                heat_capacity=self._Cp,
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
                wind_speed=wind_0,
                air_density=rho_s,
                saturation_humidity_derivative=dq_sat,
                bulk_coefficient=c_h,
                latent_heat=self._Lv,
                beta=evap_efficiency,
                heat_capacity=self._Cp,
            )
            diagnostics[SENSIBLE_FLUX_DERIVATIVE][:] = d_sh_bare * (1.0 - r_T)
            diagnostics[LATENT_FLUX_DERIVATIVE][:] = d_lh_bare * (1.0 - r_q)
        # Post-solve layer-0 winds, so the stress equals the momentum the
        # column actually lost. The surface value for momentum is no-slip
        # (X_s == 0), hence no (0 - u) difference here -- just the drag.
        east_stress, north_stress = bulk_stress(
            wind_0,
            new_state['eastward_wind'][0],
            new_state['northward_wind'][0],
            rho_s,
            c_m,
        )
        diagnostics['surface_downward_eastward_stress'][:] = east_stress
        diagnostics['surface_downward_northward_stress'][:] = north_stress

        return diagnostics, new_state
