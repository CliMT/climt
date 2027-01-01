from typing import NamedTuple

import numpy as np
from climt_fv import Mixing, air_column, air_response, mix_column
from sympl import Stepper, get_constant

from ..._core.backend import jit_compile, prange
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.surface_fluxes import (
    AIR_RESPONSE_PROPERTIES,
    air_response_diagnostics,
    bulk_conductance,
    bulk_stress,
    surface_ends,
)
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties
from ..._core.condensibles import get_condensible_constants


class BoundaryLayerParams(NamedTuple):
    Rd: float
    Cp: float
    g: float
    k: float
    P0: float
    Lv: float
    eps_v: float    # Rv / Rd - 1 of the active condensible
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
    T_int0, q_int0, p_int1, Ts, qs, ps, z0_height, wind_speed, Rd, Cp, g, P0, eps_v
):
    """Surface-layer bulk Richardson number Ri_a (Frierson et al. 2006).

    ``T_int0``, ``q_int0``, and ``p_int1`` are evaluated at the lowest interior
    interface (index 1 of interface levels, between mid levels 0 and 1);
    ``z0_height`` is its height above the surface, ``eps_v`` is Rv / Rd - 1, and
    ``wind_speed`` is the interface wind speed floored at 1 m s^-1.
    """
    pot_virt_temp0 = (
        T_int0 * np.power(P0 / p_int1, Rd / Cp) * (1.0 + eps_v * q_int0)
    )
    pot_virt_temp_surf = (
        Ts * np.power(P0 / ps, Rd / Cp) * (1.0 + eps_v * qs)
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


@jit_compile(parallel=True)
def _frierson_diffusivity(T, q, u, v, p_int, z_int, ps, Ts, qs, C_m, z0, params):
    """``(K, height)``: Frierson's K between the layers (m^2 s^-1) and the depth of the boundary layer (m).

    ``z_int`` is the height of the interfaces (m)."""
    Rd, Cp, g, P0, fb, Ri_c, eps_v = (
        params.Rd, params.Cp, params.g, params.P0, params.fb, params.Ric, params.eps_v)
    n, num_cols = T.shape[0] - 1, T.shape[1]
    K, height = np.zeros((n, num_cols)), np.empty(num_cols)

    for col in prange(num_cols):
        T_int = 0.5 * (T[1:, col] + T[:-1, col])
        q_int = 0.5 * (q[1:, col] + q[:-1, col])
        u_int = 0.5 * (u[1:, col] + u[:-1, col])
        v_int = 0.5 * (v[1:, col] + v[:-1, col])
        col_p_int = p_int[1:-1, col]
        pot_virt_temp = T_int * np.power(P0 / col_p_int, Rd / Cp) * (1.0 + eps_v * q_int)
        z = z_int[1:-1, col]

        wind = np.sqrt(v_int * v_int + u_int * u_int)
        for i in range(n):
            if wind[i] < 1.0:
                wind[i] = 1.0

        Ri_a = surface_richardson_number(
            T_int[0], q_int[0], col_p_int[0], Ts[col], qs[col], ps[col], z[0], wind[0], Rd, Cp, g, P0, eps_v)

        count = 0
        for i in range(n):
            Ri = g * z[i] * (pot_virt_temp[i] - pot_virt_temp[0]) / (pot_virt_temp[0] * wind[i] * wind[i])
            if Ri > Ri_c:
                count = i + 1
                break
        h = z[count - 1]
        height[col] = h

        for i in range(count):
            if z[i] < fb * h:
                K[i, col] = _richardson_diffusivity(Ri_a, wind[0], C_m[col], z[i], z0[col], params)
            else:
                K[i, col] = (
                    _richardson_diffusivity(Ri_a, wind[0], C_m[col], fb * h, z0[col], params)
                    * z[i] / (h * fb)
                    * np.power(1.0 - (z[i] - fb * h) / ((1.0 - fb) * h), 2)
                )
    return K, height


_FLUX_MODES = (None, 'bulk', 'external')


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
    so a well-mixed boundary layer is dry-adiabatic. How the surface enters
    the lowest model level is set by ``surface_fluxes``:

    * ``'bulk'`` (default) -- the component computes the bulk fluxes itself
      from its own exchange coefficient ``C``, the interface wind speed and the
      surface density, and applies them implicitly. It reports the applied heat
      and moisture fluxes as ``surface_upward_sensible_heat_flux`` and
      ``surface_upward_latent_heat_flux`` diagnostics. Momentum uses a no-slip
      surface value, which turns the wind-stress calculation into real drag.
    * ``'external'`` -- the two flux quantities become required *inputs* and are
      applied as prescribed fluxes, so a surface component's fluxes reach the
      atmosphere. Momentum still uses the internal bulk drag.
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

    Every tracer registered with ``sympl.register_tracer`` before the component
    is built is mixed too, with the diffusivity of heat and moisture and no
    surface flux. Tracers must be amounts per mass of air (mixing ratios).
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
                 diagnostics=None, report_air_response=False,
                 friction_heating=False, **kwargs):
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
                  separate surface-flux component must supply the fluxes. The
                  reported stress is then that of the drag coefficient; the air
                  does not feel it.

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
            diagnostics: Optional list of ``DiagnosticComponent`` instances
                producing surface drag coefficients (and any extra
                diagnostics). ``None`` defaults to
                ``[FriersonDrag(critical_richardson_number=...)]``. ``[]``
                reads both drag coefficients from the model state. Outputs
                from ``diagnostics`` take precedence over values already in
                ``state``.
            report_air_response: report
                ``air_response_resistance_to_surface_flux`` R (m^2 s kg^-1),
                the lowest layer's implicit response to a surface flux:
                a flux change dH (dE) moves the lowest-layer temperature
                (humidity) by R dH / Cp (R dE). Also reports what the flux
                it applied in this call added to the lowest layer,
                ``air_temperature_response_to_surface_flux`` = R H / Cp (K) and
                ``specific_humidity_response_to_surface_flux`` = R LE / Lv
                (kg kg^-1): the lowest layer's values minus these are the
                no-flux values T1*, q1* that a surface needs in its bulk
                formula. Needs ``surface_fluxes='external'``. Default False.
            friction_heating: warm the air by the kinetic energy that the mixing
                and the drag take from the wind, before the solve, which mixes
                it. The column's energy then changes by the surface's fluxes
                alone. Default False: that energy is lost.
        """
        if report_air_response and surface_fluxes != 'external':
            raise ValueError(
                "report_air_response=True needs surface_fluxes='external', "
                "got %r" % (surface_fluxes,)
            )
        self._report_air_response = bool(report_air_response)
        self._friction_heating = bool(friction_heating)
        if surface_fluxes not in _FLUX_MODES:
            raise ValueError(
                "surface_fluxes must be 'bulk', 'external' or None, got %r"
                % (surface_fluxes,)
            )
        tracer_properties = registered_tracer_properties(type(self).output_properties)
        self._tracers = tuple(tracer_properties)
        self.output_properties = {**type(self).output_properties, **tracer_properties}
        self._surface_fluxes = surface_fluxes
        # A physical constant: the registry's, as SecondBEST reads it.
        self._k = get_constant("von_karman_constant", "dimensionless")
        self._fb = specific_fraction
        self._P0 = reference_pressure
        self._Ric = critical_richardson_number

        own_inputs = {**_OWN_INPUT_PROPERTIES, **tracer_properties}
        own_diagnostics = dict(_OWN_DIAGNOSTIC_PROPERTIES)
        if surface_fluxes == 'bulk':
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

        if self._report_air_response:
            own_diagnostics.update(AIR_RESPONSE_PROPERTIES)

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
        super(SimpleBoundaryLayer, self).__init__(**kwargs)

    def _update_constants(self):
        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._Cp = get_constant(
            'heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'
        )
        self._g = get_constant('gravitational_acceleration', 'm s^-2')
        # Of the active condensible: sympl's for water, the profile's for any
        # other (see climt._core.condensibles).
        condensible = get_condensible_constants()
        self._Lv = condensible.Lv
        self._eps_v = condensible.Rv / self._Rd - 1.0

    def array_call(self, state, timestep):
        """Diffuse temperature, humidity, tracer and wind profiles for each column."""
        check_no_later_tracers(self)
        list_out = run_diagnostics(self._diagnostics, state)
        fields = {**state, **list_out}

        def field(name):
            return np.asarray(fields[name], dtype=float)

        # A plain float, not the unyt_quantity UnytTimeDelta.total_seconds() returns, whose
        # seconds would not go with the solver's dimensionless diagonal.
        dt = float(timestep.total_seconds())
        T, q = field('air_temperature'), field('specific_humidity')
        u, v = field('eastward_wind'), field('northward_wind')
        p_int, ps = field('air_pressure_on_interface_levels'), field('surface_air_pressure')
        c_m = field(_CM_NAME)

        column = air_column(T, q, field('air_pressure'), p_int, ps, self._Rd, self._g, self._eps_v)
        # The scheme: Frierson's K. The rest is every boundary layer's.
        K, height = _frierson_diffusivity(
            T, q, u, v, p_int, column.z_interface, ps, field('surface_temperature'), field('surface_specific_humidity'),
            c_m, field(_Z0_NAME),
            BoundaryLayerParams(Rd=self._Rd, Cp=self._Cp, g=self._g, k=self._k,
                                P0=self._P0, Lv=self._Lv, eps_v=self._eps_v, fb=self._fb, Ric=self._Ric))

        # The surface exchange has the wind and density at the top of the lowest layer.
        u_int, v_int = 0.5 * (u[1] + u[0]), 0.5 * (v[1] + v[0])
        wind = np.maximum(np.sqrt(v_int * v_int + u_int * u_int), 1.0)
        rho = column.rho[0]
        mixed = mix_column(
            T, q, u, v, [field(name) for name in self._tracers], column, Mixing(K, K, K),
            *surface_ends(self._surface_fluxes, field, bulk_conductance(rho, field(_CH_NAME), wind), self._Lv),
            0.0 if self._surface_fluxes is None else bulk_conductance(rho, c_m, wind),
            self._Cp, self._g, dt, self._friction_heating)

        new_state = {
            'air_temperature': mixed.T, 'specific_humidity': mixed.q,
            'eastward_wind': mixed.u, 'northward_wind': mixed.v,
            **dict(zip(self._tracers, mixed.tracers)),
        }
        # The new lowest winds, so the stress equals the momentum the column actually
        # lost. The surface is at rest, hence no difference here, just the drag.
        east_stress, north_stress = bulk_stress(wind, mixed.u[0], mixed.v[0], rho, c_m)
        diagnostics = {
            'surface_downward_eastward_stress': east_stress,
            'surface_downward_northward_stress': north_stress,
            'boundary_layer_height': height,
            **{name: np.asarray(list_out[name]) for name in self._exposed_diagnostics},
        }
        if self._surface_fluxes == 'bulk':      # the fluxes of the solve
            diagnostics['surface_upward_sensible_heat_flux'] = np.array(mixed.sensible[0])
            diagnostics['surface_upward_latent_heat_flux'] = self._Lv * mixed.vapour[0]
        if self._report_air_response:
            diagnostics.update(air_response_diagnostics(air_response(column, K, dt), field, self._Cp, self._Lv))
        return diagnostics, new_state
