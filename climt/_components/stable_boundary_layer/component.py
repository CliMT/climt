import copy

import numpy as np
from climt_fv import Mixing, air_column, air_response, mix_column
from sympl import Stepper, get_constant

from ..._core.backend import HAS_NUMBA, jit_compile, prange
from ..._core.condensibles import get_condensible_constants
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..._core.jax_support import is_jax_array, require_x64
from ..._core.surface_fluxes import (
    AIR_RESPONSE_PROPERTIES,
    air_response_diagnostics,
    bulk_conductance,
    bulk_stress,
    surface_ends,
)
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties
from ..simple_boundary_layer.component import _FLUX_MODES
from .diffusivity import gusty_wind_speed, louis_diffusivities
from .drag import LouisDrag, with_louis_parameters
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
def _louis_diffusivities(T, q, u, v, p, z, params, long_tail):
    """``diffusivity.louis_diffusivities`` as a loop for numba."""
    n, num_cols = T.shape[0] - 1, T.shape[1]
    K_m, K_h = np.empty((n, num_cols)), np.empty((n, num_cols))
    kappa = params.Rd / params.Cp
    for col in prange(num_cols):
        theta_v = T[0, col] * np.power(params.P0 / p[0, col], kappa) * (1.0 + params.eps_v * q[0, col])
        for i in range(n):      # between layers i and i + 1: Ri and K (eqs. 21-24)
            theta_v_below = theta_v
            theta_v = T[i + 1, col] * np.power(params.P0 / p[i + 1, col], kappa) * (1.0 + params.eps_v * q[i + 1, col])
            below, above = z[i, col], z[i + 1, col]
            dz = above - below
            du = u[i + 1, col] - u[i, col]
            dv = v[i + 1, col] - v[i, col]
            shear = np.sqrt((du * du + dv * dv) / (dz * dz) + params.s_min * params.s_min)
            theta_mean = 0.5 * (theta_v_below + theta_v)
            Ri = params.g * (theta_v - theta_v_below) / (theta_mean * shear * shear * dz)
            length = mixing_length(0.5 * (below + above), params.k, params.lam)
            # Eq. 24 takes the lower level as z; l takes the interface height.
            c_m = interface_c(length, below, above, params.b, params.c_star_m)
            c_h = interface_c(length, below, above, params.b, params.c_star_h)
            K_m[i, col] = length * length * shear * stability_function(Ri, c_m, params.b, long_tail)
            K_h[i, col] = length * length * shear * stability_function(Ri, c_h, params.b, long_tail)
    return K_m, K_h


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
    solver, and heat is diffused as dry static energy.

    Every tracer registered with ``sympl.register_tracer`` before the component
    is built is mixed too, with the diffusivity of heat and moisture and no
    surface flux. Tracers must be amounts per mass of air (mixing ratios).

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
        diagnostics=None,
        report_air_response=False,
        friction_heating=False,
        **kwargs,
    ):
        """
        Args:
            surface_fluxes: ``'bulk'``, ``'external'`` or ``None``, as in
                ``SimpleBoundaryLayer``. In ``'external'`` mode momentum still
                uses the drag coefficients. With ``None`` the reported stress is
                that of the drag coefficient, and the air does not feel it.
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
            diagnostics: Optional list of ``DiagnosticComponent`` instances
                producing surface drag coefficients (and any extra
                diagnostics). ``None`` defaults to ``[LouisDrag(...)]`` built
                with this component's constants. ``[]`` reads both drag
                coefficients from the model state.
            report_air_response: report
                ``air_response_resistance_to_surface_flux`` R (m^2 s kg^-1),
                and the two increments of the flux applied, as in
                ``SimpleBoundaryLayer``. Needs
                ``surface_fluxes='external'``. Default False.
            friction_heating: warm the air by the kinetic energy that the mixing
                and the drag take from the wind, before the solve, which mixes
                it. The column's energy then changes by the surface's fluxes
                alone. Default False: that energy is lost.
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
        if report_air_response and surface_fluxes != 'external':
            raise ValueError(
                "report_air_response=True needs surface_fluxes='external', "
                "got %r" % (surface_fluxes,))
        self._report_air_response = bool(report_air_response)
        self._friction_heating = bool(friction_heating)
        tracer_properties = registered_tracer_properties(type(self).output_properties)
        self._tracers = tuple(tracer_properties)
        self.output_properties = {**type(self).output_properties, **tracer_properties}
        self._surface_fluxes = surface_fluxes
        self._long_tail = stable_function == 'long_tail'
        self._b = stability_constant
        self._c_star_m = louis_c_star_momentum
        self._c_star_h = louis_c_star_heat
        self._R = neutral_drag_ratio
        self._lam = asymptotic_mixing_length
        self._gust = gustiness
        self._s_min = minimum_shear

        own_inputs = {**_OWN_INPUT_PROPERTIES, **tracer_properties}
        own_diagnostics = dict(_OWN_DIAGNOSTIC_PROPERTIES)
        if surface_fluxes == 'bulk':
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                own_diagnostics[name] = {'dims': ['*'], 'units': 'W m^-2'}
        elif surface_fluxes == 'external':
            for name in ('surface_upward_sensible_heat_flux',
                         'surface_upward_latent_heat_flux'):
                own_inputs[name] = {'dims': ['*'], 'units': 'W m^-2'}

        if self._report_air_response:
            own_diagnostics.update(AIR_RESPONSE_PROPERTIES)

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
            new._diagnostics = [with_louis_parameters(self._diagnostics[0], values)]
        return new

    def array_call(self, state, timestep):
        check_no_later_tracers(self)
        xp = np
        if any(is_jax_array(value) for value in state.values()):
            require_x64(*state.values())
            import jax.numpy as xp
        list_out = run_diagnostics(self._diagnostics, state)
        fields = {**state, **list_out}

        def field(name):
            return xp.asarray(fields[name], dtype=float)

        params = self._params
        dt = float(timestep.total_seconds())
        T, q, p = field('air_temperature'), field('specific_humidity'), field('air_pressure')
        u, v = field('eastward_wind'), field('northward_wind')

        column = air_column(T, q, p, field('air_pressure_on_interface_levels'), field('surface_air_pressure'),
                            params.Rd, params.g, params.eps_v)
        # The scheme: Louis's K. The rest is every boundary layer's.
        K_m, K_h = self._diffusivities(T, q, u, v, p, column.z, xp)

        c_m = field(_CM_NAME)
        wind = gusty_wind_speed(u[0], v[0], params.gust, xp)
        rho_1 = p[0] / (params.Rd * (1.0 + params.eps_v * q[0]) * T[0])
        mixed = mix_column(
            T, q, u, v, [field(name) for name in self._tracers], column, Mixing(K_h, K_h, K_m),
            *surface_ends(self._surface_fluxes, field, bulk_conductance(rho_1, field(_CH_NAME), wind), params.Lv),
            0.0 if self._surface_fluxes is None else bulk_conductance(rho_1, c_m, wind),
            params.Cp, params.g, dt, self._friction_heating)

        new_state = {
            'air_temperature': mixed.T, 'specific_humidity': mixed.q,
            'eastward_wind': mixed.u, 'northward_wind': mixed.v,
            **dict(zip(self._tracers, mixed.tracers)),
        }
        east_stress, north_stress = bulk_stress(wind, mixed.u[0], mixed.v[0], rho_1, c_m)
        diagnostics = {
            'surface_downward_eastward_stress': east_stress,
            'surface_downward_northward_stress': north_stress,
            **{name: xp.asarray(list_out[name]) for name in self._exposed_diagnostics},
        }
        if self._surface_fluxes == 'bulk':      # the fluxes of the solve
            diagnostics['surface_upward_sensible_heat_flux'] = xp.array(mixed.sensible[0])
            diagnostics['surface_upward_latent_heat_flux'] = params.Lv * mixed.vapour[0]
        if self._report_air_response:
            diagnostics.update(air_response_diagnostics(air_response(column, K_h, dt), field, params.Cp, params.Lv))
        return diagnostics, new_state

    def _diffusivities(self, T, q, u, v, p, z, xp):
        """``(K_m, K_h)`` between the layers, compiled for NumPy arrays if numba is there."""
        if xp is np and HAS_NUMBA:
            return _louis_diffusivities(T, q, u, v, p, z, self._params, self._long_tail)
        return louis_diffusivities(T, q, u, v, p, z, self._params, self._long_tail, xp)
