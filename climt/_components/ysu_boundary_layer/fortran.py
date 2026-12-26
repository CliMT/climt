"""``YSUBoundaryLayerFortran``: the YSU scheme of ccpp-physics as a component."""
import numpy as np
from sympl import Stepper, get_constant, initialize_numpy_arrays_with_properties

from ..._core.atmospheric_properties import get_active_condensible
from ..._core.condensibles import get_condensible_constants
from ..._core.diagnostic_lists import run_diagnostics
from ..._core.fortran import load_extension, unavailable_error
from ..._core.jax_support import is_jax_array
from ..._core.surface_fluxes import bulk_fluxes
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties
from ..stable_boundary_layer.diffusivity import bulk_richardson_number, layer_heights
from ..stable_boundary_layer.drag import LouisDrag
from .interface import (
    DRAG_HEAT,
    DRAG_MOMENTUM,
    EASTWARD_FLUX,
    NORTHWARD_FLUX,
    OUTPUT_PROPERTIES,
    SENSIBLE_FLUX,
    SURFACE_HEAT_FLUXES,
    VAPOUR_FLUX,
    component_properties,
)

_ysu = load_extension("_ysu")

_PORT = 'YSUBoundaryLayer'
_CLOUD = ('cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio')
_SHORTWAVE_HEATING = 'air_temperature_tendency_from_shortwave'
_LONGWAVE_HEATING = 'air_temperature_tendency_from_longwave'
#: m s^-1. The Fortran divides by u*^3, and its momentum counter-gradient under
#: a cooling cloud top grows as 1/u*^2, so u* must not go to zero with the drag
#: coefficient (``FriersonDrag``'s does over a very stable surface).
_SMALLEST_FRICTION_VELOCITY = 0.01
#: Stand-ins for zero drag coefficients where the Fortran divides by them.
_SMALLEST_MOMENTUM_COEFFICIENT = 1e-20
_SMALLEST_HEAT_COEFFICIENT = 1e-30
#: m s^-1. The Fortran's ``wspd`` enters its drag, as 1/wspd^2, and the momentum
#: counter-gradient, as 1/wspd, and nothing else: this one takes both away.
_WIND_WITHOUT_DRAG = 1e8
#: Added to the lowest wind speed by the Fortran (``wspd1``), m s^-1.
_FORTRAN_WIND_OFFSET = 1e-9
#: Pa. Compiled into the Fortran, where it finds the temperature at the cloud top.
_FORTRAN_REFERENCE_PRESSURE = 100000.0


def _flux_from_above(rate):
    """Running sum from the top down of ``rate`` (per layer, ``(nlev, ncol)``):
    the upward flux through each interface that gives every layer its rate,
    with none through the top."""
    flux = np.zeros((rate.shape[0] + 1,) + rate.shape[1:])
    flux[:-1] = np.cumsum(rate[::-1], axis=0)[::-1]
    return flux


class YSUBoundaryLayerFortran(Stepper):
    """The YSU nonlocal boundary layer, run by the original Fortran.

    The scheme of Hong, Noh and Dudhia (2006, Mon. Wea. Rev.) as ccpp-physics
    has it (``ysuvdif.F90``, unchanged but for the cloud-top switch, which is now
    an argument; it comes with ``climt-fortran`` 2.1.0).
    Over a heated surface it mixes with a K that has a profile over the whole
    boundary layer, adds a counter-gradient term for heat and momentum, and
    entrains air through the layer's top.

    It takes and returns the same state, surface-flux modes and diagnostics as
    ``YSUBoundaryLayer``, climt's NumPy and JAX port, so that one can replace
    the other. The physics differs where the port mends or extends the scheme:

    ===============================  =======================================  ======================
    ..                               ``YSUBoundaryLayerFortran``              ``YSUBoundaryLayer``
    ===============================  =======================================  ======================
    Heat mixed                       potential temperature: loses 0.3% of     dry static energy:
                                     the sensible heat over the ocean, 1.8%   closes
                                     at 200 W m^-2
    Friction heat                    not returned                             returned
    Stable mixing                    YSU's own, 1/(1 + 5 Ri)^2: **the night   Louis, long tail
                                     side can decouple**
    Cloud                            YSU's cloud-top term,                    cloudy buoyancy
                                     ``cloud_top_mixing=False`` by default,
                                     water only
    Surface fluxes in 'bulk' mode    from the start of the step               implicit
    ``report_air_response``          refused                                  available
    JAX                              none; the JAX builders refuse it         yes
    ===============================  =======================================  ======================

    **Fluxes.** The Fortran returns tendencies only. The four fluxes between
    layers are the sums of mass times tendency from the top down, so their
    differences are the tendencies by construction. At the ground the vapour
    and momentum fluxes are the surface's. The sensible heat flux there is
    smaller than ``surface_upward_sensible_heat_flux`` by the heat the scheme
    loses, the first row of the table: mixing potential temperature conserves
    its mass integral, not that of ``c_p T + g z``. With 60 levels and a step of
    600 s, the column misses 1.7% of 200 W m^-2 into a dry layer 1.5 km deep, and
    2.3% for a layer of 2 km (2.6% at a surface pressure of 600 hPa, 2.2% at
    10 bar). Potential temperature is taken relative to the surface pressure. With
    ``cloud_top_mixing=True`` it has to be relative to 1e5 Pa, which is compiled
    in, and the column gains about (p_s / 1e5 Pa)^(R/c_p) times the heat it is
    given: in the 2 km layer it misses 16% at 600 hPa, and gets 10% too much at
    1500 hPa and 89% too much at 10 bar.

    **Surface.** The drag coefficients come from ``diagnostics`` (default
    ``[LouisDrag(gustiness=gustiness)]``), or from the state where the list
    does not make them. The drag on the lowest layer is implicit and equals
    that of ``StableBoundaryLayer``: rho C_m |v| times the new wind. In light
    wind the counter-gradient term of momentum is too large by sqrt(|v| / |u_1|),
    |v| being the wind with ``gustiness`` and |u_1| the one without (1.5 times at
    0.5 m/s with the default 1 m/s), because the Fortran has one wind speed for
    this term and the drag. With ``surface_fluxes=None`` the surface exchanges
    nothing, but its friction still drives the mixing of the air. The friction
    velocity is at least 0.01 m/s, so weak mixing remains in that mode and where
    the drag vanishes. The heat
    and vapour fluxes are explicit, so a step long enough for them to exchange
    more than the lowest layer holds overshoots.

    **Tracers.** Every tracer registered with ``sympl.register_tracer`` before
    the component is built is mixed, with the diffusivity of vapour and without
    the entrainment flux vapour gets. Tracers must be amounts per mass of air.
    Nothing limits the entrainment flux of vapour, so at long steps a dry layer
    can be left with a small negative humidity.

    **Cloud.** With ``cloud_top_mixing=True`` the scheme reads
    ``cloud_liquid_water_mixing_ratio``, ``cloud_ice_mixing_ratio`` and the
    heating rates ``air_temperature_tendency_from_longwave`` and
    ``..._shortwave``. It then also takes Ri in cloud as moist. The scheme mixes
    the cloud it is given: the mixed cloud is an output if the cloud is a
    registered tracer, and is discarded if not. A boundary layer that reaches
    the model top under cloud raises RuntimeError. With the switch off no cloud
    is read, and cloud that is a registered tracer is mixed like any other.
    """

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics
    output_properties = OUTPUT_PROPERTIES

    def __init__(
        self,
        surface_fluxes='bulk',
        diagnostics=None,
        gustiness=1.0,
        cloud_top_mixing=False,
        report_air_response=False,
        **kwargs,
    ):
        """
        Args:
            surface_fluxes: ``'bulk'`` (the bulk formula at the start of the
                step), ``'external'`` (the surface's fluxes, read from the
                state; momentum still uses the drag coefficient) or ``None``
                (no fluxes of heat, vapour or momentum; the air is still mixed,
                with the friction velocity of the drag coefficient).
            diagnostics: list of ``DiagnosticComponent`` instances producing
                the surface drag coefficients (and any extra diagnostics).
                ``None`` means ``[LouisDrag(gustiness=gustiness)]``; ``[]``
                reads both coefficients from the state.
            gustiness: velocity (m/s) added in quadrature to the wind of the
                lowest level. When passing a custom ``diagnostics`` list, pass
                a non-default value to both this component and ``LouisDrag``.
            cloud_top_mixing: turn on YSU's mixing driven by radiative cooling
                at the cloud top. Water only.
            report_air_response: refused; ``YSUBoundaryLayer`` has it.
        """
        if _ysu is None:
            raise unavailable_error('YSUBoundaryLayerFortran')
        if report_air_response:
            raise ValueError(
                "YSUBoundaryLayerFortran cannot report the air's response: the "
                "Fortran does not return its diffusivities. Use %s." % _PORT)
        if not gustiness > 0.0:
            raise ValueError(
                "gustiness must be positive (calm air divides by it), got %r"
                % (gustiness,))
        species = get_active_condensible()
        if cloud_top_mixing and species != 'water':
            raise ValueError(
                "cloud_top_mixing=True has water's saturation curve and heat of "
                "sublimation compiled in, so it cannot be used with %r." % species)
        self._surface_fluxes = surface_fluxes
        self._gust = gustiness
        self._cloud_top_mixing = bool(cloud_top_mixing)

        tracers = registered_tracer_properties(OUTPUT_PROPERTIES)
        cloud_inputs = {}
        if self._cloud_top_mixing:
            # The Fortran needs kg/kg, whatever units a tracer is registered in.
            cloud = {name: {'dims': ['mid_levels', '*'], 'units': 'kg/kg'} for name in _CLOUD}
            tracers.update((name, cloud[name]) for name in _CLOUD if name in tracers)
            heating = {name: {'dims': ['mid_levels', '*'], 'units': 'degK s^-1'}
                       for name in (_SHORTWAVE_HEATING, _LONGWAVE_HEATING)}
            cloud_inputs = {**cloud, **heating}
        # What the Fortran mixes, in its order: vapour, cloud liquid, cloud ice
        # (None: zeros), then any others.
        cloud_slots = _CLOUD if self._cloud_top_mixing else (None, None)
        self._mixed = ('specific_humidity', *cloud_slots,
                       *(name for name in tracers if name not in cloud_slots))
        self.output_properties = {**OUTPUT_PROPERTIES, **tracers}

        self._diagnostics = (
            [LouisDrag(gustiness=gustiness)] if diagnostics is None else list(diagnostics))
        self.input_properties, own_diagnostics, exposed = component_properties(
            self, surface_fluxes, self._diagnostics, {**tracers, **cloud_inputs})
        self._exposed_diagnostics = tuple(exposed)
        self.diagnostic_properties = {**exposed, **own_diagnostics}

        condensible = get_condensible_constants()
        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._Cp = get_constant(
            'heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1')
        self._g = get_constant('gravitational_acceleration', 'm s^-2')
        self._k = get_constant('von_karman_constant', 'dimensionless')
        self._Rv = condensible.Rv
        self._Lv = condensible.Lv
        self._eps_v = condensible.Rv / self._Rd - 1.0
        self._rho_l = (
            get_constant('density_of_liquid_water', 'kg m^-3')
            if condensible.is_water else condensible.rho_l)
        super().__init__(**kwargs)

    def array_call(self, state, timestep):
        if any(is_jax_array(value) for value in state.values()):
            raise TypeError(
                "YSUBoundaryLayerFortran runs compiled Fortran and has no JAX "
                "path; use %s." % _PORT)
        # Not the inputs: cloud can be one without being mixed for the state.
        check_no_later_tracers(self, moved=self.output_properties)
        list_out = run_diagnostics(self._diagnostics, state)
        fields = {**state, **list_out}

        def field(name):
            return np.asarray(fields[name], dtype=np.float64)

        T, q = field('air_temperature'), field('specific_humidity')
        u, v = field('eastward_wind'), field('northward_wind')
        p, p_int = field('air_pressure'), field('air_pressure_on_interface_levels')
        ps = field('surface_air_pressure')
        Rd, Cp, g = self._Rd, self._Cp, self._g
        dt = float(timestep.total_seconds())

        z, z_int = layer_heights(T, q, p, p_int, ps, Rd, g, self._eps_v, np)
        _, wind, richardson = bulk_richardson_number(
            T[0], q[0], u[0], v[0], p[0], ps, field('surface_temperature'),
            field('surface_specific_humidity'), Rd, Cp, g, self._eps_v,
            ps,                     # any reference pressure: it cancels
            self._gust, np)

        # u*^2, and the profile functions psim = kappa / sqrt(C_m) and
        # psih = kappa sqrt(C_m) / C_h that go with the drag coefficients.
        c_m = np.maximum(field(DRAG_MOMENTUM), _SMALLEST_MOMENTUM_COEFFICIENT)
        c_h = np.maximum(field(DRAG_HEAT), _SMALLEST_HEAT_COEFFICIENT)
        stress = np.maximum(c_m * wind * wind, _SMALLEST_FRICTION_VELOCITY ** 2)
        root_c_m = np.sqrt(stress) / wind
        psim = self._k / root_c_m
        psih = self._k * root_c_m / c_h

        sensible, latent = self._surface_heat_fluxes(fields, T, q, p, z, wind)
        # The Fortran's density of the lowest layer: surface pressure, not p[0].
        rho_surface = ps / (Rd * T[0] * (1.0 + self._eps_v * q[0]))
        # Its drag is rho_surface u*^2 |u_1| / wspd^2. This wspd makes that
        # rho C_m wind with rho at p[0], the drag of StableBoundaryLayer, also
        # where u* is at its floor.
        speed = np.sqrt(u[0] * u[0] + v[0] * v[0]) + _FORTRAN_WIND_OFFSET
        wspd = np.sqrt(stress * speed * ps / (c_m * wind * p[0]))
        if self._surface_fluxes is None:
            wspd = np.full_like(wspd, _WIND_WITHOUT_DRAG)
        # The scheme gives the surface's heat to potential temperature. Relative
        # to the ground's pressure, that is the heat it was given.
        reference = _FORTRAN_REFERENCE_PRESSURE if self._cloud_top_mixing else ps

        nothing = np.zeros_like(T)
        shortwave = longwave = nothing
        if self._cloud_top_mixing:
            shortwave, longwave = field(_SHORTWAVE_HEATING), field(_LONGWAVE_HEATING)
        mixed = np.stack([nothing if name is None else field(name) for name in self._mixed])

        result = _ysu.run_ysu(
            u, v, T, mixed, p, p_int, (p / reference) ** (Rd / Cp), g * z, g * z_int,
            shortwave, longwave, ps, stress,
            np.zeros_like(ps),      # the roughness length, which the Fortran does not use here
            psim, psih, sensible / (rho_surface * Cp), latent / (rho_surface * self._Lv),
            wspd, richardson,
            g=g, rd=Rd, cp=Cp, rv=self._Rv, latent_heat=self._Lv, karman=self._k,
            dt=0.5 * dt,            # the Fortran solves over twice the dt it is given
            cloud_top_mixing=self._cloud_top_mixing,
        )

        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties)
        new_state['air_temperature'][:] = T + dt * result.dT
        new_state['eastward_wind'][:] = u + dt * result.du
        new_state['northward_wind'][:] = v + dt * result.dv
        for name, before, tendency in zip(self._mixed, mixed, result.dtracers):
            if name in new_state:
                new_state[name][:] = before + dt * tendency

        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties)
        for name in self._exposed_diagnostics:
            diagnostics[name][:] = np.asarray(list_out[name])
        if self._surface_fluxes == 'bulk':
            for name, flux in zip(SURFACE_HEAT_FLUXES, (sensible, latent)):
                diagnostics[name][:] = flux
        mass = (p_int[:-1] - p_int[1:]) / g
        eastward = -_flux_from_above(mass * result.du)
        northward = -_flux_from_above(mass * result.dv)
        diagnostics[SENSIBLE_FLUX][:] = Cp * _flux_from_above(mass * result.dT)
        diagnostics[VAPOUR_FLUX][:] = _flux_from_above(mass * result.dtracers[0])
        diagnostics[EASTWARD_FLUX][:] = eastward
        diagnostics[NORTHWARD_FLUX][:] = northward
        diagnostics['surface_downward_eastward_stress'][:] = eastward[0]
        diagnostics['surface_downward_northward_stress'][:] = northward[0]
        diagnostics['boundary_layer_height'][:] = result.height
        return diagnostics, new_state

    def _surface_heat_fluxes(self, fields, T, q, p, z, wind):
        """Upward sensible and latent heat fluxes (W m^-2) of the step."""
        if self._surface_fluxes is None:
            return np.zeros_like(wind), np.zeros_like(wind)
        if self._surface_fluxes == 'external':
            return tuple(np.asarray(fields[name], dtype=np.float64)
                         for name in SURFACE_HEAT_FLUXES)
        fluxes = bulk_fluxes(
            wind_speed=wind,
            surface_temperature=np.asarray(fields['surface_temperature']),
            # Dry static energy over c_p, as in StableBoundaryLayer.
            air_temperature=T[0] + self._g * z[0] / self._Cp,
            surface_specific_humidity=np.asarray(fields['surface_specific_humidity']),
            air_specific_humidity=q[0],
            air_density=p[0] / (self._Rd * (1.0 + self._eps_v * q[0]) * T[0]),
            bulk_coefficient=np.asarray(fields[DRAG_HEAT]),
            latent_heat=self._Lv,
            heat_capacity=self._Cp,
            liquid_density=self._rho_l,
        )
        return fluxes['sensible_heat_flux'], fluxes['latent_heat_flux']
