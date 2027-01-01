"""``YSUBoundaryLayerFortran``: the YSU scheme of ccpp-physics as a component."""
import numpy as np
from climt_fv import air_column
from sympl import Stepper, initialize_numpy_arrays_with_properties

from ..._core.atmospheric_properties import get_active_condensible
from ..._core.diagnostic_lists import run_diagnostics
from ..._core.fortran import load_extension, unavailable_error
from ..._core.jax_support import is_jax_array
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties
from ..stable_boundary_layer.diffusivity import bulk_richardson_number
from .interface import (
    DRAG_HEAT,
    DRAG_MOMENTUM,
    EASTWARD_FLUX,
    HEATING_PROPERTIES,
    LONGWAVE_HEATING,
    NORTHWARD_FLUX,
    OUTPUT_PROPERTIES,
    SENSIBLE_FLUX,
    SHORTWAVE_HEATING,
    SURFACE_HEAT_FLUXES,
    VAPOUR_FLUX,
    component_properties,
    drag_list,
    friction_scales,
    read_constants,
    surface_heat_fluxes,
)

_ysu = load_extension("_ysu")

_PORT = 'YSUBoundaryLayer'
_CLOUD = ('cloud_liquid_water_mixing_ratio', 'cloud_ice_mixing_ratio')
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
    nothing, but its friction still drives the mixing of the air, which in
    ``YSUBoundaryLayer`` it does not. The friction
    velocity is at least 0.01 m/s, so weak mixing remains in that mode and where
    the drag vanishes. The heat
    and vapour fluxes are explicit, so a step long enough for them to exchange
    more than the lowest layer holds overshoots.

    **Uniform layers.** Where the potential temperature is exactly uniform, round-off decides
    part of the first step. Under 200 W m^-2 a dry layer of 1000 m, with no jump at its top, warms
    at the ground by 0.50 or by 1.40 K in the first 10 minutes, for a gradient of -1e-6 or +1e-6 K/m;
    after an hour the two agree to 0.03 K there. ``YSUBoundaryLayer`` does the same, and its docstring
    says why.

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
        self._diagnostics = drag_list(diagnostics, gustiness)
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
            cloud_inputs = {**cloud, **HEATING_PROPERTIES}
        # What the Fortran mixes, in its order: vapour, cloud liquid, cloud ice
        # (None: zeros), then any others.
        cloud_slots = _CLOUD if self._cloud_top_mixing else (None, None)
        self._mixed = ('specific_humidity', *cloud_slots,
                       *(name for name in tracers if name not in cloud_slots))
        self.output_properties = {**OUTPUT_PROPERTIES, **tracers}

        self.input_properties, own_diagnostics, exposed = component_properties(
            self, surface_fluxes, self._diagnostics, {**tracers, **cloud_inputs})
        self._exposed_diagnostics = tuple(exposed)
        self.diagnostic_properties = {**exposed, **own_diagnostics}

        self._constants = read_constants()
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
        constants = self._constants
        Rd, Cp, g, eps_v = constants.Rd, constants.Cp, constants.g, constants.eps_v
        dt = float(timestep.total_seconds())

        column = air_column(T, q, p, p_int, ps, Rd, g, eps_v)
        z, z_int = column.z, column.z_interface
        _, wind, richardson = bulk_richardson_number(
            T[0], q[0], u[0], v[0], p[0], ps, field('surface_temperature'),
            field('surface_specific_humidity'), Rd, Cp, g, eps_v,
            ps,                     # any reference pressure: it cancels
            self._gust, np)

        c_m, stress, psim, psih = friction_scales(
            field(DRAG_MOMENTUM), field(DRAG_HEAT), wind, constants.karman, np)

        sensible, latent = surface_heat_fluxes(
            self._surface_fluxes, field, z[0], wind, constants, np)
        # The Fortran's density of the lowest layer: surface pressure, not p[0].
        rho_surface = ps / (Rd * T[0] * (1.0 + eps_v * q[0]))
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
            shortwave, longwave = field(SHORTWAVE_HEATING), field(LONGWAVE_HEATING)
        mixed = np.stack([nothing if name is None else field(name) for name in self._mixed])

        result = _ysu.run_ysu(
            u, v, T, mixed, p, p_int, (p / reference) ** (Rd / Cp), g * z, g * z_int,
            shortwave, longwave, ps, stress,
            np.zeros_like(ps),      # the roughness length, which the Fortran does not use here
            psim, psih, sensible / (rho_surface * Cp), latent / (rho_surface * constants.Lv),
            wspd, richardson,
            g=g, rd=Rd, cp=Cp, rv=constants.Rv, latent_heat=constants.Lv, karman=constants.karman,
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
