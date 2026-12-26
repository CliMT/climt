"""``YSUBoundaryLayer``: climt's port of the YSU nonlocal boundary layer."""
import copy

import numpy as np
from sympl import Stepper, get_constant

from ..._core.diagnostic_lists import run_diagnostics
from ..._core.jax_support import is_jax_array, require_x64
from ..._core.saturation import saturation_params
from ..._core.surface_fluxes import (
    AIR_HUMIDITY_RESPONSE,
    AIR_RESPONSE,
    AIR_RESPONSE_PROPERTIES,
    AIR_TEMPERATURE_RESPONSE,
    air_response_increments,
    bulk_conductance,
)
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties
from ..stable_boundary_layer.diffusivity import bulk_richardson_number, louis_column
from ..stable_boundary_layer.drag import with_louis_parameters
from ..stable_boundary_layer.stability import StableBoundaryLayerParams
from .closure import SurfaceLayer, ysu_closure
from .cloud import Cloud, parcel_lift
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
from .mixing import air_response, layer_mass, mix_column
from .params import YSUParams

_CLOUD_FRACTION = 'cloud_area_fraction_in_atmosphere_layer'
_CLOUD_INPUTS = {_CLOUD_FRACTION: {'dims': ['mid_levels', '*'], 'units': 'dimensionless'}, **HEATING_PROPERTIES}


def _column_diffusion():
    try:
        from climt_fv import column_diffusion
    except ImportError as err:      # not installed, or older than the function
        raise ImportError(
            "YSUBoundaryLayer needs climt_fv.column_diffusion, of climt-fv 0.3.0 or later: "
            "pip install -U git+https://github.com/CliMT/climt-fv") from err
    return column_diffusion


class YSUBoundaryLayer(Stepper):
    """The YSU nonlocal boundary layer (Hong, Noh and Dudhia 2006), with closed budgets.

    Over a heated surface, large eddies mix the whole boundary layer whatever
    the local gradient is. The scheme gives them a diffusivity K with a profile
    over the depth h of the layer, a counter-gradient term for heat and momentum,
    and a flux at h that entrains the air above. Everywhere else, and in every
    column whose surface does not heat the air, K is ``StableBoundaryLayer``'s
    (Louis 1979 with the long stable tail). There, with
    ``friction_heating=False``, the two components give the same result.

    ``YSUBoundaryLayerFortran`` runs the original code, takes and returns the
    same state, and is the reference for this one. Its docstring lists where the
    physics differs. This component needs climt-fv, whose ``column_diffusion``
    does the mixing.

    **Budgets.** What is mixed is dry static energy, specific humidity, the two
    winds and the tracers. At the heights of the start of the step, the column's
    c_p T + g z + L q + u^2/2 changes by the surface's sensible and latent heat,
    to round-off and at any timestep, and its vapour and momentum by the
    surface's fluxes. For the energy this needs ``friction_heating=True``: the
    kinetic energy that the momentum fluxes remove then heats the layers on
    either side of them, and the drag's heats the lowest layer. This heat is mixed
    in the same step, so it does not pile up at the ground when the step is long.
    It can be slightly negative between two layers (to -0.2 W m^-2 in a 900 s
    step), where a nonlocal flux, or a shear that turns within the step, carries
    momentum up the gradient of the wind. Without friction heat the column loses
    0.2 to 0.4 W m^-2 at 5 m/s and 7 to 9 at 20 m/s in the columns of the tests.
    (The vapour's own mass and heat capacity are not in this energy.)

    **Fluxes between layers.** The four fluxes reported on interface levels are
    those that changed the state: each layer's change is the difference of two
    of them. At the ground they are the surface's fluxes and stress.
    The sensible heat flux is that of dry static energy. It carries friction heat
    from the layer where it arose, but not the source itself: to rebuild the
    temperature from the fluxes, add that heat to each layer, or switch it off.

    **Surface.** With ``surface_fluxes='bulk'`` the fluxes and the drag are
    implicit in the lowest layer; the depth and the nonlocal terms use the flux
    at the start of the step. ``'external'`` applies the fluxes in the state, the
    drag as before. With ``None`` nothing is exchanged with the ground, momentum
    included, there are no nonlocal terms, and the free air's K mixes the
    column. The stress reported is then zero. ``YSUBoundaryLayerFortran`` differs in
    that mode: it keeps the friction velocity, whose turbulence goes on mixing the
    layer. ``StableBoundaryLayer`` reports the stress that it does not apply.
    With ``report_air_response=True`` (``'external'`` only) the component tells an
    implicit surface how its lowest layer answers to the flux: the resistance R, and
    what the flux it applied added to that layer's temperature and humidity. For heat,
    R is exact at this step's diffusivity: the mixing is linear in the flux, and the
    friction heat does not depend on it. The depth, K and the nonlocal fluxes do depend
    on it, and R leaves that out. The surface uses the same R for vapour, whose K is
    smaller than that of heat in a convective layer: there the humidity answers more
    than R says, by a quarter in the columns of the tests. Neither touches a budget or a
    steady state: the air takes the flux it is given, and at a steady state R cancels.
    A layer is convective only if the flux of buoyancy is upward and the surface
    is also warmer (virtual temperature) than the air. For its velocity scales
    alone, the friction velocity is at least 0.01 m/s; the drag is not changed.

    **Humidity.** Entrainment never takes more vapour from a layer than it holds,
    and mixing down the gradient cannot make a layer negative. A downward vapour
    flux prescribed at the ground (dew, in ``'external'`` mode) has no such
    limit: a long step can take more than the lowest layer holds and leave it
    negative.

    **Long steps.** The entrainment fluxes of heat and momentum are explicit and,
    as in the Fortran, have no limit like that of vapour. Where the air entrained
    in a step is deeper than the layer above h, that layer overshoots the value
    it is mixed towards. On climt's 50 levels this does not happen up to 600 s;
    in rare columns the wind overshoots by 0.2 m/s at 900 s and by 2 m/s at
    1800 s, for one step. Cloud makes entrainment faster, and this more frequent.

    **Cloud.** ``cloud_buoyancy=True`` is for an ocean planet with cloud in its boundary
    layer. It is climt's own closure, untuned, and not part of the published scheme. It
    needs a cloud scheme and a radiation that sees the cloud: it reads the cloud fraction
    and the longwave and shortwave heating rates. Condensation makes a flux of moisture
    five times more buoyant, and the cooling of the cloud's top drives eddies downwards.
    Both make w*^3, and with it K and the entrainment rate, larger. Warming at the top
    lowers the entrainment rate, but no velocity scale falls below the published one.
    The buoyancy flux is integrated from the ground to the top of the layer. The depth is
    found by comparing each level with air of the lowest layer, lifted there and saturated
    in proportion to *that level's* cloud fraction.
    With no cloud and no heating the result is the published scheme's, bit for bit. Cloud
    acts only where the surface heats the layer, so not with ``surface_fluxes=None``.
    The saturation curve and latent heat are those of the active condensible.

    - Dry air entrained into cloud evaporates it, sinks, and entrains more. Under a weak
      inversion this runs away, the instability of cloud tops to entrainment: over a layer
      full of cloud, with air drier by 10 g/kg above, the equation for w_e has no solution
      where theta_v rises across the top by less than about 1.3 K. From about 2.9 K down w_e
      is held at twice what it is without this feedback.
    - In a conditionally unstable troposphere the lifted air stays buoyant from about half
      cover on, and the boundary layer grows into the deep cloud. In a tropical column (300 K,
      6.2 K/km above 550 m, relative humidity 85%, cloud from 550 m to 10 km) the depth is 820,
      1390, 3750 and 7950 m at a cover of 0, 0.3, 0.5 and 0.6, and K reaches its upper limit.
      Where this begins depends on the sounding: in a more stable or drier troposphere it takes
      nearly full cover, or does not happen. Nothing limits it.
    - Only cooling below the diagnosed top counts. Moving 60 W m^-2 up by one layer, to just
      above it, cut the entrainment rate from 8.9 to 3.5 mm/s, that without cooling. On coarse
      layers, or with radiation called less often than this component, the effect of a cooling
      cloud top can come and go.
    - The weight of cloud water is left out of the depth, since no cloud water is read.
    - The stratocumulus case DYCOMS-II RF01, which needs about 3.2 mm/s of entrainment, gets 3.1 in
      25 m layers and 2.2 in 50 m. This does not confirm the size of the closure: with what it
      adds to w*^3 halved or doubled, the rate in 25 m layers is 3.1 or 3.3; without it, 1.8.

    **Tracers.** Every tracer registered with ``sympl.register_tracer`` before
    the component is built is mixed with the diffusivity of vapour. It has no
    flux at the ground and no entrainment flux at h, which in the scheme only heat,
    vapour and momentum have. Tracers must be amounts per mass of air.

    **JAX.** One source runs on NumPy and on JAX arrays (64-bit). A traced model can
    change, and be differentiated with respect to, the numbers of ``YSUParams`` and
    Louis's constants (``jax_parameters()``). A gradient is that of the branch the
    column is in: it does not see the depth pass from one model layer into the next,
    a column begin to convect, or a cap or limit begin to act. A layer of exactly
    neutral air sits at such a jump: round-off decides where a parcel stops there, and
    the gradient in the lowest layer's temperature or humidity says nothing about it.
    Where vapour drives the layer and the sensible heat flux is exactly zero, the
    gradient in that flux is the mean of two different one-sided slopes.

    Surface drag coefficients come from ``diagnostics`` (default
    ``[LouisDrag(gustiness=gustiness)]``), or from the state where the list does
    not make them. The Louis constants of a ``LouisDrag`` passed in ``diagnostics``
    set the drag alone: the K of the free air keeps Louis's defaults. No keyword sets
    them, or the numbers of ``YSUParams``. ``with_jax_parameters`` does, with NumPy
    too: ``ysu.with_jax_parameters({"b": 5.0, "lam": 30.0})`` is a copy with another
    stability constant and asymptotic mixing length (m). It changes the default drag
    to match, but not one passed in ``diagnostics``.
    """

    has_jax_kernel = True

    #: Physical constants, read from the registry when the component is built, by their names
    #: in ``StableBoundaryLayer``. They stay out of ``jax_parameters()`` (so a model's ``params``
    #: hold only tunable numbers), but ``with_jax_parameters`` accepts them.
    jax_constant_fields = ('Rd', 'Cp', 'g', 'k', 'Lv', 'eps_v', 'P0')

    input_properties = {}       # set per instance from diagnostics
    diagnostic_properties = {}  # set per instance from diagnostics
    output_properties = OUTPUT_PROPERTIES

    def __init__(
        self,
        surface_fluxes='bulk',
        diagnostics=None,
        counter_gradient=True,
        entrainment=True,
        friction_heating=True,
        cloud_buoyancy=False,
        gustiness=1.0,
        report_air_response=False,
        **kwargs,
    ):
        """
        Args:
            surface_fluxes: ``'bulk'`` (the bulk formula), ``'external'`` (the
                surface's fluxes, read from the state; momentum still uses the
                drag coefficient) or ``None`` (no exchange with the ground).
            diagnostics: list of ``DiagnosticComponent`` instances producing
                the surface drag coefficients (and any extra diagnostics).
                ``None`` means ``[LouisDrag(gustiness=gustiness)]``; ``[]``
                reads both coefficients from the state.
            counter_gradient: add the counter-gradient fluxes of heat and
                momentum. The depth and K are the same without them.
            entrainment: add the fluxes at the top of the layer, and the
                entrainment zone above it.
            friction_heating: return the kinetic energy that mixing and drag
                remove as heat. ``StableBoundaryLayer`` does not, so switch it
                off to compare the two.
            cloud_buoyancy: add the buoyancy of cloud and of radiative
                heating inside the layer. The component then also reads
                ``cloud_area_fraction_in_atmosphere_layer``,
                ``air_temperature_tendency_from_longwave`` and
                ``..._shortwave``.
            gustiness: velocity (m/s) added in quadrature to the wind of the
                lowest level. When passing a custom ``diagnostics`` list, pass
                a non-default value to both this component and ``LouisDrag``.
            report_air_response: report
                ``air_response_resistance_to_surface_flux`` R (m^2 s kg^-1) and
                the two increments of the flux applied, for a surface that is
                implicit in the air's response. Needs
                ``surface_fluxes='external'``.
        """
        if report_air_response and surface_fluxes != 'external':
            raise ValueError(
                "report_air_response=True needs surface_fluxes='external', got %r" % (surface_fluxes,))
        self._report_air_response = bool(report_air_response)
        self._diffusion = _column_diffusion()
        self._diagnostics = drag_list(diagnostics, gustiness)
        self._has_default_drag = diagnostics is None
        self._surface_fluxes = surface_fluxes
        self._counter_gradient = bool(counter_gradient)
        self._entrainment = bool(entrainment)
        self._friction_heating = bool(friction_heating)
        self._cloud_buoyancy = bool(cloud_buoyancy)

        tracers = registered_tracer_properties(OUTPUT_PROPERTIES)
        self._tracers = tuple(tracers)
        self.output_properties = {**OUTPUT_PROPERTIES, **tracers}
        self.input_properties, own_diagnostics, exposed = component_properties(
            self, surface_fluxes, self._diagnostics,
            {**tracers, **(_CLOUD_INPUTS if self._cloud_buoyancy else {})},
            extra_diagnostics=AIR_RESPONSE_PROPERTIES if self._report_air_response else {})
        self._exposed_diagnostics = tuple(exposed)
        self.diagnostic_properties = {**exposed, **own_diagnostics}

        self._constants = constants = read_constants()
        self._params = YSUParams()
        self._louis = StableBoundaryLayerParams(
            Rd=constants.Rd, Cp=constants.Cp, g=constants.g, k=constants.karman,
            Lv=constants.Lv, eps_v=constants.eps_v,
            P0=get_constant('reference_air_pressure', 'Pa'),    # cancels out of the Richardson numbers
            gust=gustiness)
        self._saturation = saturation_params()
        super().__init__(**kwargs)

    def jax_parameters(self):
        """The numbers that a traced model can change: ``{name: value}``.

        They are all of ``YSUParams``, and the fields of ``StableBoundaryLayerParams`` that
        ``StableBoundaryLayer`` returns too, under the same names and with the same meaning:
        they set the free air's K, and the drag where it is the default one. No name is in both.
        """
        louis = {name: value for name, value in self._louis._asdict().items()
                 if name not in self.jax_constant_fields}
        return {name: float(value) for name, value in {**self._params._asdict(), **louis}.items()}

    def with_jax_parameters(self, values):
        """A shallow copy with the named numbers replaced, in the default drag as well.

        A drag passed in ``diagnostics`` keeps its own parameters.
        """
        ysu, louis = ({name: value for name, value in values.items() if name in part._fields}
                      for part in (self._params, self._louis))
        unknown = [name for name in values if name not in ysu and name not in louis]
        if unknown:
            raise ValueError("{} does not declare {!r} as a JAX parameter; declared: {}".format(
                type(self).__name__, unknown[0], ", ".join(self._params._fields + self._louis._fields)))
        new = copy.copy(self)
        new._params = self._params._replace(**ysu)
        new._louis = self._louis._replace(**louis)
        # The constants are held twice, once under Louis's names.
        names = {'karman' if name == 'k' else name: value for name, value in louis.items()}
        new._constants = self._constants._replace(
            **{name: value for name, value in names.items() if name in self._constants._fields})
        new._saturation = self._saturation._replace(epsilon=new._constants.Rd / new._constants.Rv)
        if self._has_default_drag:
            new._diagnostics = [with_louis_parameters(self._diagnostics[0], louis)]
        return new

    def array_call(self, state, timestep):
        check_no_later_tracers(self)
        xp = np
        if any(is_jax_array(value) for value in state.values()):
            require_x64(*state.values())
            import jax.numpy as xp
        return self._step(state, float(timestep.total_seconds()), xp)

    def _step(self, state, dt, xp):
        """``(diagnostics, new_state)`` as arrays of ``xp``, NumPy or JAX."""
        list_out = run_diagnostics(self._diagnostics, state)
        fields = {**state, **list_out}

        def field(name):
            return xp.asarray(fields[name], dtype=float)

        T, q = field('air_temperature'), field('specific_humidity')
        if T.shape[0] < 2:
            raise ValueError("YSUBoundaryLayer needs at least two layers to mix, got %d" % T.shape[0])
        u, v = field('eastward_wind'), field('northward_wind')
        p, p_int = field('air_pressure'), field('air_pressure_on_interface_levels')
        constants = self._constants
        Cp, Lv = constants.Cp, constants.Lv

        column = louis_column(T, q, u, v, p, p_int, field('surface_air_pressure'), self._louis, True, xp)
        surface, exchange, drag = self._surface_layer(field, column, xp)
        closure = self._closure(field, column, surface, dt, xp)

        heat_end = vapour_end = (0.0, 0.0, 0.0)
        if self._surface_fluxes == 'bulk':
            heat_end = (0.0, exchange, field('surface_temperature'))
            vapour_end = (0.0, exchange, field('surface_specific_humidity'))
        elif self._surface_fluxes == 'external':
            sensible, latent = (field(name) for name in SURFACE_HEAT_FLUXES)
            heat_end, vapour_end = (sensible, 0.0, 0.0), (latent / Lv, 0.0, 0.0)
        else:
            drag = 0.0
        mixed = mix_column(
            T, q, u, v, [field(name) for name in self._tracers], p, p_int, column, closure,
            heat_end, vapour_end, drag, Cp, constants.g, dt, self._friction_heating, self._diffusion, xp)

        new_state = {
            'air_temperature': mixed.T, 'specific_humidity': mixed.q,
            'eastward_wind': mixed.u, 'northward_wind': mixed.v,
            **dict(zip(self._tracers, mixed.tracers)),
        }
        diagnostics = {
            SENSIBLE_FLUX: mixed.sensible,
            VAPOUR_FLUX: mixed.vapour,
            EASTWARD_FLUX: -mixed.momentum_u,
            NORTHWARD_FLUX: -mixed.momentum_v,
            'surface_downward_eastward_stress': -mixed.momentum_u[0],
            'surface_downward_northward_stress': -mixed.momentum_v[0],
            'boundary_layer_height': closure.height,
            **{name: xp.asarray(list_out[name]) for name in self._exposed_diagnostics},
        }
        if self._surface_fluxes == 'bulk':
            # The flux of the solve, copied: a view would share its memory with SENSIBLE_FLUX.
            for name, flux in zip(SURFACE_HEAT_FLUXES, (mixed.sensible[0], Lv * mixed.vapour[0])):
                diagnostics[name] = xp.array(flux)
        if self._report_air_response:
            response = air_response(p, p_int, column, closure.K_heat, constants.g, dt, self._diffusion, xp)
            warming, moistening = air_response_increments(response, sensible, latent, Cp, Lv)
            diagnostics.update({
                AIR_RESPONSE: response, AIR_TEMPERATURE_RESPONSE: warming, AIR_HUMIDITY_RESPONSE: moistening})
        return diagnostics, new_state

    def _surface_layer(self, field, column, xp):
        """``(surface, exchange, drag)``: the ``SurfaceLayer`` of the closure, and
        the conductances rho C_h |v| and rho C_m |v| (kg m^-2 s^-1) of the solve."""
        constants = self._constants
        T, q, u, v, p = (field(name)[0] for name in (
            'air_temperature', 'specific_humidity', 'eastward_wind', 'northward_wind', 'air_pressure'))
        ps, c_m, c_h = field('surface_air_pressure'), field(DRAG_MOMENTUM), field(DRAG_HEAT)
        _, wind, richardson = bulk_richardson_number(
            T, q, u, v, p, ps, field('surface_temperature'), field('surface_specific_humidity'),
            constants.Rd, constants.Cp, constants.g, constants.eps_v,
            ps,                     # any reference pressure: it cancels
            self._louis.gust, xp)
        friction = friction_scales(c_m, c_h, wind, constants.karman, xp)
        sensible, latent = surface_heat_fluxes(
            self._surface_fluxes, field, column.z[0], wind, constants, xp)
        virtual = constants.Rd * (1.0 + constants.eps_v * q) * T
        rho_ground = ps / virtual   # the Fortran's; the drag below has the lowest layer's, as Louis
        surface = SurfaceLayer(
            ustar=xp.sqrt(friction.stress), wind=wind, richardson=richardson,
            psim=friction.psim, psih=friction.psih,
            heat_flux=sensible / (rho_ground * constants.Cp),
            moisture_flux=latent / (rho_ground * constants.Lv),
            rho=rho_ground)
        rho = p / virtual
        return surface, bulk_conductance(rho, c_h, wind), bulk_conductance(rho, c_m, wind)

    def _closure(self, field, column, surface, dt, xp):
        constants = self._constants
        T, q, p = field('air_temperature'), field('specific_humidity'), field('air_pressure')
        # Relative to the column's own surface pressure, so that the scheme's limits in K
        # are K at the ground, on any planet.
        exner = xp.power(p / field('surface_air_pressure'), constants.Rd / constants.Cp)
        theta = T / exner
        cloud = None
        if self._cloud_buoyancy:
            cloud = Cloud(
                fraction=field(_CLOUD_FRACTION),
                lift=parcel_lift(theta[0], q[0], exner, p, constants.eps_v, constants.Lv, constants.Cp,
                                 self._saturation, xp),
                heating=field(LONGWAVE_HEATING) + field(SHORTWAVE_HEATING),
                T=T)
        return ysu_closure(
            T + constants.g * column.z / constants.Cp,      # what mix_column mixes as heat
            theta, theta * (1.0 + constants.eps_v * q), q, field('eastward_wind'), field('northward_wind'),
            column.z, column.z_interface, surface, column.K_h, column.K_m,
            layer_mass(field('air_pressure_on_interface_levels'), constants.g), column.rho, dt,
            constants.g, constants.eps_v, constants.karman, self._params,
            counter_gradient=self._counter_gradient, entrainment=self._entrainment,
            cloud=cloud, Rv=constants.Rv, latent_heat=constants.Lv, cp=constants.Cp, xp=xp)
