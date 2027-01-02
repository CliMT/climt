"""ECMWF's cloud scheme as a climt component: cloud liquid, cloud ice, rain, snow and a cloud cover, for Earth."""
import copy
import functools
import warnings

import numpy as np
from sympl import Stepper, get_constant, get_tracer_names

from ..._core.atmospheric_properties import get_active_condensible
from ..._core.condensibles import require_liquid_condensible
from ..._core.jax_support import array_namespace, is_jax_array
from .kernel import tiedtke_forbes, excess_vapour, tidy
from .params import TiedtkeForbesParams, tiedtke_forbes_constants

_ECMWF = TiedtkeForbesParams()
_JAX_PARAMETER_FIELDS = (
    "critical_humidity", "erosion_rate", "snow_threshold", "rain_threshold_land", "rain_threshold_sea", "droplets_land",
    "droplets_sea", "ice_fall_speed", "snow_fall_speed", "rain_fall_speed", "least_condensate")


class TiedtkeForbesClouds(Stepper):
    """
    Clouds with ice, rain and snow: a port of CLOUDSC, the cloud scheme of ECMWF's forecast model. For Earth only: many of its
    numbers are fits for water in Earth's air.

    Each layer holds vapour, cloud liquid, cloud ice, rain and snow, and a cover, the share of the layer with cloud. In a step

    1. vapour above saturation condenses. ECMWF's dynamics does this before the cloud scheme, here the component does;
       otherwise the scheme would condense the same vapour again from the cooling rate.
    2. From the top layer down, every process moves water from one species to another: cloud forms and evaporates as lifting
       and radiation change the saturation humidity, dry air erodes it, ice grows at the cost of liquid, cloud turns into rain
       and snow, snow collects liquid, ice and snow melt, rain freezes, rain and snow evaporate.
    3. All species are solved for together, and what falls out of a layer goes to the next.

    Of ECMWF's code the branches that its options leave open are here, nine tenths of its statements. With ECMWF's constants
    the kernel gives ECMWF's numbers to round-off. This component uses climt's constants and saturation curves (Huang 2018).

    **Budgets.** The water of a column changes by what lands. Its heat, the sum over mass of c_pd T + L_v q - L_f (ice + snow),
    changes by L_f times the snow that lands: the air has received that heat already, and the surface has to give it back.
    Only ``ThicknessDistributionSeaIce(frozen_snowfall=True)`` does; beside this component it refuses to run without that
    keyword. Over other surfaces the model gains 3.9 W/m2 for each mm of water per day that falls as snow.

    **What the state must hold.** Each change of temperature and humidity by radiation and dynamics exactly once, before or
    after this component. ``lagrangian_tendency_of_air_pressure`` and the two radiative tendencies only tell the scheme how
    fast saturation changes. ``climt.LagrangianPressureTendency`` computes the first from the winds, and the radiation
    components report the others. A run without them gives no error: the default state holds 0, and a column that is lifted
    and cooled then has a third less ice.

    **Land and sea.** Cells with ``area_type == "land"`` get ``rain_threshold_land`` and ``droplets_land``. All others get
    the values for sea, ice sheets (``land_ice``) and sea ice too, as in ``SundqvistCondensation(use_land_u00=True)``. Rain
    forms more easily with them: 200 random columns gave 4 % more precipitation in 10 minutes than with those for land.

    **Cover.** Cloud in a layer without cover becomes vapour at the start of the step, with its heat. That is what happens to
    ice that falls into clear air, to cloud that transport carries there without its cover, and to what
    ``EmanuelConvection(detrain_condensate=True)`` adds: that option gains nothing here. Register the cover as a tracer beside
    the four species, with ``sympl.register_tracer``, before the component that transports them is built; this component warns
    if cloud liquid or ice is a tracer and the cover is not. A cover outside 0 to 1 counts as the nearest. Water slightly
    below 0 becomes vapour.

    **Convection** hands nothing to this scheme yet, so there are no anvil clouds.

    **Steps.** Steps below 300 s delay the first cloud by hours, because new cloud below ``least_condensate`` is dropped and
    new cloud grows as the square of the step. Set ``least_condensate=1e-13`` there.

    Args:
        critical_humidity: relative humidity of clear air at which cloud starts to form; it rises to 1 near the ground.
        erosion_rate: rate at which turbulence mixes clouds with dry air, 1/s.
        snow_threshold: ice, kg/kg in the cloud, around which it turns into snow.
        rain_threshold_land, rain_threshold_sea: liquid, kg/kg in the cloud, above which it turns into rain.
        droplets_land, droplets_sea: droplets per cm3; more of them make less rain.
        ice_fall_speed, snow_fall_speed, rain_fall_speed: m/s.
        least_condensate: kg/kg, below which condensate counts as none.

    The defaults are ECMWF's. It keeps the planet it was built on, and raises ``ValueError`` if that planet's condensible is
    not water, or if its surface pressure is so low that ice does not melt.
    """

    has_jax_kernel = True

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "cloud_liquid_water_mixing_ratio": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "cloud_ice_mixing_ratio": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "mass_fraction_of_liquid_precipitation_in_air": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "mass_fraction_of_snow_in_air": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "cloud_area_fraction_in_atmosphere_layer": {"dims": ["mid_levels", "*"], "units": "dimensionless"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "air_pressure_on_interface_levels": {"dims": ["interface_levels", "*"], "units": "Pa"},
        "lagrangian_tendency_of_air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa s^-1"},
        "air_temperature_tendency_from_longwave": {"dims": ["mid_levels", "*"], "units": "degK s^-1"},
        "air_temperature_tendency_from_shortwave": {"dims": ["mid_levels", "*"], "units": "degK s^-1"},
        "area_type": {"dims": ["*"], "units": "dimensionless"},
    }

    output_properties = {
        "air_temperature": {"units": "degK"},
        "specific_humidity": {"units": "kg/kg"},
        "cloud_liquid_water_mixing_ratio": {"units": "kg/kg"},
        "cloud_ice_mixing_ratio": {"units": "kg/kg"},
        "mass_fraction_of_liquid_precipitation_in_air": {"units": "kg/kg"},
        "mass_fraction_of_snow_in_air": {"units": "kg/kg"},
        "cloud_area_fraction_in_atmosphere_layer": {"units": "dimensionless"},
    }

    diagnostic_properties = {
        "precipitation_amount": {"dims": ["*"], "units": "kg m^-2"},
        "snowfall_amount": {"dims": ["*"], "units": "kg m^-2"},
        "stratiform_precipitation_rate": {"dims": ["*"], "units": "m s^-1"},
    }

    #: The planet's constants are not among the fields that ``with_jax_parameters`` takes.
    jax_constant_fields = ()

    def __init__(self, critical_humidity=_ECMWF.critical_humidity, erosion_rate=_ECMWF.erosion_rate,
                 snow_threshold=_ECMWF.snow_threshold, rain_threshold_land=_ECMWF.rain_threshold_land,
                 rain_threshold_sea=_ECMWF.rain_threshold_sea, droplets_land=_ECMWF.droplets_land,
                 droplets_sea=_ECMWF.droplets_sea, ice_fall_speed=_ECMWF.ice_fall_speed,
                 snow_fall_speed=_ECMWF.snow_fall_speed, rain_fall_speed=_ECMWF.rain_fall_speed,
                 least_condensate=_ECMWF.least_condensate, **kwargs):
        if get_active_condensible() != "water":
            raise ValueError("TiedtkeForbesClouds is for water on Earth; the active condensible is {!r}. climt.BulkMicrophysics follows "
                             "the active condensible.".format(get_active_condensible()))
        require_liquid_condensible("TiedtkeForbesClouds")
        _warn_if_cloud_travels_without_cover()
        given = locals()
        self._params = TiedtkeForbesParams(**{name: float(given[name]) for name in _JAX_PARAMETER_FIELDS})
        self._constants = tiedtke_forbes_constants()
        self._liquid_density = float(get_constant("density_of_liquid_phase", "kg/m^3"))
        super(TiedtkeForbesClouds, self).__init__(**kwargs)

    def jax_parameters(self):
        """The numbers that ``with_jax_parameters`` replaces, by name."""
        return {name: getattr(self._params, name) for name in _JAX_PARAMETER_FIELDS}

    def with_jax_parameters(self, values):
        """A shallow copy with the named parameters replaced."""
        for name in values:
            if name not in _JAX_PARAMETER_FIELDS:
                raise ValueError("{} does not declare {!r} as a JAX parameter; declared: {}".format(
                    type(self).__name__, name, ", ".join(_JAX_PARAMETER_FIELDS)))
        new = copy.copy(self)
        new._params = self._params._replace(**values)
        return new

    def array_call(self, state, timestep):
        # float() strips any unit wrapper from UnytTimeDelta.total_seconds().
        dt = float(timestep.total_seconds())
        land = np.asarray(state["area_type"]).astype(str).ravel() == "land"         # a string array, also beside JAX
        fields = [state[name] for name in self.input_properties if name != "area_type"]
        shape = fields[0].shape
        fields = [x.reshape(x.shape[0], -1) for x in fields]
        tunable = self.jax_parameters()
        run = _compiled_step() if any(map(is_jax_array, (*fields, *tunable.values()))) else _step
        *new, rain, snow = run(*fields, land, dt, tunable, self._constants, _ECMWF)

        rain, snow = rain.reshape(shape[1:]), snow.reshape(shape[1:])
        diagnostics = {"precipitation_amount": rain + snow, "snowfall_amount": snow,
                       "stratiform_precipitation_rate": (rain + snow) / (self._liquid_density * dt)}
        return diagnostics, dict(zip(self.output_properties, (x.reshape(shape) for x in new)))


def _warn_if_cloud_travels_without_cover():
    tracers = get_tracer_names()
    cover = "cloud_area_fraction_in_atmosphere_layer"
    cloud = [name for name in ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio") if name in tracers]
    if cloud and cover not in tracers:
        warnings.warn("{} {} registered as tracer and {} is not. Cloud that arrives in a layer without cover becomes vapour. "
                      "Call sympl.register_tracer({!r}, 'dimensionless') before the components that move tracers are "
                      "built.".format(" and ".join(cloud), "are" if len(cloud) > 1 else "is", cover, cover), stacklevel=3)


@functools.lru_cache(maxsize=None)
def _compiled_step():
    """The jitted step. It is built on first use, so that importing this module does not load JAX."""
    import jax
    return jax.jit(_step, static_argnames=("constants", "params"))


def _step(T, q, liquid, ice, rain, snow, cover, p, p_int, omega, longwave, shortwave, land, dt, tunable, constants, params):
    """The seven fields after ``dt`` seconds, and the rain and the snow that reached the ground, kg/m2."""
    xp = array_namespace(T, q, liquid, ice, rain, snow, cover, p, p_int, omega, longwave, shortwave, *tunable.values())
    params = params._replace(**tunable)
    state = tidy(T, q, liquid, ice, rain, snow, cover, p, constants, params)
    # Liquid and ice that only together reach the limit are gone now, but tidy has kept their cover, as ECMWF's code does.
    state = state._replace(cover=xp.where(state.liquid + state.ice > 0, state.cover, 0.))

    # The vapour in excess condenses first, so that the scheme does not do it a second time from the cooling rate. Left to the
    # scheme where its heat would carry the layer over the temperature below which liquid freezes at once.
    excess = excess_vapour(state.T, state.q, state.cover, p, constants, params)
    instant = constants.melting - params.instant_freezing_depth
    frozen = state.T <= instant
    heat = xp.where(frozen, constants.latent_vapour + constants.latent_fusion, constants.latent_vapour) / constants.cp_dry
    excess = xp.where(frozen & (state.T + heat * excess > instant), 0., excess)
    state = state._replace(T=state.T + heat * excess, q=state.q - excess)

    new = tiedtke_forbes(**state._asdict(), p=p, p_int=p_int, omega=omega, heating=longwave + shortwave, land=land, dt=dt,
                         constants=constants, params=params, clipped=excess)
    cover = xp.where(new.liquid + new.ice > 0, new.cover, 0.)
    return (state.T + new.temperature_change, state.q + new.vapour_change, new.liquid, new.ice, new.rain, new.snow, cover,
            dt * new.rain_flux[0], dt * new.snow_flux[0])
