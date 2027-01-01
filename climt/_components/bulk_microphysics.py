"""Cloud water and rain in a column, for the condensible of the loaded planet."""
import copy
import functools
from typing import NamedTuple

from climt_fv import settle_column
from sympl import Stepper, get_constant

from .._core.cloud_physics import (
    CondensationConstants, RainConstants, RainParams, budget_constants, condensation_constants, condensing_mass,
    fall_speed_power, rain_constants, rain_rates, saturating_mass)
from .._core.condensibles import get_condensible_constants
from .._core.jax_support import array_namespace, is_jax_array

_JAX_PARAMETER_FIELDS = ("merging", "threshold")


class MicrophysicsConstants(NamedTuple):
    """All that a step reads beside the state, gathered when the component is built."""
    complete: CondensationConstants     # with the heat capacities of vapour and liquid: the rates of the rain
    budget: CondensationConstants       # with those of dry air: how much condenses, and the heat of a layer
    rain: RainConstants
    gravity: float


class BulkMicrophysics(Stepper):
    """
    Carries cloud water and rain, lets the rain fall and evaporate, and keeps the column's
    heat and water, for the condensible of the loaded planet.

    A layer of mass M = dp / g holds vapour, cloud and rain as mass fractions. In a step,

    1. vapour above saturation becomes cloud. In drier air cloud evaporates until the air is
       saturated or the cloud is gone.
    2. From the top layer down, cloud turns into rain, rain evaporates, and the rest falls on.
       What leaves a layer falls at the speed of the rain that is there at the end of the
       step (climt-fv's ``settle_column``), so the step may be longer than a drop takes
       through a layer.

    The heat that closes is that of climt's other column components, the sum of
    M (c_pd T + L_v q) with constant L_v: it does not change in a step. The water in the
    column changes by what reaches the ground. Both hold to round-off. The rain takes no heat
    or momentum with it, and the pressure stays as it is.

    A layer is all cloud or none, so this is for thin layers and small areas and not for the
    wide cells of a global model; ``SundqvistCondensation`` has a cloud fraction. There is no
    ice: saturation is over the liquid at any temperature. With steps of 10 minutes a shower
    of 10 mm/h for two hours on Earth puts 4 % more rain on the ground than with steps of
    20 s, and 3 % less evaporates on the way.

    No layer is above saturation at the end of a step, for the dry air it had at the start.
    Rain that came in counts as part of the layer's mass from then on, so the next step may
    condense a little more; in random columns that was up to 2e-5 kg/kg.

    Cloud and rain a little below 0, as transport may leave them, count as none and stay.

    To let a boundary layer or a dynamical core carry the cloud and the rain, register them
    with ``sympl.register_tracer`` before that component is built.

    Args:
        merging: rate at which cloud above the threshold turns into rain by itself, 1/s.
        threshold: cloud, kg per kg of air, below which it does not. Off Earth both are a guess.
        drops_per_length: number of drops per volume and diameter at size 0, 1/m^4; None
            scales Earth's (Marshall and Palmer 1948) by the capillary length of the condensible.
        output_cloud_fraction: whether to report ``cloud_area_fraction_in_atmosphere_layer``,
            1 where there is cloud and 0 elsewhere.

    Building one takes a second or two and needs scipy: the drops of all sizes are solved and
    fitted. It keeps the planet it was built on. It raises ``ConstantNotFoundError`` on a planet
    whose profile lacks a property of its air, such as the viscosity.
    """

    has_jax_kernel = True

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "cloud_liquid_water_mixing_ratio": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "mass_fraction_of_liquid_precipitation_in_air": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "air_pressure_on_interface_levels": {"dims": ["interface_levels", "*"], "units": "Pa"},
    }

    output_properties = {
        "air_temperature": {"units": "degK"},
        "specific_humidity": {"units": "kg/kg"},
        "cloud_liquid_water_mixing_ratio": {"units": "kg/kg"},
        "mass_fraction_of_liquid_precipitation_in_air": {"units": "kg/kg"},
    }

    diagnostic_properties = {
        "precipitation_amount": {"dims": ["*"], "units": "kg m^-2"},
        "stratiform_precipitation_rate": {"dims": ["*"], "units": "m s^-1"},
        "cloud_area_fraction_in_atmosphere_layer": {"dims": ["mid_levels", "*"], "units": "dimensionless"},
    }

    #: The planet's constants are not among the fields that ``with_jax_parameters`` takes.
    jax_constant_fields = ()

    def __init__(self, merging=RainParams().merging, threshold=RainParams().threshold,
                 drops_per_length=RainParams().drops_per_length, output_cloud_fraction=True, **kwargs):
        self._output_cloud_fraction = bool(output_cloud_fraction)
        if not self._output_cloud_fraction:
            self.diagnostic_properties = {name: value for name, value in self.diagnostic_properties.items()
                                          if name != "cloud_area_fraction_in_atmosphere_layer"}
        self._params = RainParams(float(merging), float(threshold),
                                  None if drops_per_length is None else float(drops_per_length))
        complete = condensation_constants()
        self._constants = MicrophysicsConstants(
            complete, budget_constants(complete), rain_constants(self._params),
            float(get_constant("gravitational_acceleration", "m/s^2")))
        self._liquid_density = float(get_condensible_constants().rho_l)
        super(BulkMicrophysics, self).__init__(**kwargs)

    def jax_parameters(self):
        """The numbers that ``with_jax_parameters`` replaces, by name."""
        return {name: getattr(self._params, name) for name in _JAX_PARAMETER_FIELDS}

    def with_jax_parameters(self, values):
        """A shallow copy with the named parameters replaced. The fit of the rain does not depend on them."""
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
        fields = [state[name] for name in self.input_properties]
        tunable = {name: getattr(self._params, name) for name in _JAX_PARAMETER_FIELDS}
        shape = fields[0].shape
        fields = [x.reshape(x.shape[0], -1) for x in fields]
        run = _compiled_step() if any(map(is_jax_array, (*fields, *tunable.values()))) else _step
        *new, fallen = run(*fields, dt, tunable, self._constants)

        new = dict(zip(self.output_properties, (x.reshape(shape) for x in new)))
        fallen = fallen.reshape(shape[1:])
        diagnostics = {"precipitation_amount": fallen,
                       "stratiform_precipitation_rate": fallen / (self._liquid_density * dt)}
        if self._output_cloud_fraction:
            diagnostics["cloud_area_fraction_in_atmosphere_layer"] = (
                new["cloud_liquid_water_mixing_ratio"] > 0) * 1.
        return diagnostics, new


@functools.lru_cache(maxsize=None)
def _compiled_step():
    """The jitted step. It is built on first use, so that importing this module does not load JAX."""
    import jax
    return jax.jit(_step, static_argnames="constants")


def _step(T, q, q_cloud, q_rain, p, p_int, dt, tunable, constants):
    """The four fields after ``dt`` seconds, and the rain that reached the ground, kg/m2. Everything else is in kg/m2
    of a layer too."""
    xp = array_namespace(T, q, q_cloud, q_rain, p, p_int, *tunable.values())
    c = constants.budget
    rain_numbers = constants.rain._replace(params=constants.rain.params._replace(**tunable))
    mass = (p_int[:-1] - p_int[1:]) / constants.gravity
    vapour, cloud, rain = mass * q, mass * q_cloud, mass * q_rain
    warming = c.latent_heat / (c.cp_dry * mass)

    condensed = condensing_mass(mass, vapour, cloud, rain, T, p, None, True, c)
    vapour, cloud, warm = vapour - condensed, cloud + condensed, T + warming * condensed

    dry = mass - vapour - cloud - rain
    density = p * (dry + vapour) / ((dry * c.r_dry + vapour * c.r_vap) * warm)
    depth = mass / density
    room = saturating_mass(mass, vapour, cloud, rain, warm, p, None, True, c)
    layers = dict(vapour=vapour, cloud=xp.maximum(cloud, 0.), T=warm, p=p, density=density, depth=depth, room=room)

    def exchange(layer, held, available):
        """Cloud that turns into rain less rain that evaporates. Neither can take more than there is, nor the
        evaporation more than the air has room for, however long the step."""
        depth = layer["depth"]
        turned, back, _ = rain_rates(layer["vapour"] / depth, layer["cloud"] / depth, held / depth, layer["T"],
                                     layer["p"], layer["density"], constants.complete, rain_numbers)
        formed = _at_most(layer["cloud"], dt * turned * depth, xp)
        evaporated = xp.minimum(_at_most(layer["room"], dt * back * depth, xp), available + formed)
        return formed - evaporated, (formed, evaporated)

    speed = fall_speed_power(density, rain_numbers)
    held, through, (formed, evaporated) = settle_column(rain, depth, dt, speed, exchange, layers)

    # Changes and not new values, so that air in which nothing happens stays bit for bit.
    moistening = evaporated - condensed
    # Where all cloud has evaporated its mass is exactly 0, but the sum of the fractions may be 1e-21.
    left = xp.maximum(q_cloud + (condensed - formed) / mass, xp.minimum(q_cloud, 0.))
    q_cloud = xp.where(cloud - formed != 0, left, 0.)
    return T - warming * moistening, q + moistening / mass, q_cloud, held / mass, through[0]


def _at_most(most, wanted, xp):
    """``wanted`` where it is small and never more than ``most``: most wanted / (most + wanted), 0 if both are."""
    both = most + wanted
    return most * wanted / xp.where(both > 0, both, 1.)
