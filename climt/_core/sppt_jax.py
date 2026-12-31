"""SPPT: its random pattern, on the dynamics' spherical harmonics, and what it does
to the physics tendencies.

The pattern's evolution in time and its random numbers are those of
``climt._core.random_pattern_jax``. Ported from ``examples/stochastic_sppt/sppt.py`` of
``gfs_dynamical_core``, with another amplitude: that one was fitted on one grid and
summed over wavenumbers that the truncation removes, so it drifted with resolution.
"""

import jax
import jax.numpy as jnp
from gfs_dynamical_core.jax.transforms import s2_inverse

from . import random_pattern_jax as random_pattern
from .random_pattern_jax import vertical_taper

__all__ = ("ENTHALPY_TENDENCY", "WATER_TENDENCY", "forcing_std", "initial_pattern",
           "next_pattern", "pattern_on_grid", "perturb_tendencies", "random_key",
           "vertical_taper")

#: What SPPT adds to each column, on (lat, lon): vapour, kg m^-2 s^-1, and heat, W m^-2.
WATER_TENDENCY = (
    "tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation")
ENTHALPY_TENDENCY = "tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation"

_PERTURBED = ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity")


def random_key(seed):
    """The key of SPPT's noise for ``seed``."""
    return jax.random.PRNGKey(seed)


def forcing_std(config, trans_config, dt):
    """Standard deviation of the noise a step adds to each total wavenumber n, ``(L,)``.

    With ``shape_n = exp(-(length / radius)**2 n (n + 1) / 4)`` for n = 1 ... T, the
    truncation, and 0 elsewhere,

        std_n = sigma sqrt(1 - phi**2) sqrt(4 pi / sum_n 2 (2 n + 1) shape_n**2) shape_n

    makes the variance sigma**2 at every grid point of every grid: each of the 2n + 1
    coefficients of n has E|eta|**2 = 2 (see ``random_pattern_jax``).
    """
    n = jnp.arange(trans_config.L)
    shape = random_pattern.shape(config, trans_config)
    norm = jnp.sqrt(4.0 * jnp.pi / jnp.sum(2 * (2 * n + 1) * shape ** 2))
    return (config.standard_deviation * jnp.sqrt(random_pattern.innovation(config, dt))
            * norm * shape)


def initial_pattern(config, key, trans_config, dt):
    """A pattern drawn from the process's stationary distribution, complex ``(L, 2L - 1)``."""
    return random_pattern.initial(forcing_std(config, trans_config, dt), config, key,
                                  trans_config, dt)


def next_pattern(pattern, config, key, time_seconds, trans_config, dt):
    """``pattern`` one step later; ``time_seconds`` is the model time at the step's start."""
    return random_pattern.advance(pattern, forcing_std(config, trans_config, dt), config, key,
                                  time_seconds, trans_config, dt)


def pattern_on_grid(pattern, trans_config):
    """The pattern on the dynamics' grid, ``(lat, lon)``."""
    return s2_inverse(pattern, trans_config.L, trans_config.sampling).real


def perturb_tendencies(tendencies, config, pattern, taper, *, specific_humidity,
                       layer_pressure_thickness, dt, gravity, heat_capacity):
    """Multiply the summed physics tendencies by 1 + taper * pattern.

    Args:
        tendencies (dict): per second, on (mid_levels, lat, lon). Temperature, wind and
            specific humidity are perturbed; the rest is returned as it came.
        config (SPPT): the settings.
        pattern (array): on (lat, lon).
        taper (array): on (mid_levels,).
        specific_humidity (array): at the start of the step, kg/kg.
        layer_pressure_thickness (array): of each layer, Pa.
        dt (float): the step, s.
        gravity, heat_capacity (float): m s^-2, and of dry air at constant pressure, J/kg/K.

    Returns:
        tuple: the tendencies, and ``{WATER_TENDENCY, ENTHALPY_TENDENCY}``: the column
        integrals of what was added to humidity and, times ``heat_capacity``, to temperature.

    The pattern is limited to three standard deviations and ``taper * pattern`` to 0.9, so
    no tendency changes sign. Drying is limited so that SPPT never takes the air below zero
    humidity, unless the physics did so by itself.

    With a standard deviation of 0 the tendencies are returned untouched. A factor of 1 would
    not do: the multiplication changes how XLA fuses the operations around it, and with that
    the last bit of the run.
    """
    if config.standard_deviation == 0:
        nothing = jnp.zeros(jnp.shape(pattern), dtype=jnp.float64)
        return tendencies, {WATER_TENDENCY: nothing, ENTHALPY_TENDENCY: nothing}
    bound = 3.0 * config.standard_deviation
    factor = 1.0 + jnp.clip(
        taper[:, None, None] * jnp.clip(pattern, -bound, bound), -0.9, 0.9)
    perturbed = dict(tendencies)
    for name in _PERTURBED:
        if name in tendencies:
            perturbed[name] = factor * tendencies[name]
    if "specific_humidity" in tendencies:
        dq = tendencies["specific_humidity"]
        perturbed["specific_humidity"] = jnp.maximum(
            perturbed["specific_humidity"], jnp.minimum(dq, -specific_humidity / dt))

    def column_integral(name):
        if name not in tendencies:
            return jnp.zeros(jnp.shape(pattern), dtype=jnp.float64)
        added = perturbed[name] - tendencies[name]
        return jnp.sum(added * layer_pressure_thickness, axis=0) / gravity

    return perturbed, {
        WATER_TENDENCY: column_integral("specific_humidity"),
        ENTHALPY_TENDENCY: heat_capacity * column_integral("air_temperature"),
    }
