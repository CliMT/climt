"""SPPT: its random pattern, on the dynamics' spherical harmonics, and what it does
to the physics tendencies.

Each coefficient of the pattern follows

    r_nm(t + dt) = phi r_nm(t) + std_n eta_nm,    phi = exp(-dt / decorrelation_time),

with eta complex Gaussian noise, E|eta|**2 = 2 for every n and m (Palmer et al. 2009,
ECMWF Tech. Memo. 598, appendix 8.1). The noise of a step depends on the key and on the model time
only, so a member's run does not depend on how it was cut into calls or on
which members ran beside it.

Ported from ``examples/stochastic_sppt/sppt.py`` of ``gfs_dynamical_core``, with
another amplitude: that one was fitted on one grid and summed over wavenumbers
that the truncation removes, so it drifted with resolution.
"""

import jax
import jax.numpy as jnp
from gfs_dynamical_core.jax.transforms import enforce_triangular_truncation, s2_inverse

__all__ = ("ENTHALPY_TENDENCY", "WATER_TENDENCY", "forcing_std", "initial_pattern",
           "next_pattern", "pattern_on_grid", "perturb_tendencies", "vertical_taper")

#: What SPPT adds to each column, on (lat, lon): vapour, kg m^-2 s^-1, and heat, W m^-2.
WATER_TENDENCY = (
    "tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation")
ENTHALPY_TENDENCY = "tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation"

_PERTURBED = ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity")

#: ``fold_in`` data of the initial pattern. The step that starts a second before 2000-01-01
#: has this number too (-1 as uint32), so the initial pattern folds in a 0 after it.
_INITIAL = 2 ** 32 - 1


def _decorrelation_seconds(config):
    seconds = config.decorrelation_time.total_seconds()
    return float(getattr(seconds, "value", seconds))


def _innovation(config, dt):
    """1 - phi**2, the share of the variance that each step renews."""
    return -jnp.expm1(-2.0 * dt / _decorrelation_seconds(config))


def forcing_std(config, trans_config, dt):
    """Standard deviation of the noise a step adds to each total wavenumber n, ``(L,)``.

    With ``shape_n = exp(-(length / radius)**2 n (n + 1) / 4)`` for n = 1 ... T, the
    truncation, and 0 elsewhere,

        std_n = sigma sqrt(1 - phi**2) sqrt(4 pi / sum_n 2 (2 n + 1) shape_n**2) shape_n

    makes the variance sigma**2 at every grid point of every grid: each of the 2n + 1
    coefficients of n has E|eta|**2 = 2 (see ``_noise``).
    """
    n = jnp.arange(trans_config.L)
    ratio = config.correlation_length_m / trans_config.radius
    shape = jnp.where((n >= 1) & (n <= trans_config.truncation),
                      jnp.exp(-ratio ** 2 * n * (n + 1) / 4.0), 0.0)
    norm = jnp.sqrt(4.0 * jnp.pi / jnp.sum(2 * (2 * n + 1) * shape ** 2))
    return config.standard_deviation * jnp.sqrt(_innovation(config, dt)) * norm * shape


def _noise(key, L):
    """Complex noise ``(L, 2L - 1)``, real and imaginary parts N(0, 1), but N(0, 2) for m = 0.

    ``enforce_triangular_truncation`` makes the field real, which drops the imaginary part of
    m = 0. With E|eta|**2 = 2 for every m all the same, the variance is that of a pattern without
    a preferred latitude; with half of it at m = 0 it would be too small near the poles.
    """
    parts = jax.random.normal(key, (2, L, 2 * L - 1), dtype=jnp.float64)
    return (parts[0] + 1j * parts[1]).at[:, L - 1].multiply(jnp.sqrt(2.0))


def _step_number(time_seconds):
    """The step's ``fold_in`` data: the model time in whole seconds.

    Two steps of 1 s or more never share it. The time over the step, rounded, would not do: on a
    clock half a step off whole steps, rounding to even or round-off gives neighbours one number.
    """
    seconds = jnp.floor(jnp.asarray(time_seconds) + 0.5)
    # Through int64: a negative float has no defined conversion to uint32.
    return seconds.astype(jnp.int64).astype(jnp.uint32)


def initial_pattern(config, key, trans_config, dt):
    """A pattern drawn from the process's stationary distribution, complex ``(L, 2L - 1)``."""
    L = trans_config.L
    std = forcing_std(config, trans_config, dt) / jnp.sqrt(_innovation(config, dt))
    noise = _noise(jax.random.fold_in(jax.random.fold_in(key, jnp.uint32(_INITIAL)), 0), L)
    return enforce_triangular_truncation(std[:, None] * noise, L, trans_config.truncation)


def next_pattern(pattern, config, key, time_seconds, trans_config, dt):
    """``pattern`` one step later; ``time_seconds`` is the model time at the step's start."""
    L = trans_config.L
    noise = _noise(jax.random.fold_in(key, _step_number(time_seconds)), L)
    phi = jnp.exp(-dt / _decorrelation_seconds(config))
    stepped = phi * pattern + forcing_std(config, trans_config, dt)[:, None] * noise
    return enforce_triangular_truncation(stepped, L, trans_config.truncation)


def pattern_on_grid(pattern, trans_config):
    """The pattern on the dynamics' grid, ``(lat, lon)``."""
    return s2_inverse(pattern, trans_config.L, trans_config.sampling).real


def _ramp(x, zero, one):
    """0 at ``zero`` and beyond, 1 at ``one`` and beyond, sin**2 between."""
    return jnp.sin(0.5 * jnp.pi * jnp.clip((x - zero) / (one - zero), 0.0, 1.0)) ** 2


def vertical_taper(config, p_over_ps):
    """The factor on the pattern at each level, from pressure over surface pressure."""
    p_over_ps = jnp.asarray(p_over_ps)
    return _ramp(p_over_ps, *config.surface_taper) * _ramp(p_over_ps, *config.stratosphere_taper)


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
