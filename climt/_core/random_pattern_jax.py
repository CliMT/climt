"""Random patterns on the dynamics' spherical harmonics, for ``SPPT`` and ``VorticityNoise``.

Each coefficient of a pattern follows

    r_nm(t + dt) = phi r_nm(t) + std_n eta_nm,    phi = exp(-dt / decorrelation_time),

with eta complex Gaussian noise, E|eta|**2 = 2 for every n and m (Palmer et al. 2009,
ECMWF Tech. Memo. 598, appendix 8.1). The noise of a step depends on the key and on the
model time only, so a member's run does not depend on how it was cut into calls or on
which members ran beside it.
"""

import jax
import jax.numpy as jnp
from gfs_dynamical_core.jax.transforms import enforce_triangular_truncation

__all__ = ("advance", "decorrelation_seconds", "initial", "innovation", "shape",
           "vertical_taper")

#: ``fold_in`` data of the initial pattern. The step that starts a second before 2000-01-01
#: has this number too (-1 as uint32), so the initial pattern folds in a 0 after it.
INITIAL = 2 ** 32 - 1


def decorrelation_seconds(config):
    seconds = config.decorrelation_time.total_seconds()
    return float(getattr(seconds, "value", seconds))


def innovation(config, dt):
    """1 - phi**2, the share of the variance that each step renews."""
    return -jnp.expm1(-2.0 * dt / decorrelation_seconds(config))


def shape(config, trans_config):
    """exp(-(length / radius)**2 n (n + 1) / 4) for n = 1 ... truncation, else 0; ``(L,)``."""
    n = jnp.arange(trans_config.L)
    ratio = config.correlation_length_m / trans_config.radius
    return jnp.where((n >= 1) & (n <= trans_config.truncation),
                     jnp.exp(-ratio ** 2 * n * (n + 1) / 4.0), 0.0)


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


def initial(step_std, config, key, trans_config, dt):
    """A pattern from the stationary distribution of the process whose steps add noise of
    standard deviation ``step_std`` (one per n); complex ``(L, 2L - 1)``."""
    L = trans_config.L
    std = step_std / jnp.sqrt(innovation(config, dt))
    noise = _noise(jax.random.fold_in(jax.random.fold_in(key, jnp.uint32(INITIAL)), 0), L)
    return enforce_triangular_truncation(std[:, None] * noise, L, trans_config.truncation)


def advance(pattern, step_std, config, key, time_seconds, trans_config, dt):
    """``pattern`` one step later; ``time_seconds`` is the model time at the step's start."""
    L = trans_config.L
    noise = _noise(jax.random.fold_in(key, _step_number(time_seconds)), L)
    phi = jnp.exp(-dt / decorrelation_seconds(config))
    stepped = phi * pattern + step_std[:, None] * noise
    return enforce_triangular_truncation(stepped, L, trans_config.truncation)


def _ramp(x, zero, one):
    """0 at ``zero`` and beyond, 1 at ``one`` and beyond, sin**2 between."""
    return jnp.sin(0.5 * jnp.pi * jnp.clip((x - zero) / (one - zero), 0.0, 1.0)) ** 2


def vertical_taper(config, p_over_ps):
    """The factor on the pattern at each level, from pressure over surface pressure."""
    p_over_ps = jnp.asarray(p_over_ps)
    return _ramp(p_over_ps, *config.surface_taper) * _ramp(p_over_ps, *config.stratosphere_taper)
