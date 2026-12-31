"""The random pattern of SPPT on the dynamics' spherical harmonics.

Each coefficient of the pattern follows

    r_nm(t + dt) = phi r_nm(t) + std_n eta_nm,    phi = exp(-dt / decorrelation_time),

with eta complex Gaussian noise (Palmer et al. 2009, ECMWF Tech. Memo. 598,
appendix 8.1). The noise of a step depends on the key and on the model time
only, so a member's run does not depend on how it was cut into calls or on
which members ran beside it.

Ported from ``examples/stochastic_sppt/sppt.py`` of ``gfs_dynamical_core``, with
another amplitude: that one was fitted on one grid and summed over wavenumbers
that the truncation removes, so it drifted with resolution.
"""

import jax
import jax.numpy as jnp
from gfs_dynamical_core.jax.transforms import enforce_triangular_truncation, s2_inverse

__all__ = ("forcing_std", "initial_pattern", "next_pattern", "pattern_on_grid", "vertical_taper")

#: ``fold_in`` data of the initial pattern. The step that ends at 2000-01-01 has
#: this number too (-1 as uint32), so the initial pattern folds in a 0 after it.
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

        std_n = sigma sqrt(1 - phi**2) sqrt(4 pi / sum_n (4 n + 1) shape_n**2) shape_n

    makes the variance on the grid sigma**2 on every grid. The weight is 4n + 1 and
    not 2n + 1 because ``enforce_triangular_truncation`` makes the field real: it
    keeps E|eta|**2 = 2 for each of the 2n coefficients with m != 0 and leaves 1 for
    m = 0.
    """
    n = jnp.arange(trans_config.L)
    ratio = config.correlation_length_m / trans_config.radius
    shape = jnp.where((n >= 1) & (n <= trans_config.truncation),
                      jnp.exp(-ratio ** 2 * n * (n + 1) / 4.0), 0.0)
    norm = jnp.sqrt(4.0 * jnp.pi / jnp.sum((4 * n + 1) * shape ** 2))
    return config.standard_deviation * jnp.sqrt(_innovation(config, dt)) * norm * shape


def _noise(key, L):
    """Complex noise ``(L, 2L - 1)``, real and imaginary parts N(0, 1)."""
    parts = jax.random.normal(key, (2, L, 2 * L - 1), dtype=jnp.float64)
    return parts[0] + 1j * parts[1]


def initial_pattern(config, key, trans_config, dt):
    """A pattern drawn from the process's stationary distribution, complex ``(L, 2L - 1)``."""
    L = trans_config.L
    std = forcing_std(config, trans_config, dt) / jnp.sqrt(_innovation(config, dt))
    noise = _noise(jax.random.fold_in(jax.random.fold_in(key, jnp.uint32(_INITIAL)), 0), L)
    return enforce_triangular_truncation(std[:, None] * noise, L, trans_config.truncation)


def next_pattern(pattern, config, key, time_seconds, trans_config, dt):
    """``pattern`` one step later; ``time_seconds`` is the model time at the step's start."""
    L = trans_config.L
    # Through int64: a negative float has no defined conversion to uint32.
    step = jnp.round(jnp.asarray(time_seconds) / dt).astype(jnp.int64).astype(jnp.uint32)
    noise = _noise(jax.random.fold_in(key, step), L)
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
