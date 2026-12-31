"""``VorticityNoise``: a random streamfunction and the wind tendency it gives.

The streamfunction psi is a pattern of ``climt._core.random_pattern_jax``. Its wind
tendency f = k x grad(psi) has the vorticity laplacian(psi) and no divergence. It goes to the
dynamics with the physics' wind tendencies, on the grid, so any dynamical core can take it.
"""

import jax
import jax.numpy as jnp
from gfs_dynamical_core.jax.transforms import s2_inverse

from . import random_pattern_jax as random_pattern

__all__ = ("KINETIC_ENERGY_TENDENCY", "add_wind_tendency", "forcing_std",
           "initial_streamfunction", "next_streamfunction", "random_key", "wind_tendency")

#: What the noise adds to each column, on (lat, lon), W m^-2.
KINETIC_ENERGY_TENDENCY = (
    "tendency_of_atmosphere_kinetic_energy_content_due_to_stochastic_perturbation")


def random_key(seed):
    """The key of this noise for ``seed``, not SPPT's, so that equal seeds share no numbers.

    SPPT's keys are ``PRNGKey(seed)`` with a step's number folded in, or ``INITIAL`` and then 0
    for its initial pattern. This one has ``INITIAL`` and then 1.
    """
    key = jax.random.fold_in(jax.random.PRNGKey(seed), jnp.uint32(random_pattern.INITIAL))
    return jax.random.fold_in(key, 1)


def forcing_std(config, trans_config, dt):
    """Standard deviation of what a step adds to the streamfunction at each n, ``(L,)``.

    The coefficients' stationary standard deviation is

        s sqrt(4 pi / sum_n 2 (2 n + 1) n (n + 1) / radius**2 shape_n**2) shape_n,
        s = sqrt(energy_input_rate / decorrelation_time),

    and a step's is sqrt(1 - phi**2) of it. |grad psi|**2 averages to
    sum_nm n (n + 1) / radius**2 |psi_nm|**2 / (4 pi) over the sphere, so s is the rms of the
    wind tendency at every grid point of every grid.
    """
    n = jnp.arange(trans_config.L)
    shape = random_pattern.shape(config, trans_config)
    gradient = n * (n + 1) / trans_config.radius ** 2
    norm = jnp.sqrt(4.0 * jnp.pi / jnp.sum(2 * (2 * n + 1) * gradient * shape ** 2))
    rms = jnp.sqrt(config.energy_input_rate / random_pattern.decorrelation_seconds(config))
    return rms * jnp.sqrt(random_pattern.innovation(config, dt)) * norm * shape


def initial_streamfunction(config, key, trans_config, dt):
    """From the stationary distribution, m^2 s^-2, complex ``(L, 2L - 1)``."""
    return random_pattern.initial(forcing_std(config, trans_config, dt), config, key,
                                  trans_config, dt)


def next_streamfunction(streamfunction, config, key, time_seconds, trans_config, dt):
    """One step later; ``time_seconds`` is the model time at the step's start."""
    return random_pattern.advance(streamfunction, forcing_std(config, trans_config, dt), config,
                                  key, time_seconds, trans_config, dt)


def wind_tendency(streamfunction, trans_config):
    """``(eastward, northward)`` in m s^-2 on the dynamics' grid, ``(lat, lon)``.

    As the dynamics make their wind (``spectral_to_grid``) from the vorticity
    -n (n + 1) psi / radius**2 and no divergence.
    """
    L = trans_config.L
    n = jnp.arange(L)
    spin1 = s2_inverse(-1j * jnp.sqrt(n * (n + 1))[:, None] / trans_config.radius * streamfunction,
                       L, trans_config.sampling, spin=1)
    return spin1.imag, -spin1.real


def add_wind_tendency(tendencies, config, streamfunction, taper, trans_config, *, eastward_wind,
                      northward_wind, layer_pressure_thickness, dt, gravity):
    """Add the noise, times ``taper``, to the wind tendencies.

    Args:
        tendencies (dict): per second, on (mid_levels, lat, lon). One without wind gets it.
        config (VorticityNoise): the settings.
        streamfunction (array): the coefficients.
        taper (array): on (mid_levels,).
        trans_config: the dynamics' transforms.
        eastward_wind, northward_wind (array): at the start of the step, m s^-1.
        layer_pressure_thickness (array): of each layer, Pa.
        dt, gravity (float): s and m s^-2.

    Returns:
        tuple: the tendencies, and ``{KINETIC_ENERGY_TENDENCY}``: the column integral of
        u . f + f**2 dt / 2, what adding f dt to the wind u does to its kinetic energy.

    With a rate of 0 the tendencies are returned untouched, so that the run keeps its bits.
    """
    if config.energy_input_rate == 0:
        return tendencies, {
            KINETIC_ENERGY_TENDENCY: jnp.zeros(eastward_wind.shape[1:], dtype=jnp.float64)}
    noisy, energy = dict(tendencies), 0.0
    for name, wind, noise in zip(("eastward_wind", "northward_wind"),
                                 (eastward_wind, northward_wind),
                                 wind_tendency(streamfunction, trans_config)):
        noise = taper[:, None, None] * noise
        noisy[name] = tendencies[name] + noise if name in tendencies else noise
        energy = energy + (wind + 0.5 * dt * noise) * noise
    return noisy, {
        KINETIC_ENERGY_TENDENCY: jnp.sum(energy * layer_pressure_thickness, axis=0) / gravity}
