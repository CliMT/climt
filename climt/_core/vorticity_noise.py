"""Settings of ``VorticityNoise``, a random rotational wind tendency.

The noise itself is in ``climt._core.vorticity_noise_jax``, which imports JAX; this
module does not.
"""

from dataclasses import dataclass
from datetime import timedelta
import math

from .random_pattern import check_pattern_settings

__all__ = ("VorticityNoise",)


@dataclass(frozen=True)
class VorticityNoise:
    """A random wind tendency without divergence, for ``climt.build_gcm(stochastic=...)``.

    It is the rotational wind of a random streamfunction with a Gaussian
    correlation in space and an exponential one in time, the same at every level
    times a taper, and is added to the physics' wind tendencies. It is stochastic
    backscatter (Palmer et al. 2009, ECMWF Tech. Memo. 598) with a constant
    amplitude: it does not follow the dissipation of the flow. Unlike ``SPPT`` it
    acts also where the physics tendencies are small.

    A tendency f that stays correlated for ``decorrelation_time`` feeds a freely
    moving wind at <f**2> decorrelation_time. So the rms of f at a grid point is
    sqrt(energy_input_rate / decorrelation_time), 2.2e-5 m s^-2 (1.9 m/s per day) by
    default.

    This does not conserve energy: it adds kinetic energy and takes no heat for it.
    What it adds to each column in a step is in the state as
    ``tendency_of_atmosphere_kinetic_energy_content_due_to_stochastic_perturbation``
    (W m^-2). With the taper the default rate is nominally 0.08 W m^-2 over a whole
    column, a few per cent of what the atmosphere dissipates; an aquaplanet gained 0.05
    to 0.08 in its first days with the noise. It is a first guess, to be tuned.

    Attributes
    ----------
    energy_input_rate : float
        Kinetic energy given to a freely moving wind, m^2 s^-3, where the taper is 1.
    decorrelation_time : datetime.timedelta
        Time after which the noise's correlation with itself has fallen to 1/e.
    correlation_length_m : float
        Correlation length of the streamfunction on the sphere, in m.
    seed : int
        Runs with the same seed and start get the same noise. ``SPPT`` with the same
        seed has other random numbers.
    surface_taper, stratosphere_taper : tuple of float
        As in ``SPPT``: pressure over surface pressure where the taper is 0, and
        where it reaches 1.
    """

    energy_input_rate: float = 1e-5
    decorrelation_time: timedelta = timedelta(hours=6)
    correlation_length_m: float = 500e3
    seed: int = 0
    surface_taper: tuple = (0.95, 0.85)
    stratosphere_taper: tuple = (0.05, 0.10)

    def __post_init__(self):
        if not (math.isfinite(self.energy_input_rate) and self.energy_input_rate >= 0):
            raise ValueError("VorticityNoise energy_input_rate must be finite and not negative, "
                             "got {!r}".format(self.energy_input_rate))
        check_pattern_settings(self)
