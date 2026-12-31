"""Settings of SPPT, the stochastic perturbation of the physics tendencies.

The pattern and what it does to the tendencies are in ``climt._core.sppt_jax``,
which imports JAX; this module does not, so ``climt.SPPT`` can be imported
without it.
"""

from dataclasses import dataclass
from datetime import timedelta
import math

__all__ = ("SPPT",)


@dataclass(frozen=True)
class SPPT:
    """Stochastically perturbed physics tendencies, for ``climt.build_gcm(stochastic=...)``.

    One random pattern r(longitude, latitude, time) multiplies the summed physics
    tendencies of temperature, wind and humidity by ``1 + taper * r`` (Palmer et
    al. 2009, ECMWF Tech. Memo. 598, appendix 8.1). r has mean 0, a Gaussian
    correlation in space and an exponential one in time.

    This does not conserve water or energy. It changes how much vapour condenses
    but not the rain that reaches the ground, and what evaporation adds to the air
    but not the flux that leaves the surface; heat likewise. What it adds to each
    column in a step is in the state as
    ``tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation``
    (kg m^-2 s^-1) and
    ``tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation`` (W m^-2).

    Attributes
    ----------
    standard_deviation : float
        Of r at a grid point, before r is limited to three standard deviations
        and ``taper * r`` to 0.9.
    decorrelation_time : datetime.timedelta
        Time after which r's correlation with itself has fallen to 1/e.
    correlation_length_m : float
        Correlation length of r on the sphere, in m.
    seed : int
        Runs with the same seed and start get the same pattern.
    surface_taper : tuple of float
        Pressure over surface pressure at which the taper is 0, and above which
        (at lower pressure) it is 1. The layers next to the surface are left
        alone because their tendencies answer to the surface fluxes.
    stratosphere_taper : tuple of float
        The same near the model top: 0 at the first value and above it, 1 at the
        second and below it.
    """

    standard_deviation: float = 0.5
    decorrelation_time: timedelta = timedelta(hours=6)
    correlation_length_m: float = 500e3
    seed: int = 0
    surface_taper: tuple = (0.95, 0.85)
    stratosphere_taper: tuple = (0.05, 0.10)

    def __post_init__(self):
        if not (math.isfinite(self.standard_deviation) and self.standard_deviation >= 0):
            raise ValueError("SPPT standard_deviation must be finite and not negative, got "
                             "{!r}".format(self.standard_deviation))
        if not self.decorrelation_time > timedelta(0):
            raise ValueError("SPPT decorrelation_time must be positive, got {!r}".format(
                self.decorrelation_time))
        if not (math.isfinite(self.correlation_length_m) and self.correlation_length_m > 0):
            raise ValueError("SPPT correlation_length_m must be finite and positive, got "
                             "{!r}".format(self.correlation_length_m))
        if int(self.seed) != self.seed or self.seed < 0:
            raise ValueError("SPPT seed must be a non-negative integer, got {!r}".format(self.seed))
        zero, one = self.surface_taper
        if not zero > one:
            raise ValueError("SPPT surface_taper is (p/ps where it is 0, p/ps where it is 1), the "
                             "first the larger; got {!r}".format(self.surface_taper))
        zero, one = self.stratosphere_taper
        if not zero < one:
            raise ValueError("SPPT stratosphere_taper is (p/ps where it is 0, p/ps where it is 1), "
                             "the first the smaller; got {!r}".format(self.stratosphere_taper))
