"""What the settings of climt's random patterns (``SPPT``, ``VorticityNoise``) share.

The patterns themselves are in ``climt._core.random_pattern_jax``. This module does
not import JAX.
"""

from datetime import timedelta
import math

__all__ = ("check_pattern_settings",)


def check_pattern_settings(settings):
    """``ValueError``, with the class's name, for a setting that makes no pattern."""
    def refuse(text, value):
        raise ValueError("{} {}, got {!r}".format(type(settings).__name__, text, value))

    if not settings.decorrelation_time > timedelta(0):
        refuse("decorrelation_time must be positive", settings.decorrelation_time)
    length = settings.correlation_length_m
    if not (math.isfinite(length) and length > 0):
        refuse("correlation_length_m must be finite and positive", length)
    if int(settings.seed) != settings.seed or settings.seed < 0:
        refuse("seed must be a non-negative integer", settings.seed)
    zero, one = settings.surface_taper
    if not zero > one:
        refuse("surface_taper is (p/ps where it is 0, p/ps where it is 1), the first the "
               "larger", settings.surface_taper)
    zero, one = settings.stratosphere_taper
    if not zero < one:
        refuse("stratosphere_taper is (p/ps where it is 0, p/ps where it is 1), the first the "
               "smaller", settings.stratosphere_taper)
