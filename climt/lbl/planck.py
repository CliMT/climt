"""The Planck function per wavenumber, and its inverse.

Wavenumbers in cm-1, radiances in W m-2 sr-1 per cm-1, temperatures in K.
"""
import numpy as np
from sympl import get_constant


def _coefficients():
    """2 h c^2 per (cm-1)^4 and h c / k_B in cm K."""
    h = get_constant("planck_constant", "J s")
    c = get_constant("speed_of_light", "m/s")
    k = get_constant("boltzmann_constant", "J/degK")
    return 2.0 * h * c**2 * 1e8, h * c / k * 100.0


def planck(nu, T):
    """Black-body radiance at wavenumber ``nu`` and temperature ``T``, broadcast
    against each other. A black surface emits pi times this into a hemisphere."""
    c1, c2 = _coefficients()
    nu = np.asarray(nu, dtype=float)
    x = c2 * nu / np.asarray(T, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        radiance = c1 * nu**3 / np.expm1(x)
    return np.where(x > 0.0, radiance, 0.0)[()]


def brightness_temperature(nu, radiance):
    """Temperature of the black body with this ``radiance`` at ``nu`` (inverse of
    ``planck``); 0 K where there is no radiance."""
    c1, c2 = _coefficients()
    nu = np.asarray(nu, dtype=float)
    with np.errstate(divide="ignore"):
        return (c2 * nu / np.log1p(c1 * nu**3 / np.asarray(radiance, dtype=float)))[()]
