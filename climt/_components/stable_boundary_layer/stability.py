"""Louis (1979) stability functions, mixing length and the coefficient c.

Equation numbers are Louis (1979), Boundary-Layer Meteorol. 17, 187-202.
All functions take and return scalars, so the column kernel can call them
under numba or as plain Python.
"""
from typing import NamedTuple

import numpy as np

from ..._core.backend import jit_compile

_STABLE_FUNCTIONS = ('long_tail', 'louis1979')


class StableBoundaryLayerParams(NamedTuple):
    Rd: float
    Cp: float
    g: float
    k: float
    Lv: float
    eps_v: float
    P0: float
    b: float = 9.4
    c_star_m: float = 7.4
    c_star_h: float = 5.3
    R: float = 0.74
    lam: float = 100.0
    gust: float = 1.0
    s_min: float = 1e-3


@jit_compile
def stability_function(Ri, c, b, long_tail):
    """F(Ri), the factor that scales a neutral exchange coefficient.

    Unstable (Ri < 0), eq. 14: ``1 - b Ri / (1 + c sqrt|Ri|)``.
    Stable, with ``b' = b/2`` so that F and dF/dRi are continuous at 0:

    * ``long_tail``: ``1 / (1 + 2 b' Ri / sqrt(1 + Ri))``. It falls as
      ``Ri^(-1/2)``, so the flux ``F Ri`` keeps growing with the inversion.
    * otherwise eq. 15: ``1 / (1 + b' Ri)^2``. The flux peaks at ``b' Ri = 1``
      and then falls, which lets the surface decouple from the air.
    """
    if Ri < 0.0:
        return 1.0 - b * Ri / (1.0 + c * np.sqrt(-Ri))
    b_prime = 0.5 * b
    if long_tail:
        return 1.0 / (1.0 + 2.0 * b_prime * Ri / np.sqrt(1.0 + Ri))
    return 1.0 / ((1.0 + b_prime * Ri) * (1.0 + b_prime * Ri))


@jit_compile
def surface_c(a2, z, z0, b, c_star):
    """Eq. 20: ``c = C* a^2 b sqrt(z / z0)`` for the surface layer.

    ``a2`` is the neutral drag coefficient ``k^2 / ln^2(z / z0)`` (eq. 13).
    """
    return c_star * a2 * b * np.sqrt(z / z0)


@jit_compile
def interior_c(length, z, dz, b, c_star):
    """Eq. 24, with its units misprint corrected.

    Louis prints ``[(z + dz/z)^(1/3) - 1]``, which adds a length to a pure
    number. The dimensional argument of eq. 18 (``(z/z0)^(1/3)``) with
    ``z0 -> z`` and ``z -> z + dz`` gives ``((z + dz)/z)^(1/3)``:

        c = C* l^2 b [((z + dz)/z)^(1/3) - 1]^(3/2) / (z^(1/2) dz^(3/2))
    """
    ratio = np.power((z + dz) / z, 1.0 / 3.0) - 1.0
    return c_star * length * length * b * np.power(ratio, 1.5) / (np.sqrt(z) * np.power(dz, 1.5))


@jit_compile
def interface_c(length, z_lower, z_upper, b, c_star):
    """Eq. 24 between two levels: ``z`` is the lower level, ``dz`` the distance
    to the upper one, as the mapping from eq. 18 above requires."""
    return interior_c(length, z_lower, z_upper - z_lower, b, c_star)


@jit_compile
def mixing_length(z, k, lam):
    """Eq. 22 (Blackadar 1962): ``l = k z / (1 + k z / lambda)``."""
    return k * z / (1.0 + k * z / lam)
