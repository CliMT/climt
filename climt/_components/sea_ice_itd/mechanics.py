"""Mechanical redistribution: volume-conserving diffusion in thickness (spec §5.3).

Backward-Euler diffusion of g = a / width with an absorbing edge at h = 0
(area that crosses it becomes open water, carrying no volume, so bin 0
thickens) and zero flux at the thickest edge. Interior edges carry volume
at the donor bin's mean thickness v/a (bin centre if the donor is empty). Area and volume change only by face fluxes, so the
total volume is conserved to round-off and the area lost equals ``opened``.
"""
import functools

import numpy as np

from climt._core import solve_tridiagonal

_MAX_HALVINGS = 8


@functools.lru_cache(maxsize=64)
def _inverse(edges_bytes, k2, dt):
    edges = np.frombuffer(edges_bytes, dtype=np.float64)
    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])
    n = widths.shape[0]
    D = dt * k2
    # conductances: face 0 (absorbing, distance centres0 - edges0), interior faces
    c0 = D / (centres[0] - edges[0])
    ci = D / np.diff(centres)                       # (n-1,), face j between j-1 and j
    diag = widths.copy()
    diag[0] += c0
    diag[1:] += ci
    diag[:-1] += ci
    lower = -ci.copy()
    upper = -ci.copy()
    inv = np.empty((n, n))
    for k in range(n):
        e = np.zeros(n)
        e[k] = 1.0
        inv[:, k] = solve_tridiagonal(lower, diag, upper, e)
    return inv


def _step(area, volume, bins, k2, dt):
    edges = np.ascontiguousarray(bins.edges, dtype=np.float64)
    inv = _inverse(edges.tobytes(), float(k2), float(dt))
    centres = bins.centres
    g = area @ inv.T                                  # g* (ncol, N)
    D = dt * k2
    f0 = -D * g[:, :1] / (centres[0] - edges[0])
    fi = -D * np.diff(g, axis=1) / np.diff(centres)
    fN = np.zeros_like(f0)
    F = np.concatenate([f0, fi, fN], axis=1)          # (ncol, N+1), towards thicker ice
    new_area = area + F[:, :-1] - F[:, 1:]
    # volume carried by interior edges: donor-bin mean thickness (centre if empty)
    hbar = np.where(area > 0, volume / np.where(area > 0, area, 1.0), centres)
    fint = F[:, 1:-1]
    donor = np.where(fint > 0, hbar[:, :-1], hbar[:, 1:])
    zero = np.zeros_like(f0)
    W = np.concatenate([zero, fint * donor, zero], axis=1)
    new_volume = volume + W[:, :-1] - W[:, 1:]
    return new_area, new_volume, -F[:, 0]


def spread_thickness(area, volume, bins, k2, dt, _depth=0):
    """Diffuse the thickness distribution for one step of ``dt`` seconds.

    Parameters
    ----------
    area, volume : ndarray (ncol, N)
        Bin area fractions and ice volumes per unit cell area (m).
    bins : ThicknessBins
    k2 : float
        Diffusivity in thickness (m^2 s^-1).
    dt : float

    Returns
    -------
    area, volume : ndarray (ncol, N)
    opened : ndarray (ncol,)
        Area moved into open water (>= 0). It carries no volume.
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    a, v, opened = _step(area, volume, bins, k2, dt)
    if (a >= 0).all() and (v >= 0).all():
        return a, v, opened
    if _depth >= _MAX_HALVINGS:
        raise FloatingPointError(
            "spread_thickness: negative area or volume after "
            f"{_MAX_HALVINGS} step halvings")
    a, v, o1 = spread_thickness(area, volume, bins, k2, dt / 2, _depth + 1)
    a, v, o2 = spread_thickness(a, v, bins, k2, dt / 2, _depth + 1)
    return a, v, o1 + o2
