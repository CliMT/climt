"""Mechanical redistribution: volume-conserving diffusion in thickness (spec §5.3).

Backward-Euler diffusion of g = a / width with an absorbing edge at h = 0
(area that crosses it becomes open water, carrying no volume, so bin 0
thickens) and zero flux at the thickest edge. Volume moves as an implicit
donor-cell tracer on the solved interior area fluxes, so v >= 0 at any dt. Area and volume change only by face fluxes, so the
total volume is conserved to round-off and the area lost equals ``opened``.
"""
import functools

import numpy as np

from climt._core import solve_tridiagonal_batched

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
    # batch row k solves A x = e_k, i.e. column k of A^-1
    lower, diag, upper = (np.broadcast_to(x, (n,) + x.shape) for x in (lower, diag, upper))
    return solve_tridiagonal_batched(lower, diag, upper, np.eye(n)).T


def _step(area, volume, bins, k2, dt):
    edges = np.ascontiguousarray(bins.edges, dtype=np.float64)
    inv = _inverse(edges.tobytes(), float(k2), float(dt))
    centres = bins.centres
    g = area @ inv.T                                  # g* (ncol, N)
    D = dt * k2
    f0 = -D * g[:, :1] / (centres[0] - edges[0])
    fi = -D * np.diff(g, axis=1) / np.diff(centres)   # interior edges 1..N-1
    fN = np.zeros_like(f0)
    F = np.concatenate([f0, fi, fN], axis=1)          # (ncol, N+1), towards thicker ice
    new_area = area + F[:, :-1] - F[:, 1:]

    # Implicit donor-cell volume on the interior area fluxes; edge 0 carries none.
    up = np.maximum(fi, 0.0)          # area from bin j-1 into bin j across edge j
    down = np.maximum(-fi, 0.0)       # area from bin j into bin j-1 across edge j
    zero = np.zeros_like(f0)
    out = np.concatenate([zero, down], axis=1) + np.concatenate([up, zero], axis=1)
    diag = new_area + out
    lower = -up                       # coefficient of q_{j-1} in row j (j >= 1)
    upper = -down                     # coefficient of q_{j+1} in row j (j <= N-2)
    empty = (diag == 0.0) & (np.concatenate([zero, lower], axis=1) == 0.0) \
        & (np.concatenate([upper, zero], axis=1) == 0.0)
    diag = np.where(empty, 1.0, diag)
    q = solve_tridiagonal_batched(lower, diag, upper, volume)
    new_volume = new_area * q
    return new_area, new_volume, -F[:, 0]


def spread_thickness(area, volume, bins, k2, dt):
    """Diffuse the thickness distribution for one step of ``dt`` seconds.

    Parameters
    ----------
    area, volume : ndarray (ncol, N)
        Bin area fractions and ice volumes per unit cell area (m).
        Not mutated.
    bins : ThicknessBins
    k2 : float
        Scalar diffusivity in thickness (m^2 s^-1).
    dt : float
        Scalar time step (s).

    Returns
    -------
    area, volume : ndarray (ncol, N)
    opened : ndarray (ncol,)
        Area moved into open water (>= 0). It carries no volume.
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    return _spread(area, volume, bins, k2, dt, 0)


def _spread(area, volume, bins, k2, dt, depth):
    # The implicit scheme keeps a, v >= 0 at any dt; halving is a round-off
    # safety net only.
    a, v, opened = _step(area, volume, bins, k2, dt)
    if (a >= 0).all() and (v >= 0).all():
        return a, v, opened
    if depth >= _MAX_HALVINGS:
        raise FloatingPointError(
            "spread_thickness: negative area or volume after "
            f"{_MAX_HALVINGS} step halvings")
    a, v, o1 = _spread(area, volume, bins, k2, dt / 2, depth + 1)
    a, v, o2 = _spread(a, v, bins, k2, dt / 2, depth + 1)
    return a, v, o1 + o2
