"""Mechanical redistribution: volume-conserving diffusion in thickness (spec §5.3).

Backward-Euler diffusion of g = a / width with zero flux at the thickest
edge. At h = 0 the area flux is the Scharfetter-Gummel (exponentially
fitted) flux of drift plus diffusion between open water (g = 0) and bin 0:
with no growth at h = 0 it is the absorbing edge (area that crosses it
becomes open water, carrying no volume, so bin 0 thickens); growth at
h = 0 suppresses it, and infinite growth closes it.

Volume diffuses with the exact volume flux of the area diffusion: for
dg/dt = k2 d2g/dh2 the volume density m = h g obeys
dm/dt = d/dh [k2 h^2 d(m/h^2)/dh], whose flux vanishes at h = 0, so no
volume reaches open water. Both implicit systems are M-matrices, so
a, v >= 0 at any dt; area and volume change only by face fluxes, so the
total volume is conserved to round-off and the area lost equals ``opened``.
"""
import functools

import numpy as np

from climt._core import solve_tridiagonal_batched


@functools.lru_cache(maxsize=64)
def _volume_map(edges_bytes, k2, dt):
    """Matrix V with v_new = V @ v for backward-Euler volume diffusion."""
    edges = np.frombuffer(edges_bytes, dtype=np.float64)
    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])
    n = widths.shape[0]
    wc2 = widths * centres ** 2
    kap = dt * k2 * edges[1:-1] ** 2 / np.diff(centres)   # interior edges 1..N-1
    diag = wc2.copy()
    diag[1:] += kap
    diag[:-1] += kap
    lower = -kap
    upper = -kap
    # batch row k solves A u = e_k, i.e. column k of A^-1
    lower, diag, upper = (np.broadcast_to(x, (n,) + x.shape) for x in (lower, diag, upper))
    inv_u = solve_tridiagonal_batched(lower, diag, upper, np.eye(n)).T
    return wc2[:, None] * inv_u


def _bernoulli(x):
    """B(x) = x / (exp(x) - 1) for x >= 0, with B(0) = 1 and B(+inf) = 0."""
    x = np.asarray(x, dtype=np.float64)
    big = x > 700.0
    small = x < 1e-12
    safe = np.where(big | small, 1.0, x)
    out = safe / np.expm1(safe)
    return np.where(big, 0.0, np.where(small, 1.0, out))


def spread_thickness(area, volume, bins, k2, dt, *, edge0_rate=None):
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
    edge0_rate : float or ndarray (ncol,), optional
        Growth rate at h = 0 (m s^-1, may be +inf). Only its positive part
        is used: it scales the edge-0 area flux by B(P) = P / (exp(P) - 1),
        P = (centres[0] - edges[0]) * max(edge0_rate, 0) / k2. None means 0
        (absorbing edge); +inf closes the edge.

    Returns
    -------
    area, volume : ndarray (ncol, N)
    opened : ndarray (ncol,)
        Area moved into open water (>= 0). It carries no volume.
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    ncol, n = area.shape
    edges = np.ascontiguousarray(bins.edges, dtype=np.float64)
    centres = bins.centres
    widths = bins.widths
    k2 = float(k2)
    dt = float(dt)

    rate = 0.0 if edge0_rate is None else edge0_rate
    rate = np.broadcast_to(np.maximum(np.asarray(rate, dtype=np.float64), 0.0), (ncol,))
    d0 = centres[0] - edges[0]
    with np.errstate(invalid="ignore", over="ignore"):
        peclet = d0 * rate / k2
    c0 = dt * k2 / d0 * _bernoulli(peclet)             # (ncol,)

    ci = dt * k2 / np.diff(centres)                     # (N-1,)
    diag = np.broadcast_to(widths, (ncol, n)).copy()
    diag[:, 1:] += ci
    diag[:, :-1] += ci
    diag[:, 0] += c0
    off = np.broadcast_to(-ci, (ncol, n - 1))
    g = solve_tridiagonal_batched(off, diag, off, area)
    new_area = widths * g
    opened = c0 * g[:, 0]

    vmap = _volume_map(edges.tobytes(), k2, dt)
    new_volume = volume @ vmap.T
    return new_area, new_volume, opened
