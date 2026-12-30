"""Band-bin κ(ν) and quadrature to a small number of g-points."""
from __future__ import annotations

import numpy as np


def g_quadrature(ngpt, split=None):
    """Nodes and weights on [0, 1]. Default: ``ngpt`` Gauss-Legendre nodes.

    ``split = (g_s, n_low)``: n_low GL nodes on [0, g_s] and ngpt - n_low on
    [g_s, 1]. With few g-points, plain GL puts a single node across the steep
    strong-line tail of k(g); a split at g_s = 0.9 resolves it.
    """
    if split is None:
        x, w = np.polynomial.legendre.leggauss(ngpt)
        return 0.5 * (x + 1.0), 0.5 * w
    g_s, n_low = split
    if not (0.0 < g_s < 1.0 and 1 <= n_low < ngpt):
        raise ValueError(f"split must be (0 < g_s < 1, 1 <= n_low < ngpt), got {split!r}")
    ga, wa = g_quadrature(n_low)
    gb, wb = g_quadrature(ngpt - n_low)
    return (np.concatenate([g_s * ga, g_s + (1 - g_s) * gb]),
            np.concatenate([g_s * wa, (1 - g_s) * wb]))


def band_splits(split, nband):
    """One ``g_quadrature`` split per band, from one for all or a list of them."""
    if split is None or np.ndim(split[0]) == 0:
        return [split] * nband
    if len(split) != nband:
        raise ValueError(f"{len(split)} g splits for {nband} bands")
    return list(split)


def k_at_nodes(k_sorted, g_nodes):
    """k(g) at ``g_nodes``, from absorption sorted ascending on the last axis.

    The n sorted samples have equal weight, so sample i sits at g = (i + 0.5)/n;
    k is linear in g between samples and constant beyond the first and last.
    (..., n) -> (..., ng).
    """
    k_sorted = np.asarray(k_sorted)
    n = k_sorted.shape[-1]
    g = (np.arange(n) + 0.5) / n
    rows = [np.interp(g_nodes, g, row) for row in k_sorted.reshape(-1, n)]
    return np.array(rows).reshape(k_sorted.shape[:-1] + (len(g_nodes),))


def kappa_to_k_coeffs(kappa, nu_grid, band_edges, ngpt, split=None, weight=None):
    """Convert line-by-line κ to per-band k-distribution coefficients.

    Args:
        kappa: array shaped (..., nNu), arbitrary leading axes (typically
            (nT, nP) or (nT, nP, nX)).
        nu_grid: (nNu,) wavenumber grid (cm^-1), monotone increasing.
        band_edges: (nband+1,) band edges in cm^-1.
        ngpt: number of Gauss-Legendre nodes per band.
        split: optional (g_s, n_low), see ``g_quadrature``, or one per band.
        weight: optional (nNu,), what the cumulative g counts at each
            wavenumber (the stellar spectrum, for a shortwave table whose
            g-points each hold the same sunlight). Default: wavenumbers.

    Returns:
        k_coeffs: (..., nband, ngpt) k-coefficients evaluated at GL nodes.
        weights: (nband, ngpt) GL weights on [0, 1].
    """
    leading_shape = kappa.shape[:-1]
    nNu = kappa.shape[-1]
    assert len(nu_grid) == nNu, "kappa and nu_grid disagree on length"

    nband = len(band_edges) - 1
    quads = [g_quadrature(ngpt, s) for s in band_splits(split, nband)]

    k_coeffs = np.zeros(leading_shape + (nband, ngpt))

    flat = kappa.reshape(-1, nNu)  # (nLead, nNu)

    for ib in range(nband):
        lo, hi = band_edges[ib], band_edges[ib + 1]
        mask = (nu_grid >= lo) & (nu_grid < hi)
        if not mask.any():
            raise ValueError(f"No nu_grid points in band [{lo}, {hi})")
        g_nodes = quads[ib][0]
        # Per column: sort kappa in the band, then evaluate k(g) at the nodes.
        for i in range(flat.shape[0]):
            if weight is None:
                at = k_at_nodes(np.sort(flat[i, mask]), g_nodes)
            else:
                order = np.argsort(flat[i, mask])
                w = np.asarray(weight, dtype=np.float64)[mask][order]
                at = np.interp(g_nodes, (np.cumsum(w) - 0.5 * w) / w.sum(), flat[i, mask][order])
            k_coeffs.reshape(-1, nband, ngpt)[i, ib, :] = at

    weights = np.stack([w for _, w in quads])
    return k_coeffs, weights
