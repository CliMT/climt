"""Candidate band edges from the absorption itself.

The search can only place band edges where cells meet. The range is first cut
into ``BLOCKS`` blocks that hold equal shares of the source flux (Planck at the
profiles' mean surface temperature). Neighbouring blocks are then merged, the
cheapest pair first, until ``n_cells`` are left. A block or merged block is one
band of ``G`` Gauss-Legendre points with every additive gas, and ``v`` is its
scaled signed errors (objective.py) over all columns. The cost of merging the
neighbours a and b is the flux error the merger adds,

    mean_ratio(v of the merged band - v of a - v of b).

No merger removes a fixed edge.
"""
from __future__ import annotations

import dataclasses

import numba
import numpy as np

from ..cork.planck_fraction import planck_flux
from .clouds import band_absorption
from .intervals import cell_slices, check_inputs, interval_error, merge_sorted, prepare_column
from .objective import mean_ratio, scaled_errors

BLOCKS = 400
G = 8               # Gauss-Legendre points of each band while merging


def _has_samples(nu, lo, hi) -> bool:
    return np.searchsorted(nu, hi) > np.searchsorted(nu, lo)


def blocks(profiles, nu, outer, fixed) -> np.ndarray:
    """Edges of at most ``BLOCKS`` blocks of equal source flux between the
    ``outer`` edges, on the wavenumbers ``nu``, with the ``fixed`` edges added.
    Every block holds at least one wavenumber."""
    lo, hi = outer
    inside = nu[(nu >= lo) & (nu < hi)]
    T = np.mean([p.T_surface for p in profiles])
    before = np.concatenate([[0.0], np.cumsum(planck_flux(inside, T))])
    first = np.unique(np.searchsorted(before[:-1], before[-1] * np.arange(1, BLOCKS) / BLOCKS))
    cuts = inside[first[(first > 0) & (first < inside.size)]]
    kept_anyway = {float(lo), float(hi), *map(float, fixed)}
    edges = [float(lo)]
    for e in sorted({*map(float, cuts), *kept_anyway} - {float(lo)}):
        if _has_samples(nu, edges[-1], e):
            edges.append(e)
        elif e in kept_anyway:          # the block is too narrow: drop its cut
            if edges[-1] in kept_anyway:
                edges.append(e)         # two given edges: cell_slices reports it
            else:
                edges[-1] = e
    return np.array(edges)


def candidate_edges(profiles, absorptions, settings, axis_set, outer) -> np.ndarray:
    """``settings.n_cells + 1`` ascending edges, cm-1, from ``outer`` = (lo, hi),
    with every one of ``settings.fixed_edges_cm1`` among them. A cell holds
    lo <= nu < hi; its edges are wavenumbers of the grid or given edges. If
    there are no more blocks than cells, the blocks are returned."""
    check_inputs(profiles, absorptions, settings)
    lo, hi = float(outer[0]), float(outer[1])
    fixed = tuple(float(e) for e in settings.fixed_edges_cm1)
    for e in fixed:
        if not lo <= e <= hi:
            raise ValueError(f"fixed_edges_cm1: {e:g} is outside the range {lo:g} to {hi:g} cm-1")
    needed = len(set(fixed) - {lo, hi}) + 1
    if needed > settings.n_cells:
        raise ValueError(f"the fixed edges need at least {needed} cells, but n_cells is "
                         f"{settings.n_cells}")
    edges = blocks(profiles, absorptions[0].nu, (lo, hi), fixed)
    cell_slices(absorptions[0].nu, edges)       # raises if a cell holds no wavenumber
    if edges.size - 1 <= settings.n_cells:
        return edges
    threads = numba.get_num_threads()
    numba.set_num_threads(1)
    try:
        return _merge(profiles, absorptions, settings, tuple(axis_set), edges, set(fixed))
    finally:
        numba.set_num_threads(threads)


def _merge(profiles, absorptions, settings, axis_set, edges, fixed) -> np.ndarray:
    settings = dataclasses.replace(settings, quadratures=[(G, None)])
    cloud_k = band_absorption(settings, edges)
    columns = [prepare_column(p, a, settings, axis_set, edges, removals=False, cloud_k=cloud_k)
               for p, a in zip(profiles, absorptions)]
    shape = (len(columns), columns[0].reference.lbl.shape[0],
             max(p.p_int.size for p in profiles))
    lbl = np.full(shape, np.nan)
    for c, column in enumerate(columns):
        lbl[c, :, :column.reference.lbl.shape[1]] = column.reference.lbl.sum(-1)
    # sorted samples of each present band, per column
    bands = [list(piece) for piece in zip(*(c.cells for c in columns))]
    for column in columns:
        column.cells = []
    at = list(range(len(edges)))        # the block edges that are still there

    def scaled(first, end, sorted_k):
        error = np.full(shape, np.nan)
        for c, column in enumerate(columns):
            e = interval_error(column, first, end, sorted_k=sorted_k[c])[0]
            error[c, :, :e.shape[1]] = e
        return scaled_errors(error, lbl, profiles, settings)

    def merged(k):
        return [merge_sorted(a, b) for a, b in zip(bands[k], bands[k + 1])]

    own = [scaled(i, i + 1, bands[i])[0] for i in range(len(bands))]
    slices = scaled(0, 1, bands[0])[1]

    def pair(k):
        """(cost, v) of merging bands k and k + 1."""
        if float(edges[at[k + 1]]) in fixed:
            return np.inf, None
        v = scaled(at[k], at[k + 2], merged(k))[0]
        return mean_ratio(v - own[k] - own[k + 1], slices), v

    pairs = [pair(k) for k in range(len(bands) - 1)]
    while len(bands) > settings.n_cells:
        k = int(np.argmin([cost for cost, _ in pairs]))
        bands[k:k + 2] = [merged(k)]
        own[k:k + 2] = [pairs[k][1]]
        del at[k + 1], pairs[k]
        for i in (k - 1, k):
            if 0 <= i < len(pairs):
                pairs[i] = pair(i)
    return edges[at]
