"""The best layouts at every total number of g-points.

A layout's error is a sum of rows ``v[i, j, q]`` of the interval table, so no
layout has to be solved. The number minimised is

    mean_ratio(sum over bands of v)
        + cancellation_weight * sum over bands of mean_ratio(that band's v alone),

the second term charging for errors that cancel between bands.

``beam_search`` goes through the edges from left to right and keeps, at every
(edge, total g-points), the ``width`` partial layouts with the lowest value of
that number so far. A partial layout is kept as its sum of rows, its last band
and a pointer to the layout it extends. ``polish`` then moves single edges and
trades g-points between two bands. Both are searches, not proofs of an optimum.

The sums are held in float32 while searching; the layouts returned are ranked
again in float64.
"""
from __future__ import annotations

from dataclasses import dataclass

import numba
import numpy as np

from .intervals import Layout
from .objective import mean_ratio

KEEP = 20                   # layouts returned at each total


@dataclass
class _Rows:
    """The interval table as one row of components per band, scaled so that
    mean_ratio of a sum of rows is the sum over groups of the Euclidean norm of
    each group's components."""
    v: np.ndarray           # (band, component), band = (i * (n + 1) + j) * nq + q
    penalty: np.ndarray     # (band,), the charge for the band's own error
    bounds: np.ndarray      # (ngroup + 1,), first component of each group
    n: int                  # cells
    nq: int                 # quadratures

    def band(self, i, j, q) -> int:
        return (i * (self.n + 1) + j) * self.nq + q

    def value(self, layout: Layout) -> float:
        bands = [self.band(*b) for b in layout]
        total = self.v[bands].sum(axis=0)
        return float(_norms(total, self.bounds) + self.penalty[bands].sum())


def _norms(x, bounds) -> np.ndarray:
    return sum(np.sqrt(np.square(x[..., a:b]).sum(axis=-1))
               for a, b in zip(bounds[:-1], bounds[1:]))


def _rows(v, slices, penalty) -> _Rows:
    """``v`` (n, n + 1, quadrature, column, component), ``penalty`` (n, n + 1,
    quadrature)."""
    n, nq, ncol = v.shape[0], v.shape[2], v.shape[3]
    parts, bounds = [], [0]
    for s in slices.values():
        x = v[..., s]
        x = x / (len(slices) * np.sqrt(ncol * x.shape[-1]))
        parts.append(np.swapaxes(x, -1, -2).reshape(n * (n + 1) * nq, -1))
        bounds.append(bounds[-1] + parts[-1].shape[1])
    flat = np.concatenate(parts, axis=1)
    band = np.repeat(np.triu(np.ones((n, n + 1), bool), 1).ravel(), nq)
    penalty = np.array(penalty, dtype=float).reshape(-1)
    if not (np.all(np.isfinite(flat[band])) and np.all(np.isfinite(penalty[band]))):
        raise ValueError("every interval needs a finite error: found NaN or infinity")
    return _Rows(flat, penalty, np.array(bounds), n, nq)


def _with_penalty(v, slices, cancellation_weight) -> _Rows:
    return _rows(v, slices, cancellation_weight * mean_ratio(v, slices))


# --- beam -----------------------------------------------------------------

_FASTMATH = {"reassoc", "contract", "nsz"}          # enough to vectorise the sums


@numba.njit(fastmath=_FASTMATH)
def _sink(score, parent, band, size):
    """Restore the heap (largest score first) after its first entry changed."""
    k = 0
    while True:
        c = 2 * k + 1
        if c >= size:
            return
        if c + 1 < size and score[c + 1] > score[c]:
            c += 1
        if score[c] <= score[k]:
            return
        score[k], score[c] = score[c], score[k]
        parent[k], parent[c] = parent[c], parent[k]
        band[k], band[c] = band[c], band[k]
        k = c


@numba.njit(fastmath=_FASTMATH)
def _rise(score, parent, band, k):
    while k > 0:
        up = (k - 1) // 2
        if score[k] <= score[up]:
            return
        score[k], score[up] = score[up], score[k]
        parent[k], parent[up] = parent[up], parent[k]
        band[k], band[up] = band[up], band[k]
        k = up


@numba.njit(parallel=True, fastmath=_FASTMATH)
def _extend(j, first, gpoints, rows, penalty, bounds, offset, count, sums, charge, parent, last):
    """Fill the states at edge ``j``: the best extensions by one band (i, j),
    i >= ``first``, of the states at the earlier edges i."""
    n, nq = offset.shape[0] - 1, gpoints.size
    for total in numba.prange(offset.shape[1]):
        width = count[j, total]
        if width == 0:
            continue
        score = np.empty(width, np.float32)
        from_ = np.empty(width, np.int32)
        band = np.empty(width, np.int32)
        size = 0
        for i in range(first, j):
            for q in range(nq):
                before = total - gpoints[q]
                if before < 0:
                    continue
                b = (i * (n + 1) + j) * nq + q
                add = rows[b]
                for r in range(offset[i, before], offset[i, before] + count[i, before]):
                    value = charge[r] + penalty[b]
                    if size == width and value >= score[0]:
                        continue
                    J = value
                    for g in range(bounds.size - 1):
                        # slices counted from 0: the compiler then vectorises the sum
                        old, x = sums[r, bounds[g]:bounds[g + 1]], add[bounds[g]:bounds[g + 1]]
                        square = np.float32(0)
                        for k in range(old.size):
                            d = old[k] + x[k]
                            square += d * d
                        J += np.sqrt(square)
                        if size == width and J >= score[0]:
                            break
                    if size < width:
                        score[size], from_[size], band[size] = J, r, b
                        size += 1
                        _rise(score, from_, band, size - 1)
                    elif J < score[0]:
                        score[0], from_[0], band[0] = J, r, b
                        _sink(score, from_, band, size)
        for m in range(width):
            slot, r, b = offset[j, total] + m, from_[m], band[m]
            charge[slot] = charge[r] + penalty[b]
            parent[slot], last[slot] = r, b
            for k in range(rows.shape[1]):
                sums[slot, k] = sums[r, k] + rows[b, k]


def _states(n, gpoints, max_gpoints, width, required):
    """How many partial layouts each (edge, total) holds, known before the
    search: (offset, count, first cell of a band ending at each edge)."""
    first = [max((e for e in required if e < j), default=0) for j in range(n + 1)]
    count = np.zeros((n + 1, max_gpoints + 1), np.int64)
    count[0, 0] = 1
    for j in range(1, n + 1):
        # bands still needed after edge j, each at least the smallest quadrature
        later = sum(1 for e in required if j < e < n) + (j < n)
        most = max_gpoints - later * min(gpoints)
        for total in range(most + 1):
            ways = sum(count[first[j]:j, total - g].sum() for g in gpoints if g <= total)
            count[j, total] = min(width, ways)
    offset = np.concatenate([[0], np.cumsum(count.ravel())[:-1]]).reshape(count.shape)
    return offset, count, first


def _beam(rows: _Rows, gpoints, max_gpoints, width, required, keep) -> dict[int, list[Layout]]:
    n = rows.n
    required = sorted({int(e) for e in required} - {0, n})
    offset, count, first = _states(n, gpoints, max_gpoints, width, required)
    size = int(count.sum())
    # pages of states never written cost nothing
    sums = np.empty((size, rows.v.shape[1]), np.float32)
    charge = np.empty(size, np.float32)
    parent = np.empty(size, np.int32)
    last = np.empty(size, np.int32)
    sums[0], charge[0], parent[0], last[0] = 0.0, 0.0, -1, -1
    table = np.ascontiguousarray(rows.v, dtype=np.float32)
    penalty = rows.penalty.astype(np.float32)
    g = np.array(gpoints, np.int64)
    for j in range(1, n + 1):
        _extend(j, first[j], g, table, penalty, rows.bounds, offset, count, sums, charge,
                parent, last)

    def layout(slot):
        bands = []
        while parent[slot] >= 0:
            i, j = divmod(last[slot] // rows.nq, n + 1)
            bands.append((int(i), int(j), int(last[slot] % rows.nq)))
            slot = parent[slot]
        return tuple(bands[::-1])

    out = {}
    for total in np.flatnonzero(count[n]):
        here = slice(offset[n, total], offset[n, total] + count[n, total])
        value = _norms(sums[here], rows.bounds) + charge[here]
        near = np.argsort(value, kind="stable")[:2 * keep]
        found = sorted((layout(here.start + s) for s in near), key=rows.value)
        out[int(total)] = found[:keep]
    return out


def _nothing(max_gpoints, required) -> ValueError:
    return ValueError(f"no layout of at most {max_gpoints} g-points"
                      + (f" has the required edges {sorted(required)}" if required else "")
                      + ": raise max_gpoints or require fewer edges")


def beam_search(v, slices, gpoints: list[int], max_gpoints: int, width: int,
                cancellation_weight: float, required_edges=(),
                keep: int = KEEP) -> dict[int, list[Layout]]:
    """{total g-points: the best layouts found, best first}, up to ``keep`` of
    them. ``v`` (n, n + 1, quadrature, column, component) is the scaled error of
    every interval, ``gpoints`` the number of g-points of each quadrature, and
    ``required_edges`` indices of cell edges that every layout has. A total that
    no layout reaches is left out; it is an error if none is left."""
    if any(not 0 <= e < v.shape[1] for e in required_edges):
        raise ValueError(f"required edges must be cell edges 0 to {v.shape[0]}, "
                         f"got {list(required_edges)}")
    out = _beam(_with_penalty(v, slices, cancellation_weight), list(gpoints), max_gpoints, width,
                required_edges, keep)
    if not out:
        raise _nothing(max_gpoints, required_edges)
    return out


# --- polish -----------------------------------------------------------------

@numba.njit(fastmath=_FASTMATH)
def _replaced(total, rows, penalty, bounds, moves):
    """The value of the layout whose sum of rows and of penalties is ``total``
    and ``total[-1]``, after each move (out, out, in, in) of two bands."""
    out = np.empty(moves.shape[0])
    for m in range(moves.shape[0]):
        a, b, c, d = moves[m, 0], moves[m, 1], moves[m, 2], moves[m, 3]
        J = total[rows.shape[1]] - penalty[a] - penalty[b] + penalty[c] + penalty[d]
        for g in range(bounds.size - 1):
            square = 0.0
            for k in range(bounds[g], bounds[g + 1]):
                x = total[k] - rows[a, k] - rows[b, k] + rows[c, k] + rows[d, k]
                square += x * x
            J += np.sqrt(square)
        out[m] = J
    return out


def _moves(rows: _Rows, layout, gpoints, required, one_g):
    """Every move of one edge and, with g per band, every trade of g-points
    between two bands at the same total: (bands changed, the two new bands)."""
    for b in range(len(layout) - 1):
        (i, m, q), (_, j, r) = layout[b], layout[b + 1]
        if m not in required:
            for x in range(i + 1, j):
                if x != m:
                    yield b, b + 1, (i, x, q), (x, j, r)
    if one_g:
        return
    pairs = {}
    for q in range(rows.nq):
        for r in range(rows.nq):
            pairs.setdefault(gpoints[q] + gpoints[r], []).append((q, r))
    for b in range(len(layout)):
        for c in range(b + 1, len(layout)):
            q, r = layout[b][2], layout[c][2]
            for q2, r2 in pairs[gpoints[q] + gpoints[r]]:
                if (q2, r2) != (q, r):
                    yield b, c, layout[b][:2] + (q2,), layout[c][:2] + (r2,)


def _polish(rows: _Rows, layout: Layout, gpoints, required, one_g) -> Layout:
    best = rows.value(layout)
    while True:
        moves = list(_moves(rows, layout, gpoints, required, one_g))
        if not moves:
            return layout
        bands = [rows.band(*x) for x in layout]
        total = np.append(rows.v[bands].sum(axis=0), rows.penalty[bands].sum())
        index = np.array([(bands[b], bands[c], rows.band(*x), rows.band(*y))
                          for b, c, x, y in moves])
        k = int(np.argmin(_replaced(total, rows.v, rows.penalty, rows.bounds, index)))
        b, c, x, y = moves[k]
        new = list(layout)
        new[b], new[c] = x, y
        value = rows.value(tuple(new))
        if not value < best - 1e-12 * max(1.0, best):
            return layout
        layout, best = tuple(new), value


def polish(layout: Layout, v, slices, gpoints: list[int], cancellation_weight: float,
           required_edges=(), one_g: bool = False) -> Layout:
    """``layout`` after moving single edges and, unless ``one_g``, trading
    g-points between two bands, taking the best move as long as one improves.
    The total g-points and the number of bands do not change."""
    missing = set(required_edges) - {0, v.shape[0]} - {i for i, _, _ in layout}
    if missing:
        raise ValueError(f"the layout lacks the required edges {sorted(missing)}")
    return _polish(_with_penalty(v, slices, cancellation_weight), tuple(layout), list(gpoints),
                   set(required_edges), one_g)


# --- front ----------------------------------------------------------------------

def _required(fixed_edges_cm1, edges_cm1) -> list[int]:
    out = []
    for e in fixed_edges_cm1:
        k = int(np.argmin(np.abs(edges_cm1 - e)))
        if abs(edges_cm1[k] - e) > 1e-6:
            raise ValueError(f"fixed_edges_cm1: {e:g} cm-1 is not a cell edge")
        out.append(k)
    return out


def search_front(v, slices, settings, per_band_g: bool, edges_cm1) -> dict[int, list[Layout]]:
    """{total g-points: layouts, best first} with the settings' quadratures,
    largest total, beam width and cancellation weight. The best layout of each
    total is polished. ``edges_cm1`` are the n + 1 cell edges of ``v``.

    ``per_band_g`` chooses the quadrature of each band; otherwise all bands of a
    layout have the same one, and at each total the best over the quadratures is
    kept."""
    if len(edges_cm1) != v.shape[0] + 1:
        raise ValueError(f"edges_cm1 has {len(edges_cm1)} entries, but the {v.shape[0]} cells "
                         f"of v have {v.shape[0] + 1} edges")
    required = _required(settings.fixed_edges_cm1, np.asarray(edges_cm1, dtype=float))
    rows = _with_penalty(v, slices, settings.cancellation_weight)
    gpoints = [q[0] for q in settings.quadratures]

    def beam(table, g):
        return _beam(table, g, settings.max_gpoints, settings.beam_width, required, KEEP)

    if per_band_g:
        found = beam(rows, gpoints)
    else:
        found = {}
        for q, g in enumerate(gpoints):
            one = _Rows(rows.v[q::rows.nq], rows.penalty[q::rows.nq], rows.bounds, rows.n, 1)
            for total, layouts in beam(one, [g]).items():
                found.setdefault(total, []).extend(
                    tuple((i, j, q) for i, j, _ in x) for x in layouts)
    if not found:
        raise _nothing(settings.max_gpoints, settings.fixed_edges_cm1)

    out = {}
    for total in sorted(found):
        layouts = sorted(found[total], key=rows.value)
        best = _polish(rows, layouts[0], gpoints, set(required), one_g=not per_band_g)
        out[total] = [best] + [x for x in layouts if x != best][:KEEP - 1]
    return out


def pareto(points: list[tuple[float, float]]) -> list[int]:
    """Indices of the (cost, error) points that no other point beats in both,
    by rising cost. Of equal points the first is kept."""
    out, lowest = [], np.inf
    for k in sorted(range(len(points)), key=lambda k: (points[k][0], points[k][1], k)):
        if points[k][1] < lowest:
            out.append(k)
            lowest = points[k][1]
    return out
