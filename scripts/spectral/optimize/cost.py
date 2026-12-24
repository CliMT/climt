"""What a layout costs to run and to store.

``gpoints`` is the number of g-points of each quadrature, and ``stored``
(n, n + 1, additive gas) says which additive gases each band has.

Timed with ``scripts/experiments/spectral/optimizer_feasibility_cost.py`` (bands
and g-points) and ``optimizer_gas_cost.py`` (additive gases). CORK mixes a gas
into a band of g g-points by sorting g x g sums. The numba kernel feels that
sort, so its time per gas has a term in g squared. Without numba the same is
done on whole arrays, where the time for up to 8 g-points is that of the array
operations: a constant per g-point is enough.
"""
from __future__ import annotations

import numpy as np

from .intervals import Layout

BAND_COST = 0.27            # in g-points of the Python path
ADDITIVE_GAS_COST = 0.046   # of a band's g-points, for each additive gas it stores

# ms per call of CorkLongwaveRadiation on 30 levels: fixed, per band, per
# g-point, and for each additive gas in a band per g-point and per g-point
# squared. "python" is one column, "numba" one call of 128 columns on one thread.
MILLISECONDS = {"python": (1.58, 0.079, 0.298, 0.0138, 0.0),
                "numba": (1.17, 0.059, 0.610, 0.121, 0.0167)}


def _totals(layout: Layout, gpoints, stored) -> tuple[int, int, int]:
    """Total g-points, and the sums of g-points and of their squares over every
    additive gas in every band that stores it."""
    bands = [(gpoints[q], int(stored[i, j].sum())) for i, j, q in layout]
    return (sum(g for g, _ in bands), sum(g * n for g, n in bands),
            sum(g * g * n for g, n in bands))


def compute_cost(layout: Layout, gpoints, stored) -> float:
    """Run time in g-points of the Python path: the search's measure of cost."""
    g, additive, _ = _totals(layout, gpoints, stored)
    return g + ADDITIVE_GAS_COST * additive + BAND_COST * len(layout)


def milliseconds(layout: Layout, gpoints, stored, path: str) -> float:
    """Predicted ms per call. ``path``: "python" is one column, "numba" is one
    call of 128 columns on one thread.

    The terms without additive gases were fitted to tables of 10 to 136 g-points,
    and are within 2 % (python) and 1 % (numba) of those tables' times. The gas
    terms were fitted later, to one and three gases in 10 and 20 bands of 2 to 8
    g-points. Against the times of those calls, this function is wrong by at most
    4.7, 5.3 and 5.1 % (python) and 4.6, 4.6 and 6.3 % (numba) with 0, 1 and 3
    gases. The gas terms alone are within 38 % (python, 0.4 to 6.5 ms) and 8 %
    (numba, 3 to 123 ms) of the gases' own time."""
    if path not in MILLISECONDS:
        raise ValueError(f"path must be one of {', '.join(MILLISECONDS)}, got {path!r}")
    fixed, band, gpoint, gas, gas_squared = MILLISECONDS[path]
    g, additive, squares = _totals(layout, gpoints, stored)
    return (fixed + band * len(layout) + gpoint * g + gas * additive
            + gas_squared * squares)


def table_megabytes(recipe, layout: Layout, gpoints, stored, axis_set) -> float:
    """Size of the table's k arrays in float32, uncompressed, MB: total g-points
    x T x p x the nodes of each axis, plus g x T x p for each additive gas in the
    bands that store it. The grids are the recipe's."""
    nodes = 1
    for gas in axis_set:
        grid = getattr(recipe, f"{gas.lower()}_vmr_grid", None)
        if grid is None:
            raise ValueError(f"the recipe has no grid for the {gas} axis "
                             f"(cork.{gas.lower()}_vmr_grid)")
        nodes *= np.size(grid)
    g, additive, _ = _totals(layout, gpoints, stored)
    return (g * nodes + additive) * np.size(recipe.T_grid) * np.size(recipe.p_grid) * 4 / 1e6
