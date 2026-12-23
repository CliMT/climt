"""What a layout costs to run and to store.

``gpoints`` is the number of g-points of each quadrature, and ``stored``
(n, n + 1, additive gas) says which additive gases each band has.
"""
from __future__ import annotations

import numpy as np

from .intervals import Layout

BAND_COST = 0.27            # in g-points of the Python path
ADDITIVE_GAS_COST = 0.18    # of a band's g-points, for each additive gas it stores

# ms per call of CorkLongwaveRadiation on 30 levels: fixed, per band, per
# g-point, per g-point of each additive gas. "python" is one column, "numba" one
# call of 128 columns on one thread.
MILLISECONDS = {"python": (1.58, 0.079, 0.298, 0.05), "numba": (1.17, 0.059, 0.610, 0.055)}


def _totals(layout: Layout, gpoints, stored) -> tuple[int, int]:
    """Total g-points, and g-points times the additive gases stored."""
    return (sum(gpoints[q] for _, _, q in layout),
            sum(gpoints[q] * int(stored[i, j].sum()) for i, j, q in layout))


def compute_cost(layout: Layout, gpoints, stored) -> float:
    """Run time in g-points of the Python path: the search's measure of cost."""
    g, additive = _totals(layout, gpoints, stored)
    return g + ADDITIVE_GAS_COST * additive + BAND_COST * len(layout)


def milliseconds(layout: Layout, gpoints, stored, path: str) -> float:
    """Predicted ms per call. ``path``: "python" is one column, "numba" is one
    call of 128 columns on one thread. Fitted over tables of 10 to 136 g-points
    (python within 2 %, numba within 1 %), plus 0.05 (python) and 0.055 (numba)
    ms per g-point for each additive gas where it is stored."""
    if path not in MILLISECONDS:
        raise ValueError(f"path must be one of {', '.join(MILLISECONDS)}, got {path!r}")
    fixed, band, gpoint, gas = MILLISECONDS[path]
    g, additive = _totals(layout, gpoints, stored)
    return fixed + band * len(layout) + gpoint * g + gas * additive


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
    g, additive = _totals(layout, gpoints, stored)
    return (g * nodes + additive) * np.size(recipe.T_grid) * np.size(recipe.p_grid) * 4 / 1e6
