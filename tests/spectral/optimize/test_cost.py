"""Run time and size of a layout (optimize/cost.py)."""

from types import SimpleNamespace

import numpy as np
import pytest

from scripts.spectral.optimize.cost import compute_cost, milliseconds, table_megabytes

TWO = ((0, 2, 0), (2, 4, 0))


def stored(ngas, *bands_with):
    s = np.zeros((4, 5, ngas), bool)
    for i, j in bands_with:
        s[i, j] = True
    return s


def test_cost_counts_a_gas_only_where_stored():
    assert compute_cost(TWO, [4], stored(1, (0, 2))) == pytest.approx(8 + 2 * 0.27 + 4 * 0.046)


def test_milliseconds_of_the_two_paths():
    layout = ((0, 2, 0), (2, 4, 1))
    s = stored(2, (2, 4))                                   # both gases in the 6 g band
    s[0, 2, 0] = True                                       # and one in the 4 g band
    assert milliseconds(layout, [4, 6], s, "python") == pytest.approx(
        1.58 + 0.079 * 2 + 0.298 * 10 + 0.0138 * (12 + 4))
    assert milliseconds(layout, [4, 6], s, "numba") == pytest.approx(
        1.17 + 0.059 * 2 + 0.610 * 10 + 0.121 * (12 + 4) + 0.0167 * (2 * 36 + 16))
    with pytest.raises(ValueError, match="path"):
        milliseconds(layout, [4, 6], s, "jax")


def recipe(**grids):
    base = dict(T_grid=np.arange(3.0), p_grid=np.arange(5.0), h2o_vmr_grid=np.arange(7.0),
                co2_vmr_grid=np.arange(11.0))
    return SimpleNamespace(**{**base, **grids})


@pytest.mark.parametrize("axis_set, nodes", [((), 1), (("H2O",), 7), (("H2O", "CO2"), 77)])
def test_megabytes_are_the_float32_k_arrays(axis_set, nodes):
    got = table_megabytes(recipe(), TWO, [4], stored(2, (0, 2)), axis_set)
    assert got == pytest.approx((8 * 3 * 5 * nodes + 4 * 3 * 5 * 2) * 4 / 1e6)


def test_an_axis_without_a_grid_is_an_error():
    with pytest.raises(ValueError, match="CO2"):
        table_megabytes(recipe(co2_vmr_grid=None), TWO, [4], stored(0), ("H2O", "CO2"))
