"""Best sums of interval rows at every total number of g-points (optimize/search.py)."""

import dataclasses
import itertools

import numpy as np
import pytest

from scripts.spectral.optimize.objective import mean_ratio
from scripts.spectral.optimize.search import beam_search, pareto, polish, search_front
from scripts.spectral.optimize.settings import DEFAULT_TOLERANCES, OptimizeSettings

SLICES = {"top": slice(0, 1), "forcing": slice(1, 3), "heating below": slice(3, 6)}
LAM = 0.25


def objective(v, layout, lam=LAM, slices=SLICES):
    return (mean_ratio(sum(v[b] for b in layout), slices)
            + lam * sum(mean_ratio(v[b], slices) for b in layout))


def random_v(n, nq, seed, ncol=2, ncomp=6):
    v = np.random.default_rng(seed).normal(size=(n, n + 1, nq, ncol, ncomp))
    v[~np.triu(np.ones((n, n + 1), bool), 1)] = np.nan
    return v


def layouts_of(n, nq):
    for k in range(n):
        for inner in itertools.combinations(range(1, n), k):
            edges = (0,) + inner + (n,)
            for quads in itertools.product(range(nq), repeat=k + 1):
                yield tuple(zip(edges[:-1], edges[1:], quads))


def check(layout, n, total, gpoints):
    assert layout[0][0] == 0 and layout[-1][1] == n
    assert all(a[1] == b[0] for a, b in zip(layout, layout[1:]))
    assert sum(gpoints[q] for _, _, q in layout) == total


@pytest.mark.parametrize("seed", range(5))
def test_beam_finds_the_exhaustive_optimum(seed):
    n, gpoints = 9, [2, 3, 4]
    v = random_v(n, 3, seed)
    by_total = {}
    for layout in layouts_of(n, 3):
        t = sum(gpoints[q] for _, _, q in layout)
        if t <= 24:
            by_total.setdefault(t, []).append(layout)
    exhaustive = {}
    for t, ls in by_total.items():
        rows = {}
        for layout in ls:
            rows.setdefault(len(layout), []).append(layout)
        best = np.inf
        for same in rows.values():
            a = np.array(same)                              # (layout, band, 3)
            x = v[a[..., 0], a[..., 1], a[..., 2]]          # (layout, band, col, comp)
            J = mean_ratio(x.sum(1), SLICES) + LAM * mean_ratio(x, SLICES).sum(1)
            best = min(best, J.min())
        exhaustive[t] = best
    got = beam_search(v, SLICES, gpoints, 24, width=2000, cancellation_weight=LAM)
    assert set(got) == set(exhaustive)
    for t, ls in got.items():
        check(ls[0], n, t, gpoints)
        assert objective(v, ls[0]) == pytest.approx(exhaustive[t], rel=1e-12)
        J = [objective(v, x) for x in ls]
        assert J == sorted(J) and len(set(ls)) == len(ls) <= 20


def planted_v():
    """Cells grey inside [0, 3), [3, 7) and [7, 10): an interval has an error
    only if it holds cells of different absorption."""
    k = np.repeat([0.2, 3.0, 1.0], [3, 4, 3])
    v = np.full((10, 11, 2, 1, 6), np.nan)
    for i in range(10):
        for j in range(i + 1, 11):
            here = k[i:j]
            e = (j - i) * np.exp(-here.mean()) - np.exp(-here).sum()
            v[i, j] = (0.0 if np.ptp(here) == 0 else e) * np.arange(1.0, 7.0)
    return v


def test_planted_edges_are_recovered():
    got = beam_search(planted_v(), SLICES, [2, 4], 20, width=50, cancellation_weight=LAM)
    assert [(i, j) for i, j, _ in got[6][0]] == [(0, 3), (3, 7), (7, 10)]
    assert objective(planted_v(), got[6][0]) == 0.0
    assert all(objective(planted_v(), got[t][0]) > 0 for t in got if t < 6)


def test_cancelling_layout_loses_to_honest_one_with_the_penalty():
    v = np.zeros((2, 3, 2, 1, 6))
    v[0, 1, 0], v[1, 2, 0] = 5.0, -5.0                  # two bands of 2 g that cancel
    v[0, 2, 1] = 0.5                                    # one band of 4 g
    v[0, 2, 0] = 50.0
    v[0, 1, 1] = v[1, 2, 1] = 50.0
    without = beam_search(v, SLICES, [2, 4], 4, width=10, cancellation_weight=0.0)
    with_it = beam_search(v, SLICES, [2, 4], 4, width=10, cancellation_weight=LAM)
    assert without[4][0] == ((0, 1, 0), (1, 2, 0))
    assert with_it[4][0] == ((0, 2, 1),)


def test_required_edges_are_kept():
    v = random_v(8, 2, 0)
    got = beam_search(v, SLICES, [2, 4], 16, width=2000, cancellation_weight=LAM,
                      required_edges=(3, 5))
    want = {}
    for layout in layouts_of(8, 2):
        total = sum([2, 4][q] for _, _, q in layout)
        if total <= 16 and {3, 5} <= {i for i, _, _ in layout}:
            want.setdefault(total, []).append(objective(v, layout))
    assert set(got) == set(want)
    for total, ls in got.items():
        assert objective(v, ls[0]) == pytest.approx(min(want[total]), rel=1e-12)
        for layout in ls:
            check(layout, 8, total, [2, 4])
            assert {3, 5} <= {i for i, _, _ in layout}


def plain_beam(v, gpoints, max_gpoints, width):
    """The beam without the arrays: at every (edge, total g-points) the ``width``
    partial layouts of lowest value."""
    n = v.shape[0]
    kept = {(0, 0): [()]}
    for j in range(1, n + 1):
        for total in range(max_gpoints + 1):
            longer = [x + ((i, j, q),)
                      for i in range(j) for q, g in enumerate(gpoints)
                      for x in kept.get((i, total - g), [])]
            if longer:
                kept[j, total] = sorted(longer, key=lambda x: objective(v, x))[:width]
    return {total: x for (j, total), x in kept.items() if j == n}


@pytest.mark.parametrize("seed", range(3))
def test_a_narrow_beam_keeps_what_the_plain_one_keeps(seed):
    v, gpoints = random_v(9, 3, seed), [2, 3, 4]
    got = beam_search(v, SLICES, gpoints, 20, width=3, cancellation_weight=LAM)
    assert got == plain_beam(v, gpoints, 20, 3)


def test_unreachable_cost_is_absent():
    got = beam_search(random_v(5, 1, 0), SLICES, [2], 3, width=10, cancellation_weight=LAM)
    assert list(got) == [2]


def test_nothing_reachable_is_an_error():
    with pytest.raises(ValueError, match="6 g-points"):
        beam_search(random_v(5, 1, 0), SLICES, [2], 6, width=10, cancellation_weight=LAM,
                    required_edges=(1, 2, 3))


@pytest.mark.parametrize("edge", [-1, 6])
def test_a_required_edge_outside_the_cells_is_an_error(edge):
    with pytest.raises(ValueError, match="required"):
        beam_search(random_v(5, 1, 0), SLICES, [2], 20, width=10, cancellation_weight=LAM,
                    required_edges=(edge,))


def test_an_error_that_is_not_a_number_is_refused():
    v = random_v(5, 1, 0)
    v[1, 3, 0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        beam_search(v, SLICES, [2], 8, width=10, cancellation_weight=LAM)


@pytest.mark.parametrize("one_g", [False, True])
@pytest.mark.parametrize("seed", range(4))
def test_polish_never_makes_it_worse(seed, one_g):
    v, gpoints = random_v(8, 3, seed), [2, 3, 4]
    layout = ((0, 2, 1), (2, 3, 1), (3, 8, 1))
    out = polish(layout, v, SLICES, gpoints, LAM, required_edges=(3,), one_g=one_g)
    check(out, 8, 9, gpoints)
    assert objective(v, out) <= objective(v, layout)
    assert 3 in {i for i, _, _ in out} and len(out) == 3
    if one_g:
        assert {q for _, _, q in out} == {1}
    # nothing left to gain by moving one edge
    for b in range(2):
        (i, m, q), (_, j, r) = out[b], out[b + 1]
        for x in range(i + 1, j):
            if m != 3:
                other = out[:b] + ((i, x, q), (x, j, r)) + out[b + 2:]
                assert objective(v, other) >= objective(v, out) - 1e-9


def test_polish_moves_edges_to_the_planted_ones():
    out = polish(((0, 5, 0), (5, 6, 0), (6, 10, 0)), planted_v(), SLICES, [2, 4], LAM)
    assert out == ((0, 3, 0), (3, 7, 0), (7, 10, 0))


def test_polish_trades_g_points_between_two_bands():
    v = np.ones((2, 3, 3, 1, 6))
    v[0, 1, 2] = v[1, 2, 0] = 0.0                       # 4 g in the first, 2 g in the second
    out = polish(((0, 1, 1), (1, 2, 1)), v, SLICES, [2, 3, 4], LAM)
    assert out == ((0, 1, 2), (1, 2, 0))


def settings(quadratures, max_gpoints=12, fixed=()):
    return OptimizeSettings(
        profiles_search=[], profiles_held_out=[], runtime_gases=(), axis_sets=[()],
        perturbations={}, quadratures=quadratures, candidate_edges_cm1=None,
        fixed_edges_cm1=fixed, n_cells=6, max_gpoints=max_gpoints, beam_width=100,
        cancellation_weight=LAM, tolerances=dict(DEFAULT_TOLERANCES), drop_gas_below_W_m2=0.0)


EDGES = np.array([10.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0])
QUADS = [(2, None), (3, None), (3, (0.9, 2))]           # two of them have 3 g-points


def test_one_g_keeps_the_best_quadrature_of_each_total():
    v = random_v(6, 3, 1)
    got = search_front(v, SLICES, settings(QUADS), False, EDGES)
    assert list(got) == sorted(got)
    for total, ls in got.items():
        assert len(set(ls)) == len(ls) <= 20
        for layout in ls:
            check(layout, 6, total, [2, 3, 3])
            assert len({q for _, _, q in layout}) == 1
        same = [objective(v, x) for x in layouts_of(6, 3)
                if len({q for _, _, q in x}) == 1 and sum([2, 3, 3][q] for _, _, q in x) == total]
        assert objective(v, ls[0]) == pytest.approx(min(same), rel=1e-12)


def test_g_per_band_is_never_worse_than_one_g():
    v = random_v(6, 3, 2)
    one = search_front(v, SLICES, settings(QUADS), False, EDGES)
    each = search_front(v, SLICES, settings(QUADS), True, EDGES)
    assert set(one) <= set(each)
    for total in one:
        assert objective(v, each[total][0]) <= objective(v, one[total][0]) + 1e-12


@pytest.mark.parametrize("per_band_g", [False, True])
def test_fixed_edges_are_kept(per_band_g):
    got = search_front(random_v(6, 3, 3), SLICES, settings(QUADS, fixed=(10.0, 300.0)),
                       per_band_g, EDGES)
    assert got
    for ls in got.values():
        assert all(3 in {i for i, _, _ in layout} for layout in ls)


def test_a_fixed_edge_that_is_no_cell_edge_is_an_error():
    with pytest.raises(ValueError, match="250"):
        search_front(random_v(6, 3, 0), SLICES, settings(QUADS, fixed=(250.0,)), True, EDGES)


def test_one_g_front_with_nothing_reachable_is_an_error():
    s = settings(QUADS, max_gpoints=3, fixed=(300.0,))
    for per_band_g in (False, True):
        with pytest.raises(ValueError, match="3 g-points"):
            search_front(random_v(6, 3, 0), SLICES, s, per_band_g, EDGES)
    s = dataclasses.replace(s, max_gpoints=4)
    assert list(search_front(random_v(6, 3, 0), SLICES, s, False, EDGES)) == [4]


@pytest.mark.parametrize("n", [5, 7])      # EDGES bound 6 cells
def test_a_wrong_number_of_edges_is_an_error(n):
    with pytest.raises(ValueError, match="edges_cm1"):
        search_front(random_v(n, 3, 0), SLICES, settings(QUADS), True, EDGES)


def test_polish_needs_the_required_edges_in_the_layout():
    v = random_v(8, 3, 0)
    with pytest.raises(ValueError, match="required"):
        polish(((0, 2, 1), (2, 8, 1)), v, SLICES, [2, 3, 4], LAM, required_edges=(3,))


def test_pareto():
    assert pareto([(1, 5), (2, 5), (2, 3), (3, 4), (4, 1)]) == [0, 2, 4]
    assert pareto([(4, 1), (1, 5), (1, 5), (1, 6)]) == [1, 0]
    assert pareto([]) == []
