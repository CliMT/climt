"""Candidate edges found from the absorption (optimize/cells.py), on synthetic
absorption."""
import dataclasses

import numba
import numpy as np
import pytest

from scripts.spectral.cork.build import nu_grid
from scripts.spectral.cork.planck_fraction import planck_flux
from scripts.spectral.optimize import cells
from scripts.spectral.optimize.absorption import Absorption
from scripts.spectral.optimize.cells import candidate_edges
from scripts.spectral.optimize.intervals import cell_slices, interval_errors
from scripts.spectral.optimize.objective import mean_ratio, scaled_errors
from scripts.spectral.optimize.profiles import Profile
from scripts.spectral.optimize.settings import (DEFAULT_TOLERANCES, Cloud, CloudLayer,
                                                OptimizeSettings)

from .conftest import write_spectrum

P_INT = np.array([0.0, 1e4, 3e4, 6e4, 1e5])


def settings(n_cells, fixed=(), gases=("H2O", "O3")):
    return OptimizeSettings(
        profiles_search=[], profiles_held_out=[], runtime_gases=gases, axis_sets=[()],
        perturbations={g: (2.0,) for g in gases}, quadratures=[(2, None)],
        candidate_edges_cm1=None, fixed_edges_cm1=fixed, n_cells=n_cells, max_gpoints=160,
        beam_width=10, cancellation_weight=0.25, tolerances=dict(DEFAULT_TOLERANCES),
        drop_gas_below_W_m2=0.02)


def profile(name="a", top=0, warmer=0.0):
    p_int = P_INT[top:]
    T = np.array([210.0, 230.0, 262.0, 285.0])[top:] + warmer
    return Profile(name=name, p_mid=0.5 * (p_int[1:] + p_int[:-1]), p_int=p_int, T_mid=T,
                   T_surface=290.0 + warmer, vmr={}, gravity=9.8, heat_capacity=1004.0,
                   zenith_angle=None, surface_albedo=None)


def absorption(p, nu, k):
    """``k``: {gas: (layer, wavenumber)}; no background."""
    return Absorption(nu=nu, gas=k, background=np.zeros((p.p_mid.size, nu.size)),
                      air_mass=np.diff(p.p_int) / p.gravity, T=p.T_mid, p=p.p_mid,
                      h2o_vmr=None, h2o_mass_fraction=None)


def lognormal(p, nu, seed):
    r = np.random.default_rng(seed)
    return absorption(p, nu, {g: 3e-4 * r.lognormal(sigma=2.0, size=(p.p_mid.size, nu.size))
                              for g in ("H2O", "O3")})


def grey(p, nu, bounds, values):
    """Constant in nu between the ``bounds``, stronger lower down."""
    k = np.asarray(values)[np.searchsorted(bounds, nu, side="right")]
    k = np.outer(np.linspace(0.5, 1.5, p.p_mid.size), k)
    return absorption(p, nu, {"H2O": 3e-4 * k, "O3": 0.0 * k})


NU = nu_grid(100.0, 990.0, 10.0)


def test_edges_fall_on_planted_boundaries():
    p = profile()
    a = grey(p, NU, [200.0, 450.0, 700.0], [0.1, 3.0, 0.3, 5.0])
    edges = candidate_edges([p], [a], settings(6), ("H2O",), (100.0, 1000.0))
    assert edges.size == 7 and edges[0] == 100.0 and edges[-1] == 1000.0
    assert np.all(np.diff(edges) > 0)
    assert {200.0, 450.0, 700.0} <= set(edges)


def test_edges_fall_where_a_cloud_changes(tmp_path):
    """The gas is grey everywhere, so only the cloud has anything to say."""
    p = profile()
    a = grey(p, NU, [], [0.5])
    drops = write_spectrum(tmp_path / "s.npz", [1.0, 699.9, 700.0, 2000.0], [20.0, 20.0, 200.0, 200.0])
    s = dataclasses.replace(settings(3), clouds=(
        Cloud("low", (CloudLayer(drops, 6e4, 1e5, 0.02),)),))
    ps, abs_ = [p, profile("b", warmer=5.0)], [a, grey(profile("b", warmer=5.0), NU, [], [0.5])]
    assert 700.0 in candidate_edges(ps, abs_, s, ("H2O",), (100.0, 1000.0))
    assert 700.0 not in candidate_edges(ps, abs_, settings(3), ("H2O",), (100.0, 1000.0))


def test_fixed_edges_survive():
    p = profile()
    a = grey(p, NU, [450.0], [0.1, 3.0])            # merging across 300 and 600 costs nothing
    edges = candidate_edges([p], [a], settings(4, fixed=(100.0, 305.0, 600.0)), (), (100.0, 1000.0))
    assert edges.size == 5
    assert {100.0, 305.0, 450.0, 600.0} <= set(edges)


def test_more_fixed_edges_than_cells_is_an_error():
    p = profile()
    a = grey(p, NU, [450.0], [0.1, 3.0])
    with pytest.raises(ValueError, match="n_cells"):
        candidate_edges([p], [a], settings(2, fixed=(300.0, 600.0)), (), (100.0, 1000.0))


@pytest.mark.parametrize("edge", [50.0, 1200.0])
def test_a_fixed_edge_outside_the_range_is_an_error(edge):
    p = profile()
    with pytest.raises(ValueError, match="outside"):
        candidate_edges([p], [lognormal(p, NU, 0)], settings(6, fixed=(edge,)), (),
                        (100.0, 1000.0))


def test_fewer_blocks_than_cells_returns_the_blocks():
    p, nu = profile(), np.array([200.0, 300.0, 400.0, 500.0, 600.0])
    edges = candidate_edges([p], [lognormal(p, nu, 0)], settings(60), (), (150.0, 650.0))
    np.testing.assert_array_equal(edges, [150.0, 300.0, 400.0, 500.0, 600.0, 650.0])


def test_two_fixed_edges_without_a_sample_between_them_are_an_error():
    p = profile()                   # few blocks, so nothing is merged
    with pytest.raises(ValueError, match="no wavenumber.*301.*302"):
        candidate_edges([p], [lognormal(p, NU, 0)], settings(500, fixed=(301.0, 302.0)), (),
                        (100.0, 1000.0))


def test_blocks_hold_equal_shares_of_the_source_flux():
    nu = nu_grid(10.0, 3000.0, 0.1)
    ps = [profile("a", warmer=-10.0), profile("b", warmer=10.0)]
    edges = cells.blocks(ps, nu, (10.0, 3000.0), ())
    share = np.diff(np.concatenate([[0.0], np.cumsum(planck_flux(nu, 290.0))])
                    [cell_slices(nu, edges)])
    share /= share.sum()
    assert 380 <= share.size <= 400
    inner = share[20:-20]           # elsewhere one sample can be more than a share
    np.testing.assert_allclose(inner, 1 / 400, rtol=0.05)


def test_every_sample_in_one_cell_as_the_builder_bins():
    nu = nu_grid(10.0, 60.0, 0.1)           # differs from 10 + 0.1 i by about 1e-12
    p = profile()
    fixed = (20.0, 20.1, 30.05)
    edges = candidate_edges([p], [lognormal(p, nu, 1)], settings(25, fixed=fixed), (),
                            (10.0, 60.0))
    assert edges.size == 26 and set(fixed) <= set(edges)
    masks = np.array([(nu >= lo) & (nu < hi) for lo, hi in zip(edges[:-1], edges[1:])])
    assert np.all(masks.any(1))
    np.testing.assert_array_equal(masks.sum(0), ((nu >= 10.0) & (nu < 60.0)).astype(int))
    assert set(edges[1:-1]) - set(fixed) <= set(nu)


def table_merge(ps, abs_, s, axis_set, first_edges, n_cells, fixed):
    """The same merging, from the errors of every interval of the blocks."""
    s = dataclasses.replace(s, quadratures=[(8, None)])
    n = len(first_edges) - 1
    everything = np.ones((n, n + 1, len(s.runtime_gases) - len(axis_set)), bool)
    t = interval_errors(ps, abs_, s, axis_set, first_edges, 1, stored=everything)
    v, slices = scaled_errors(t.error, t.lbl, ps, s)
    at = list(range(n + 1))
    while len(at) - 1 > n_cells:
        cost = [np.inf if first_edges[b] in fixed else
                mean_ratio(v[a, c, 0] - v[a, b, 0] - v[b, c, 0], slices)
                for a, b, c in zip(at, at[1:], at[2:])]
        del at[int(np.argmin(cost)) + 1]
    return first_edges[at]


@pytest.mark.parametrize("seed", range(3))
def test_the_cheapest_pair_is_merged_each_time(seed):
    nu = 200.0 + 40.0 * np.arange(16)
    ps = [profile("a"), profile("b", top=1, warmer=5.0)]
    abs_ = [lognormal(p, nu, 10 * seed + i) for i, p in enumerate(ps)]
    s = settings(5, fixed=(400.0,))
    all_blocks = cells.blocks(ps, nu, (200.0, 840.0), (400.0,))
    assert all_blocks.size == 17                # one block per sample
    got = candidate_edges(ps, abs_, s, ("H2O",), (200.0, 840.0))
    np.testing.assert_array_equal(got, table_merge(ps, abs_, s, ("H2O",), all_blocks, 5, (400.0,)))


def test_one_numba_thread_and_the_setting_is_restored(monkeypatch):
    seen, real = [], cells.interval_error

    def spy(*args, **kwargs):
        seen.append(numba.get_num_threads())
        return real(*args, **kwargs)

    monkeypatch.setattr(cells, "interval_error", spy)
    before = numba.get_num_threads()
    numba.set_num_threads(numba.config.NUMBA_NUM_THREADS)
    try:
        p = profile()
        candidate_edges([p], [lognormal(p, NU, 0)], settings(6), (), (100.0, 1000.0))
        assert set(seen) == {1}
        assert numba.get_num_threads() == numba.config.NUMBA_NUM_THREADS
    finally:
        numba.set_num_threads(before)
