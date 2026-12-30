import numpy as np
import pytest

from climt._components.sea_ice_itd.bins import sinh_bins
from climt._components.sea_ice_itd.mechanics import spread_thickness
from tests.sea_ice_itd_analytic import tw17_reference_bins

NONDIM = dict(n_bins=26, h0=0.04 / 1.5, ds=0.25)          # default bins in units of H_eq = 1.5 m


def test_sinh_bins_edges():
    b = sinh_bins()
    assert b.n == 26 and b.edges[0] == 0.0
    assert b.edges[1] == pytest.approx(0.0101045, rel=1e-5)
    assert b.edges[-1] == pytest.approx(13.3029, rel=1e-4)
    assert np.all(np.diff(b.edges) > 0)


def test_spread_conserves_area_and_volume():              # V3, mechanics
    rng = np.random.default_rng(0)
    b = sinh_bins()
    a = rng.uniform(0, 0.04, (50, b.n))
    v = a * (b.edges[:-1] + rng.uniform(0, 1, (50, b.n)) * b.widths)
    a2, v2, opened = spread_thickness(a, v, b, k2=5.625e-8, dt=3600.0)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()


@pytest.mark.parametrize("dt", [3600.0, 10 * 86400.0])
@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_spread_sparse_gappy(seed, dt):
    rng = np.random.default_rng(seed)
    b = sinh_bins()
    occupied = rng.uniform(size=(20, b.n)) < 0.2
    a = np.where(occupied, rng.uniform(0, 0.1, (20, b.n)), 0.0)
    v = a * (b.edges[:-1] + rng.uniform(0, 1, (20, b.n)) * b.widths)
    a2, v2, opened = spread_thickness(a, v, b, k2=5.625e-8, dt=dt)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)


def test_spread_only_opens_water():
    b = sinh_bins()
    a = np.zeros((1, b.n))
    a[0, 0] = 0.5
    v = a * 0.005
    a2, v2, opened = spread_thickness(a, v, b, k2=5.625e-8, dt=86400.0)
    assert opened[0] > 0
    assert v2.sum() == pytest.approx(v.sum(), rel=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all()
    assert a2.sum() + opened[0] == pytest.approx(a.sum(), abs=1e-12)
    # volume diffusion (2026-12-18) keeps the bin-0 mean in range; it need not thicken
    assert 0.0 <= v2[0, 0] / a2[0, 0] <= b.edges[1]


def test_spread_does_not_mutate_inputs():
    rng = np.random.default_rng(5)
    b = sinh_bins()
    a = rng.uniform(0, 0.04, (3, b.n))
    v = a * b.centres
    a0, v0 = a.copy(), v.copy()
    spread_thickness(a, v, b, k2=5.625e-8, dt=86400.0)
    np.testing.assert_array_equal(a, a0)
    np.testing.assert_array_equal(v, v0)


def test_spread_matches_absorbing_diffusion():          # V2 with phi = 0
    err26 = None
    for n, ds, tol in ((26, 0.25, 0.05), (52, 0.125, None)):
        b = sinh_bins(n, NONDIM["h0"], ds)
        a0, v0 = tw17_reference_bins(b, phi=0.0, k2=0.025, decay=2.0, t=0.0)
        a, v = a0[None], v0[None]
        lost = 0.0
        for _ in range(264):
            a, v, o = spread_thickness(a, v, b, k2=0.025, dt=1 / 264)
            lost += o[0]
        ref, _ = tw17_reference_bins(b, phi=0.0, k2=0.025, decay=2.0, t=1.0)
        err = np.abs(a[0] - ref).sum() / ref.sum()
        if tol is not None:
            assert err < tol
            err26 = err
        else:
            assert err < err26 / 1.5
        assert lost == pytest.approx(1 - ref.sum(), rel=0.05)


def test_spread_keeps_bin_means_in_range():            # amended 2026-12-18: rebin must never fire
    b = sinh_bins(**NONDIM)
    a, v = (x[None] for x in tw17_reference_bins(b, phi=0.0, k2=0.025, decay=2.0, t=0.0))
    lo, hi = b.edges[:-1], b.edges[1:]
    for _ in range(264):
        a, v, _o = spread_thickness(a, v, b, k2=0.025, dt=1 / 264)
        occ = a[0] > 1e-12
        hm = v[0][occ] / a[0][occ]
        assert ((hm >= lo[occ]) & (hm <= hi[occ])).all()


def _check(a, v, a2, v2, o):
    np.testing.assert_allclose(a2.sum(1) + o, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (o >= 0).all()


def test_spread_edge0_growth_suppresses_opening():      # amended 2026-12-18
    b = sinh_bins(**NONDIM)
    a = np.zeros((1, b.n)); a[0, :4] = 0.2
    v = a * b.centres
    kw = dict(k2=0.025, dt=0.01)
    base = spread_thickness(a, v, b, **kw)
    for x, y in zip(base, spread_thickness(a, v, b, **kw, edge0_rate=0.0)):
        np.testing.assert_array_equal(x, y)
    for x, y in zip(base, spread_thickness(a, v, b, **kw, edge0_rate=-0.5)):
        np.testing.assert_array_equal(x, y)
    opened = []
    for r in (0.0, 0.1, 1.0, 10.0, np.inf):
        a2, v2, o = spread_thickness(a, v, b, **kw, edge0_rate=r)
        _check(a, v, a2, v2, o)
        opened.append(o[0])
    assert np.all(np.diff(opened[:4]) < 0)
    assert opened[-1] == 0.0
    rates = np.array([0.0, 1.0, np.inf])
    A, V = np.repeat(a, 3, 0), np.repeat(v, 3, 0)
    a3, v3, o3 = spread_thickness(A, V, b, **kw, edge0_rate=rates)
    _check(A, V, a3, v3, o3)
    np.testing.assert_allclose(o3, [opened[0], opened[2], 0.0], rtol=1e-14)


@pytest.mark.filterwarnings("error")
@pytest.mark.parametrize("rate", [None, 0.0, 5.0])
def test_spread_zero_k2_is_identity(rate):
    rng = np.random.default_rng(1); b = sinh_bins()
    a = rng.uniform(0, 0.04, (3, b.n)); v = a * b.centres
    a2, v2, o = spread_thickness(a, v, b, k2=0.0, dt=3600.0, edge0_rate=rate)
    np.testing.assert_array_equal(a2, a); np.testing.assert_array_equal(v2, v)
    assert (o == 0).all()


def test_spread_stiff_step_conserves_volume():
    rng = np.random.default_rng(2); b = sinh_bins()
    a = rng.uniform(0, 0.04, (50, b.n))
    v = a * (b.edges[:-1] + rng.uniform(0, 1, (50, b.n)) * b.widths)
    a2, v2, o = spread_thickness(a, v, b, k2=1.0, dt=1e5)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (o >= 0).all()
