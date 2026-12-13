"""Correlated-k core: port of SOCRATES Ccorr_k (optimal_k, set_g_point_90, rank2)."""
import numpy as np
import pytest

from scripts.socrates_spectral import ckd

TOL = 1e-3


def _paths(k, tol, max_path):
    """The 20 paths optimal_k uses (optimal_k.f90 with umax_kopt = 10 max_path)."""
    umax = 10.0 * max_path
    if k.min() > 0:
        umax = min(umax, -np.log(tol) / k.min())
    umin = 1e-9
    if k.max() > 0:
        umin = max(umin, -np.log(1.0 - tol) / k.max())
    return umin * np.exp(np.arange(20) * np.log(umax / umin) / 19)


def _planck_like(nu):
    """A smooth T-dependent weight over nu (cm-1), as weight_at_T would return."""
    return lambda T: nu**3 / np.expm1(1.4388 * nu / T)


# ---------------------------------------------------------------- optimal_k

def test_optimal_k_grey():
    k = np.full(1000, 3.0)
    k_opt, err = ckd.optimal_k(k, np.ones_like(k), TOL, 1.0)
    assert k_opt == pytest.approx(3.0, rel=1e-12)
    assert err < 1e-12


def test_optimal_k_two_values():
    k = np.r_[np.full(500, 1.0), np.full(500, 100.0)]
    w = np.ones_like(k)
    k_opt, err = ckd.optimal_k(k, w, TOL, 1.0)
    assert err > 0
    assert 1.0 < k_opt < 100.0
    u = _paths(k, TOL, 1.0)
    exact = 0.5 * (np.exp(-u) + np.exp(-100.0 * u))
    diff = np.exp(-k_opt * u) - exact
    # A least-squares grey fit crosses the exact curve: it lies above it on
    # some paths and below on others.
    assert diff.min() < 0 < diff.max()


def test_optimal_k_umax():
    k = np.r_[np.full(500, 1e-4), np.full(500, 1.0)]
    w = np.ones_like(k)
    k1, _ = ckd.optimal_k(k, w, TOL, 1.0)
    k2, _ = ckd.optimal_k(k, w, TOL, 1e5)
    assert not np.isclose(k1, k2, rtol=1e-3)


def test_optimal_k_zero_weights_no_nan():
    k = np.linspace(0.0, 5.0, 100)
    k_opt, err = ckd.optimal_k(k, np.zeros_like(k), TOL, 1.0)
    assert np.isfinite(k_opt) and np.isfinite(err)


# ---------------------------------------------------------------- set_g_points

def test_set_g_points_meets_tol():
    rng = np.random.default_rng(0)
    k = np.sort(np.exp(rng.normal(0.0, 2.0, 100_000)))
    w = rng.uniform(0.5, 1.5, k.size)
    gp = ckd.set_g_points(k, w, TOL, 1.0)
    assert gp.error < 1e-3
    assert abs(gp.w_k.sum() - 1.0) < 1e-12
    assert gp.ig[0] == 0 and gp.ig[-1] == k.size
    assert np.all(np.diff(gp.ig) > 0)
    assert gp.w_k.size == gp.k_opt.size == gp.ig.size - 1 > 1
    assert np.all(np.diff(gp.k_opt) > 0)


def _fortran_chop_ig(kabs, n_div, dlogk):
    """Literal transliteration of set_g_point_90.f90:207-243 (1-based indices)."""
    n_nu = kabs.size
    K = np.r_[np.nan, kabs]
    ig, n_k = {0: 0}, 1
    for j in range(1, n_div + 1):
        ktop = K[n_nu] / np.exp((n_div - j) * (dlogk / n_div))
        il, ir = ig[n_k - 1], n_nu
        while True:
            if j == n_div:
                il = n_nu
                break
            if il >= ir - 1:
                break
            im = (il + ir) // 2
            if K[im] > ktop:
                ir = im
            else:
                il = im
        if il > ig[n_k - 1]:
            ig[n_k] = il
            if j < n_div:
                n_k += 1
    return np.array([ig[i] for i in range(n_k + 1)])


def test_g_divisions_match_fortran_binary_chop():
    rng = np.random.default_rng(7)
    k_max_grey = 0.5 * np.sqrt(TOL)
    for trial in range(60):
        n = int(rng.integers(5, 2000))
        k = np.sort([np.exp(rng.normal(0, 3, n)),
                     np.round(np.exp(rng.normal(0, 2, n)), 1),          # ties
                     np.where(rng.uniform(size=n) < .3, 0.0,
                              np.exp(rng.normal(-5, 3, n))),           # zeros
                     rng.choice([0.0, 1e-6, 1e-3, 1.0, 50.0], n)][trial % 4])
        dlogk = np.log(k[-1] / max(k[0], k_max_grey))
        for n_div in range(1, 30):
            np.testing.assert_array_equal(ckd._divisions(k, n_div, dlogk),
                                          _fortran_chop_ig(k, n_div, dlogk))


def test_transparent_band():
    gp = ckd.set_g_points(np.zeros(1000), np.ones(1000), TOL, 1.0)
    assert gp.w_k.size == 1
    np.testing.assert_array_equal(gp.k_opt, [0.0])
    np.testing.assert_array_equal(gp.w_k, [1.0])
    np.testing.assert_array_equal(gp.ig, [0, 1000])

    # And through the whole streaming fit.
    nu = np.linspace(600.0, 700.0, 500)
    p = np.array([1e2, 1e3, 1e4, 1e5])
    zero = lambda *_: np.zeros(nu.size)
    fit = ckd.fit_band(zero, 4, 1, zero, p, np.full(4, 250.0), nu, 0.2,
                       np.ones(nu.size, bool), _planck_like(nu), TOL, 1.0,
                       t_pt=np.full(4, 250.0))
    assert fit.n_k == 1
    np.testing.assert_array_equal(fit.w_k, [1.0])
    np.testing.assert_array_equal(fit.k_ref, [0.0])
    np.testing.assert_array_equal(fit.lookup, 0.0)
    assert np.isfinite(fit.errors).all()


def test_weak_band_single_term():
    max_path = 1.0
    k_max_grey = 0.5 * np.sqrt(TOL) / max_path
    rng = np.random.default_rng(1)
    k = np.sort(rng.uniform(0.1, 0.4, 10_000) * k_max_grey)
    gp = ckd.set_g_points(k, np.ones_like(k), TOL, max_path)
    assert gp.w_k.size == 1
    np.testing.assert_array_equal(gp.w_k, [1.0])
    assert k[0] <= gp.k_opt[0] <= k[-1]


# ---------------------------------------------------------------- tau1_rank

def test_tau1_rank_continuum_closed_form():
    p = np.array([1e2, 1e3, 1e4, 1e5])
    k = np.array([1e-6, 1e-3, 1.0, 50.0])
    max_path = 30.0
    rank = ckd.tau1_rank(np.tile(k, (p.size, 1)), p, max_path, continuum=True)
    np.testing.assert_allclose(rank, p.max() / np.sqrt(max_path * k), rtol=1e-14)


def test_tau1_rank_lines_constant_k():
    # k constant in p: tau = k p, so tau = max_p/max_path at p = max_p/(max_path k),
    # also when that lies below the bottom of the column (extrapolated).
    p = np.array([1e2, 1e3, 1e4, 1e5])
    k = np.array([1e-9, 1e-6, 1e-4, 1e-2, 1.0])
    max_path = 10.0
    rank = ckd.tau1_rank(np.tile(k, (p.size, 1)), p, max_path)
    np.testing.assert_allclose(rank, p.max() / (max_path * k), rtol=1e-12)


def test_tau1_rank_streams_and_stops_early():
    p = np.geomspace(1e1, 1e5, 30)
    k = np.full(100, 1.0)          # tau = 1 at 1e4 Pa for max_path = 10
    calls = []

    def spectrum(i):
        calls.append(i)
        return k

    rank = ckd.tau1_rank(spectrum, p, 10.0)
    np.testing.assert_allclose(rank, 1e4, rtol=1e-12)
    assert calls == sorted(set(calls))       # each level once, top down
    assert max(calls) < p.size - 1           # deeper levels never requested


def test_tau1_rank_requires_ascending_p():
    with pytest.raises(ValueError):
        ckd.tau1_rank(np.ones((3, 5)), np.array([1e5, 1e4, 1e3]), 1.0)


def test_mapping_with_zero_k():
    rng = np.random.default_rng(2)
    n = 2000
    nu = np.linspace(500.0, 700.0, n)
    k0 = np.exp(rng.normal(0.0, 2.0, n))
    zeros = rng.uniform(size=n) < 0.3
    k0[zeros] = 0.0
    p = np.geomspace(1e2, 1e5, 6)
    t = np.linspace(200.0, 290.0, 6)

    rank = ckd.tau1_rank(np.outer(p / 1e5, k0), p, 1.0)
    assert np.all(rank[zeros] == -1.0)
    assert np.all(rank[~zeros] > 0)

    w = ckd.mapping_weights(rank, nu, lambda nu_, T: _planck_like(nu_)(T), t, p)
    assert np.isfinite(w).all() and (w > 0).all()

    fit = ckd.fit_band(lambda ipt, igf: k0 * p[ipt] / 1e5, p.size, 1,
                       lambda ip, igf: k0 * p[ip] / 1e5, p, t, nu, 0.1,
                       np.ones(n, bool), _planck_like(nu), TOL, 1.0, t_pt=t)
    for a in (fit.w_k, fit.k_ref, fit.lookup, fit.errors):
        assert np.isfinite(a).all()
    assert abs(fit.w_k.sum() - 1.0) < 1e-12


def test_mapping_weights_nearest_level_and_normalised():
    p = np.array([1e2, 1e3, 1e4, 1e5])
    t = np.array([200.0, 220.0, 250.0, 290.0])
    nu = np.linspace(500.0, 700.0, 6)
    rank = np.array([-1.0, 90.0, 3e3, 4e3, 2e4, 5e6])
    weight = lambda nu_, T: nu_ * T
    w = ckd.mapping_weights(rank, nu, weight, t, p)
    # nearest level in log p; rank -1 goes to the bottom level (corr_k_single.f90:1327-1332)
    level = [3, 0, 1, 2, 2, 3]
    expect = [nu[i] * t[level[i]] / (nu * t[level[i]]).sum() for i in range(nu.size)]
    np.testing.assert_allclose(w, expect, rtol=1e-14)


# ---------------------------------------------------------------- fit_band

def _synthetic_band(n=4000, seed=3):
    rng = np.random.default_rng(seed)
    nu = 600.0 + 0.05 * (np.arange(n) + 0.5)
    k0 = 10.0 ** rng.uniform(0.0, 3.0, n)            # 1 to 1e3 m2/kg at p0
    return nu, k0


def test_fit_band_reproduces_lookup():
    nu, k0 = _synthetic_band()
    p0 = 1e5
    p = np.array([1e3, 3e3, 1e4, 3e4, 1e5])
    t = np.full(p.size, 250.0)
    k_of = lambda i, igf=0: k0 * p[i] / p0
    fit = ckd.fit_band(k_of, p.size, 1, k_of, p, t, nu, 0.05,
                       np.ones(nu.size, bool), _planck_like(nu), TOL, 100.0, t_pt=t)
    assert fit.lookup.shape == (fit.n_k, p.size, 1)
    assert fit.n_k > 1
    # k re-sorted at every (p, T): the k-terms increase along g.
    assert np.all(np.diff(fit.lookup[:, :, 0], axis=0) > 0)
    ratio = fit.lookup[:, :, 0] / fit.lookup[:, -1:, 0]
    np.testing.assert_allclose(ratio, np.broadcast_to(p / p0, ratio.shape), rtol=1e-6)


def test_fit_band_streams_one_spectrum_at_a_time():
    nu, k0 = _synthetic_band(n=500)
    p = np.array([1e3, 1e4, 1e5])
    t = np.array([210.0, 240.0, 280.0])
    p_pt = np.repeat(p, 2)
    t_pt = np.array([200.0, 220.0, 230.0, 250.0, 270.0, 290.0])
    seen = []

    def k_of_pt(ipt, igf):
        seen.append((ipt, igf))
        return k0 * p_pt[ipt] / 1e5 * (1.0 + igf)

    fit = ckd.fit_band(k_of_pt, 6, 2, lambda ip, igf: k0 * p[ip] / 1e5 * (1.0 + igf),
                       p, t, nu, 0.05, np.ones(nu.size, bool), _planck_like(nu),
                       TOL, 1.0, t_pt=t_pt)
    assert sorted(seen) == [(i, g) for i in range(6) for g in range(2)]
    assert fit.lookup.shape == (fit.n_k, 6, 2)


def test_fit_band_keep_mask_drops_points():
    nu, k0 = _synthetic_band(n=3000)
    keep = np.ones(nu.size, bool)
    keep[1000:1800] = False
    k_bad = k0.copy()
    k_bad[~keep] = 1e9          # would dominate the fit if not excluded
    p = np.array([1e3, 1e4, 1e5])
    t = np.full(3, 250.0)
    w = _planck_like(nu)

    full = ckd.fit_band(lambda i, g: k_bad * p[i] / 1e5, 3, 1,
                        lambda i, g: k_bad * p[i] / 1e5, p, t, nu, 0.05, keep,
                        w, TOL, 10.0, t_pt=t)
    nu_k, k_k = nu[keep], k0[keep]
    w_k = _planck_like(nu_k)
    cut = ckd.fit_band(lambda i, g: k_k * p[i] / 1e5, 3, 1,
                       lambda i, g: k_k * p[i] / 1e5, p, t, nu_k, 0.05,
                       np.ones(nu_k.size, bool), w_k, TOL, 10.0, t_pt=t)
    assert full.n_nu == keep.sum()
    np.testing.assert_array_equal(full.ig, cut.ig)
    np.testing.assert_allclose(full.w_k, cut.w_k, rtol=1e-12)
    np.testing.assert_allclose(full.lookup, cut.lookup, rtol=1e-12)


def test_self_broadening_reference_fraction():
    nu, k0 = _synthetic_band(n=3000, seed=4)
    rng = np.random.default_rng(5)
    k_alt = k0[rng.permutation(k0.size)] ** 1.7       # a different spectrum at gf = 0
    p = np.array([1e3, 1e4, 1e5])
    t = np.full(3, 250.0)
    w = _planck_like(nu)
    keep = np.ones(nu.size, bool)
    spec = {0: k_alt, 1: k0}                          # gas fractions {0, 1}

    two = ckd.fit_band(lambda i, g: spec[g] * p[i] / 1e5, 3, 2,
                       lambda i, g: spec[g] * p[i] / 1e5, p, t, nu, 0.05, keep,
                       w, TOL, 1.0, t_pt=t)
    one_gf1 = ckd.fit_band(lambda i, g: k0 * p[i] / 1e5, 3, 1,
                           lambda i, g: k0 * p[i] / 1e5, p, t, nu, 0.05, keep,
                           w, TOL, 1.0, t_pt=t)
    one_gf0 = ckd.fit_band(lambda i, g: k_alt * p[i] / 1e5, 3, 1,
                           lambda i, g: k_alt * p[i] / 1e5, p, t, nu, 0.05, keep,
                           w, TOL, 1.0, t_pt=t)
    assert not np.array_equal(one_gf0.ig, one_gf1.ig)    # the test can discriminate
    np.testing.assert_array_equal(two.ig, one_gf1.ig)
    np.testing.assert_allclose(two.w_k, one_gf1.w_k, rtol=1e-12)
    np.testing.assert_allclose(two.lookup[:, :, 1], one_gf1.lookup[:, :, 0], rtol=1e-12)


# ---------------------------------------------------------------- continua

def _continuum(nu):
    t = np.linspace(150.0, 350.0, 7)
    shape = np.exp(-((nu - nu.mean()) / 30.0) ** 2) + 0.2
    return t, (lambda i: 1e-2 * shape * (296.0 / t[i]) ** 2)


def test_continuum_fit_without_reuse():
    nu, _ = _synthetic_band(n=2000)
    t, k_of_t = _continuum(nu)
    stellar = lambda T: nu ** -2.0     # T-independent, so k(T) scales exactly
    fit = ckd.fit_band_continuum(k_of_t, t.size, t, nu, 0.05, np.ones(nu.size, bool),
                                 stellar, TOL, 1.1e3)
    assert fit.lookup.shape == (fit.n_k, t.size)
    assert abs(fit.w_k.sum() - 1.0) < 1e-12
    assert np.isfinite(fit.lookup).all() and (fit.errors < TOL).all()
    # The T dependence of the synthetic continuum is a pure factor (296/T)^2.
    ratio = fit.lookup / fit.lookup[:, :1]
    np.testing.assert_allclose(ratio, np.broadcast_to((t[0] / t) ** 2, ratio.shape),
                               rtol=1e-5)


def test_continuum_reuse_keeps_line_ig_and_weights():
    nu, k0 = _synthetic_band(n=2000)
    p = np.array([1e3, 1e4, 1e5])
    tl = np.full(3, 250.0)
    keep = np.ones(nu.size, bool)
    lines = ckd.fit_band(lambda i, g: k0 * p[i] / 1e5, 3, 1,
                         lambda i, g: k0 * p[i] / 1e5, p, tl, nu, 0.05, keep,
                         _planck_like(nu), TOL, 1.0, t_pt=tl)
    t, k_of_t = _continuum(nu)
    cont = ckd.fit_band_continuum(k_of_t, t.size, t, nu, 0.05, keep, _planck_like(nu),
                                  TOL, 1.1e3, reuse=lines)
    np.testing.assert_array_equal(cont.ig, lines.ig)
    np.testing.assert_array_equal(cont.w_k, lines.w_k)
    assert cont.lookup.shape == (lines.n_k, t.size)
    assert np.isfinite(cont.lookup).all()
    # Each lookup k comes from the continuum k re-sorted over the whole band
    # (ck_fit_k, one pressure bin) and cut at the line's ig.
    it = 4
    k = k_of_t(it)
    order = np.argsort(k, kind="stable")
    wt = _planck_like(nu)(t[it])[order]
    for j in range(lines.n_k):
        a, b = lines.ig[j], lines.ig[j + 1]
        k_opt, _ = ckd.optimal_k(k[order][a:b], wt[a:b], TOL, 1.1e3)
        assert cont.lookup[j, it] == pytest.approx(k_opt, rel=1e-12)


def test_continuum_reuse_requires_same_dnu():
    nu, k0 = _synthetic_band(n=500)
    p = np.array([1e3, 1e5])
    tl = np.full(2, 250.0)
    keep = np.ones(nu.size, bool)
    lines = ckd.fit_band(lambda i, g: k0 * p[i] / 1e5, 2, 1,
                         lambda i, g: k0 * p[i] / 1e5, p, tl, nu, 0.05, keep,
                         _planck_like(nu), TOL, 1.0, t_pt=tl)
    t, k_of_t = _continuum(nu)
    with pytest.raises(ValueError):
        ckd.fit_band_continuum(k_of_t, t.size, t, nu, 0.01, keep, _planck_like(nu),
                               TOL, 1.1e3, reuse=lines)
