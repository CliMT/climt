import numpy as np
import pytest

pytest.importorskip("climt_fv")

from climt._components.sea_ice_itd.bins import sinh_bins  # noqa: E402
from climt._components.sea_ice_itd.transport import (  # noqa: E402
    advect_thickness,
    face_rates,
    rebin,
    step_thickness_space,
)
from tests.sea_ice_itd_analytic import tw15_steady_bins, tw17_reference_bins  # noqa: E402

NONDIM = dict(n_bins=26, h0=0.04 / 1.5, ds=0.25)          # default bins in units of H_eq = 1.5 m
DAY = 86400.0


def _random_state(rng, b, ncol):
    a = rng.uniform(0, 0.04, (ncol, b.n))
    v = a * (b.edges[:-1] + rng.uniform(0, 1, (ncol, b.n)) * b.widths)
    return a, v


def _test_mode_run(b, rate, k2, dt, nsteps, a, v):
    """Test-mode stepping: dvolume = max(-v, a r(h_mean) dt), face_rate = r(edges)."""
    a, v = a[None], v[None]
    with np.errstate(divide="ignore"):
        fr = rate(b.edges)[None]
    opened_total = 0.0
    for _ in range(nsteps):
        hm = np.where(a > 0, v / np.where(a > 0, a, 1.0), b.centres)
        dvolume = np.maximum(-v, a * rate(hm) * dt)
        a, v, o = step_thickness_space(a, v, dvolume, b, k2, dt, face_rate=fr)
        opened_total += o[0]
    return a[0], v[0], opened_total


def test_rebin_moves_out_of_range_bins():
    b = sinh_bins()
    a = np.zeros((2, b.n))
    a[:, 2] = 0.1
    a[:, 5] = 0.05
    a[:, 8] = 0.2
    v = a * b.centres
    v = np.where(np.arange(b.n) == 2, a * b.centres[5], v)   # bin 2 holds bin-5 ice
    a0, v0 = a.copy(), v.copy()
    a2, v2 = rebin(a, v, b)
    np.testing.assert_array_equal(a, a0)
    np.testing.assert_array_equal(v, v0)
    assert (a2[:, 2] == 0).all() and (v2[:, 2] == 0).all()
    np.testing.assert_allclose(a2[:, 5], 0.15, rtol=1e-15)
    np.testing.assert_allclose(v2[:, 5], 0.15 * b.centres[5], rtol=1e-15)
    np.testing.assert_array_equal(a2[:, 8], a[:, 8])
    np.testing.assert_array_equal(v2[:, 8], v[:, 8])
    assert a2.sum() == pytest.approx(a.sum(), rel=1e-15)
    assert v2.sum() == pytest.approx(v.sum(), rel=1e-15)


def test_face_rates_interpolation():
    b = sinh_bins()
    dt = 3600.0
    a = np.zeros((3, b.n))
    a[:, 3] = 0.2
    a[:, 4] = 0.1
    v = a * b.centres
    f3, f4 = 1e-7, 3e-7
    dv = np.zeros_like(a)
    dv[:, 3] = f3 * 0.2 * dt
    dv[:, 4] = f4 * 0.1 * dt
    a[1, 0], v[1, 0], dv[1, 0] = 0.1, 0.1 * b.centres[0], -2e-7 * 0.1 * dt    # melting bin 0
    a[2, 0], v[2, 0], dv[2, 0] = 0.1, 0.1 * b.centres[0], +2e-7 * 0.1 * dt    # growing bin 0
    a[:, -1], v[:, -1], dv[:, -1] = 0.1, 0.1 * b.centres[-1], 1e-7 * 0.1 * dt
    fr = face_rates(a, v, dv, b, dt)
    assert fr.shape == (3, b.n + 1)
    w = (b.edges[4] - b.centres[3]) / (b.centres[4] - b.centres[3])
    np.testing.assert_allclose(fr[:, 4], f3 + w * (f4 - f3), rtol=1e-12)
    np.testing.assert_allclose(fr[:, 3], f3, rtol=1e-12)          # one-sided
    np.testing.assert_allclose(fr[:, 5], f4, rtol=1e-12)
    np.testing.assert_array_equal(fr[:, 6:b.n - 1], 0.0)            # neither neighbour filled
    np.testing.assert_array_equal(fr[0, 0:3], 0.0)
    np.testing.assert_allclose(fr[1:, 0], [-2e-7, 2e-7], rtol=1e-12)  # edge 0: f_0, signed
    np.testing.assert_allclose(fr[1:, 1], [-2e-7, 2e-7], rtol=1e-12)  # bin 0 one-sided at edge 1
    np.testing.assert_array_equal(fr[:, -1], 0.0)                   # edge N closed


def test_advect_conserves():
    rng = np.random.default_rng(0)
    b = sinh_bins()
    a, v = _random_state(rng, b, 50)
    rate = rng.uniform(-0.3, 0.3, (50, b.n + 1)) / DAY
    a0, v0 = a.copy(), v.copy()
    a2, v2, opened = advect_thickness(a, v, rate, b, 600.0)
    np.testing.assert_array_equal(a, a0)
    np.testing.assert_array_equal(v, v0)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()


def test_step_applies_dvolume_exactly():
    rng = np.random.default_rng(1)
    b = sinh_bins()
    a, v = _random_state(rng, b, 50)
    dv = v * rng.uniform(-1.0, 0.5, v.shape)
    dv = np.maximum(dv, -v)
    a2, v2, opened = step_thickness_space(a, v, dv, b, 5.625e-8, 3600.0)
    np.testing.assert_allclose(v2.sum(1), (v + dv).sum(1), rtol=1e-13)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()
    with pytest.raises(ValueError):
        step_thickness_space(a, v, -1.1 * v, b, 5.625e-8, 3600.0)


def test_edge0_growth_reaches_mechanics():
    """step_thickness_space hands the signed edge-0 rate to spread_thickness:
    growth at h = 0 suppresses the mechanics' opening, +inf closes it."""
    b = sinh_bins()
    a = np.zeros((3, b.n))
    a[:, 0], a[:, 1] = 0.3, 0.2
    v = a * b.centres
    dv = np.zeros_like(v)
    fr = np.zeros((3, b.n + 1))
    fr[1, 0], fr[2, 0] = 1e-7, np.inf
    with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
        a2, v2, opened = step_thickness_space(a, v, dv, b, 5.625e-8, 3600.0, face_rate=fr)
    assert opened[0] > opened[1] > 0.0
    assert opened[2] == 0.0
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)


def test_fast_growth_substeps():
    rng = np.random.default_rng(2)
    b = sinh_bins()
    dt = 3600.0
    a, v = _random_state(rng, b, 50)
    fast = np.arange(b.n) < 4
    dv = np.where(fast, a * 0.5 / DAY * dt, 0.0)
    a2, v2, opened = step_thickness_space(a, v, dv, b, 5.625e-8, dt)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), (v + dv).sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()
    # and the bare transport with 0.5 m/d on edges 0-4 (Courant ~ 2 at edge 1)
    rate = np.where(np.arange(b.n + 1) <= 4, 0.5 / DAY, 0.0)[None].repeat(50, 0)
    a3, v3, o3 = advect_thickness(a, v, rate, b, dt)
    np.testing.assert_allclose(a3.sum(1) + o3, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v3.sum(1), v.sum(1), rtol=1e-13)
    assert (a3 >= 0).all() and (v3 >= 0).all()
    assert a3[:, :4].sum() < a[:, :4].sum()                         # area moved to thicker bins


def test_empty_and_tiny_bins():
    b = sinh_bins()
    a = np.zeros((1, b.n))
    v = np.zeros((1, b.n))
    a[0, 1], v[0, 1] = 1e-300, 1e-301        # tiny
    a[0, 2], v[0, 2] = 0.1, 0.0              # area without volume
    a[0, 4], v[0, 4] = 0.2, 0.2 * b.centres[4]
    a[0, 6], v[0, 6] = 1e-300, 1e-301
    dv = np.where(a > 0, 0.01 * a, 0.0)
    rate = np.full((1, b.n + 1), 0.2 / DAY)
    with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
        for fn in (lambda: advect_thickness(a, v, rate, b, 3600.0),
                   lambda: advect_thickness(a, v, -rate, b, 3600.0),
                   lambda: step_thickness_space(a, v, dv, b, 5.625e-8, 3600.0),
                   lambda: step_thickness_space(a, v, -v, b, 5.625e-8, 3600.0),
                   lambda: step_thickness_space(a, v, np.zeros_like(v), b, 5.625e-8, 3600.0)):
            a2, v2, o = fn()
            assert np.isfinite(a2).all() and np.isfinite(v2).all() and np.isfinite(o).all()
            assert (a2 >= 0).all() and (v2 >= 0).all() and (o >= 0).all()
            np.testing.assert_allclose(a2.sum() + o.sum(), a.sum(), rtol=0, atol=1e-12)
    a2, v2, o = step_thickness_space(a, v, np.zeros_like(v), b, 5.625e-8, 3600.0)
    assert o[0] >= 0.1 * (1 - 1e-12)          # the volume-less bin opened
    np.testing.assert_allclose(v2.sum(), v.sum(), rtol=1e-13)


def _v2_errors(phi):
    errs, opened = [], []
    for n, ds in ((26, 0.25), (52, 0.125)):
        b = sinh_bins(n, NONDIM["h0"], ds)
        a0, v0 = tw17_reference_bins(b, phi=phi, k2=0.025, decay=2.0, t=0.0)
        a, v, o = _test_mode_run(b, lambda h: -phi + 0 * h, 0.025, 1 / 264, 264, a0, v0)
        ref, _ = tw17_reference_bins(b, phi=phi, k2=0.025, decay=2.0, t=1.0)
        errs.append(np.abs(a - ref).sum() / ref.sum())
        opened.append((o, 1 - ref.sum()))
    return errs, opened


@pytest.mark.parametrize("phi", [-0.4, 0.5])
def test_v2_growth_and_melt(phi):
    (err26, err52), opened = _v2_errors(phi)
    assert err26 < 0.05 and err52 < err26 / 1.5
    if phi > 0:
        opened_total, lost_ref = opened[0]
        assert opened_total == pytest.approx(lost_ref, rel=0.05)


def _v1_errors():
    """V1 from the TW15 steady state (Joy, 2026-12-18): it must stay there.

    From the decay = 2 start no scheme passes at t = 40, since the converged
    continuum solution is itself still 0.108 from the steady state there (the
    slowest mode decays at about k1^2 / (4 k2) = 0.023). Starting at the steady
    state tests what V1 is for: TW15's steady state is the discrete step's
    equilibrium up to a discretisation error that falls with N.
    """
    k1, k2 = 0.048, 0.025
    eps = 1.849 * k2
    errs, opened = [], []
    for n, ds in ((26, 0.25), (52, 0.125)):
        b = sinh_bins(n, NONDIM["h0"], ds)
        ref = tw15_steady_bins(b, q=1.849, H=k2 / k1)
        a, v, o = _test_mode_run(b, lambda h: eps / h - k1, k2, 0.01, 4000, ref, ref * b.centres)
        errs.append(np.abs(a / a.sum() - ref).sum())
        opened.append(o)
    return errs, opened


def test_v1_steady_state():
    (err26, err52), (opened26, opened52) = _v1_errors()
    assert err26 < 0.05 and err52 < err26 / 1.5
    assert opened26 < 0.01 and opened52 < 0.01
