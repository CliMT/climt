import numpy as np
import pytest
from pytest import approx

from climt._components.sea_ice_itd.params import SeaIceParameters
from climt._components.sea_ice_itd.surface_coupling import (
    net_downward_fluxes, split_shortwave, bin_albedos, broadband_albedo)
from climt._components.sea_ice_itd.thermodynamics import (
    conductance, surface_temperature_and_melt, ice_and_snow_change)

P = SeaIceParameters()
RHO_LF = P.liquid_water_density * P.latent_heat_of_fusion


def test_albedo_limits():
    p = SeaIceParameters()
    assert bin_albedos(np.array([[1e-9]]), np.array([[0.0]]), p) == approx((0.07, 0.07))
    assert bin_albedos(np.array([[10.0]]), np.array([[0.0]]), p) == approx((0.65, 0.31), abs=1e-6)
    assert bin_albedos(np.array([[10.0]]), np.array([[0.05]]), p) == approx((0.95, 0.56))
    assert bin_albedos(np.array([[10.0]]), np.array([[0.025]]), p) == approx((0.80, 0.435), abs=1e-6)
    v, n = bin_albedos(np.array([[10.0]]), np.array([[0.025]]), p)
    assert broadband_albedo(v, n, p) == approx(0.49 * 0.80 + 0.51 * 0.435)


def test_tmw23_albedo_option():
    p = SeaIceParameters(albedo_scheme="tmw23")
    # The TMW23 eq. 15 formula as given in the brief: at h -> 0, tanh(0) = 0, so the
    # mean of 0.07 and 0.68 (the brief's test comment said 0.07; see the task report).
    assert bin_albedos(np.array([[1e-12]]), np.array([[0.0]]), p) == approx((0.375, 0.375))
    expect = 0.375 - 0.305 * np.tanh(-1.0)
    assert bin_albedos(np.array([[0.67]]), np.array([[0.0]]), p) == approx((expect, expect))
    assert bin_albedos(np.array([[10.0]]), np.array([[0.05]]), p) == approx((0.95, 0.56))


def _random_fractions(rng, ncol, k):
    f = rng.uniform(0, 1, (ncol, k))
    return f / f.sum(1, keepdims=True)


def test_split_shortwave_exact():
    rng = np.random.default_rng(1)
    f = _random_fractions(rng, 100, 6)
    alb = np.concatenate([np.full((100, 1), 0.07), rng.uniform(0.3, 0.95, (100, 5))], 1)
    s = rng.uniform(0, 400, 100)
    sk = split_shortwave(s, f, alb)
    np.testing.assert_allclose((f * sk).sum(1), s, rtol=1e-12, atol=1e-12)
    assert (sk[:, 0] >= sk[:, 1:].max(1)).all()
    net, sw = net_downward_fluxes(300.0, 100.0, 250.0, 300.0, 20.0, 30.0)
    assert sw == 200.0 and net == 100.0


def test_split_shortwave_edge_cases():
    f = np.array([[0.2, 0.3, 0.5], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    alb = np.array([[0.07, 0.5, 0.8], [0.07, 0.95, 0.6], [0.07, 0.6, 0.6]])
    assert (split_shortwave(np.zeros(3), f, alb) == 0).all()
    s = np.array([100.0, 100.0, 50.0])
    sk = split_shortwave(s, f, alb)
    assert np.isfinite(sk).all()
    assert sk[1, 1] == approx(100.0, rel=1e-14)           # all snow: absorbed = S exactly
    np.testing.assert_allclose((f * sk).sum(1), s, rtol=1e-13)


def _surface_case(rng, n=50, nb=4):
    h = rng.uniform(0.05, 4, (n, nb))
    hs = rng.uniform(0, 0.3, (n, nb))
    k = conductance(h, hs, P)
    sn = rng.uniform(0, 300, (n, nb))
    r = rng.uniform(-150, 50, (n, 1))
    d = rng.uniform(5, 30, (n, 1))
    tref = rng.uniform(230, 280, (n, 1))
    q = RHO_LF * rng.uniform(0, 1e-7, (n, 1))
    return sn, r, d, tref, k, q


def test_surface_balance_closes():
    rng = np.random.default_rng(2)
    sn, r, d, tref, k, q = _surface_case(rng)
    t, m = surface_temperature_and_melt(sn, r, d, tref, k, q, P)
    bal = sn + r + d * (tref - t) + q + k * (P.freezing_temperature - t)
    below = t < P.melting_temperature
    assert below.any() and (~below).any()
    np.testing.assert_allclose(bal[below], 0, atol=1e-9)
    assert (m[below] == 0).all()
    np.testing.assert_allclose(bal[~below], m[~below], atol=1e-9)
    assert (m >= 0).all() and (t <= P.melting_temperature).all()


def test_thin_ice_surface_near_freezing():
    k = conductance(np.array([[0.01]]), np.array([[0.0]]), P)
    t, m = surface_temperature_and_melt(np.zeros((1, 1)), np.array([[-100.0]]),
                                        np.array([[3.5]]), np.array([[240.0]]), k,
                                        np.zeros((1, 1)), P)   # D = 4σT³, radiative only
    assert abs(t[0, 0] - P.freezing_temperature) < 1.0 and m[0, 0] == 0


def _energy(v, vs):
    return -P.latent_heat_of_fusion * (P.ice_density * v.sum(1) + P.snow_density * vs)


def test_thermo_energy_exact():
    rng = np.random.default_rng(3)
    n, nb, dt = 200, 5, 3600.0
    a = rng.uniform(0, 0.2, (n, nb))
    a[rng.uniform(size=(n, nb)) < 0.15] = 0.0
    a[:5, 0] = 1e-14                                      # 0 < a < minimum_area: full melt
    h = rng.uniform(0, 3, (n, nb))
    h[5:20, 1] = rng.uniform(0, 2e-3, 15)                 # near minimum_thickness
    v = a * h
    v[:20, 2] = a[:20, 2] * 0.02                          # thin bins for the melt cap
    A = 1 - a.sum(1)
    vs = rng.uniform(0, 0.3, n) * (1 - A)
    hs = vs / (1 - A)
    k = conductance(np.where(a > 0, v / np.where(a > 0, a, 1), 0), hs[:, None] + 0 * a, P)
    sn = rng.uniform(0, 300, (n, nb))
    sn[:20, 2] = 3000.0                                   # strong melt: hits the cap
    r = rng.uniform(-150, 100, (n, 1))
    d = rng.uniform(5, 30, (n, 1))
    tref = rng.uniform(240, 285, (n, 1))
    s_liq = rng.uniform(0, 2e-7, n)
    s_frz = rng.uniform(0, 2e-7, n)
    fb = rng.uniform(-5, 60, n)
    t, m = surface_temperature_and_melt(sn, r, d, tref, k, (RHO_LF * s_liq)[:, None], P)
    args = (a.copy(), v.copy(), vs.copy(), A.copy(), k.copy(), t.copy(), m.copy(), fb.copy())
    ch = ice_and_snow_change(a, v, vs, A, k, t, m, fb, s_liq, s_frz, P, dt)
    for x, y in zip(args, (a, v, vs, A, k, t, m, fb)):
        assert np.array_equal(x, y)                       # inputs untouched
    v2 = v + ch.dvolume
    assert (v2 >= -1e-15).all() and (ch.snow_volume >= 0).all()
    fn = sn + r + d * (tref - t)
    lhs = (a * (fn + fb[:, None])).sum(1) - RHO_LF * s_frz * (1 - A)
    rhs = (_energy(v2, ch.snow_volume) - _energy(v, vs)) / dt + ch.heat_to_ocean
    np.testing.assert_allclose(lhs - rhs, 0, atol=1e-6)
    gone = (a > 0) & (a < P.minimum_area)
    h2 = np.where(a > 0, v2 / np.where(a > 0, a, 1), 0)
    assert ((h2 == 0) | (h2 >= P.minimum_thickness)).all()
    assert (v2[gone] == 0).all() and gone.sum() >= 5
    assert (thin_gone := (a >= P.minimum_area) & (v2 == 0) & (v > 0)).sum() > 0
    assert (ch.heat_to_ocean > 0).any() and (ch.heat_to_ocean < 0).any()   # cap and full melt


def test_melt_cap_returns_heat():
    dt = 86400.0          # 1 h of 500 W/m2 melts only 6 mm, so a day is used
    a = np.array([[0.5]]); v = a * 0.02
    k = conductance(np.array([[0.02]]), np.zeros((1, 1)), P)
    t = np.full((1, 1), P.melting_temperature)
    m = np.array([[500.0]])
    fb = np.zeros(1)
    basal = 0.5 * k[0, 0] * (P.freezing_temperature - P.melting_temperature)   # W/m2, < 0
    ch = ice_and_snow_change(a, v, np.zeros(1), np.array([0.5]), k, t, m, fb,
                             np.zeros(1), np.zeros(1), P, dt)
    assert ch.dvolume[0, 0] == -v[0, 0]
    excess = 0.5 * 500.0 - basal - P.ice_density * P.latent_heat_of_fusion * v[0, 0] / dt
    assert excess > 0
    assert ch.heat_to_ocean[0] == approx(excess, rel=1e-12)


def test_snow_melts_before_ice():
    dt = 3600.0
    a = np.array([[1.0]]); v = a * 2.0
    t = np.full((1, 1), P.melting_temperature)
    k = conductance(np.array([[2.0]]), np.array([[0.2]]), P)
    fb = (k * (P.freezing_temperature - P.melting_temperature))[:, 0]   # basal balance: no growth
    ch = ice_and_snow_change(a, v, np.array([0.2]), np.array([0.0]), k, t,
                             np.array([[100.0]]), fb, np.zeros(1), np.zeros(1), P, dt)
    assert ch.dvolume[0, 0] == approx(0.0, abs=1e-15)
    assert ch.snow_volume[0] == approx(0.2 - 100 * dt / (P.snow_density * P.latent_heat_of_fusion))
    assert ch.heat_to_ocean[0] == approx(0.0, abs=1e-12)


def test_frozen_snowfall_releases_no_heat():
    dt = 3600.0
    s = 1e-7
    a = np.array([[0.8]]); v = a * 1.0; A = np.array([0.2])
    k = conductance(np.array([[1.0]]), np.array([[0.1]]), P)
    args = (np.zeros((1, 1)), np.array([[-80.0]]), np.array([[15.0]]), np.array([[250.0]]), k)
    t_liq, _ = surface_temperature_and_melt(*args, np.array([[RHO_LF * s]]), P)
    t_frz, _ = surface_temperature_and_melt(*args, np.zeros((1, 1)), P)
    assert t_frz[0, 0] < t_liq[0, 0]
    common = (a, v, np.array([0.08]), A, k)
    c_liq = ice_and_snow_change(*common, t_liq, np.zeros((1, 1)), np.zeros(1),
                                np.array([s]), np.zeros(1), P, dt)
    c_frz = ice_and_snow_change(*common, t_frz, np.zeros((1, 1)), np.zeros(1),
                                np.zeros(1), np.array([s]), P, dt)
    added = P.liquid_water_density / P.snow_density * s * 0.8 * dt
    assert c_liq.snow_volume[0] == approx(0.08 + added, rel=1e-14)
    assert c_frz.snow_volume[0] == approx(0.08 + added, rel=1e-14)

