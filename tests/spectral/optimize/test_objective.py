"""Errors in units of their tolerance (optimize/objective.py)."""

import dataclasses

import numpy as np
import pytest

from scripts.spectral.optimize.objective import (
    GROUPS,
    group_ratios,
    mean_ratio,
    scaled_errors,
)
from scripts.spectral.optimize.profiles import Profile
from scripts.spectral.optimize.settings import DEFAULT_TOLERANCES, Cloud, OptimizeSettings

# Twelve layers: five above 100 hPa (one of them the top layer), seven below.
P_INT = 100.0 * np.array([0, 1, 10, 30, 50, 80, 120, 200, 300, 500, 700, 850, 1000.0])


def make_settings(perturbations=None):
    if perturbations is None:
        perturbations = {"CO2": (2.0,), "O3": (0.0,)}
    return OptimizeSettings(
        profiles_search=[], profiles_held_out=[], runtime_gases=tuple(perturbations),
        axis_sets=[()], perturbations=perturbations, quadratures=[(2, None)],
        candidate_edges_cm1=None, fixed_edges_cm1=(), n_cells=2, max_gpoints=160, beam_width=10,
        cancellation_weight=0.25, tolerances=dict(DEFAULT_TOLERANCES), drop_gas_below_W_m2=0.0)


def make_profile(p_int=P_INT, T=None, gravity=9.8, cp=1004.0):
    p_mid = 0.5 * (p_int[1:] + p_int[:-1])
    if T is None:
        T = np.linspace(200.0, 290.0, p_mid.size)
    return Profile(name="a", p_mid=p_mid, p_int=p_int, T_mid=T, T_surface=290.0, vmr={},
                   gravity=gravity, heat_capacity=cp, zenith_angle=None, surface_albedo=None)


def zeros(ncol=2, nstate=3, nlev=P_INT.size):
    return np.zeros((ncol, nstate, nlev))


def scaled(error, lbl=None, profiles=None, settings=None):
    ncol = error.shape[-3]
    return scaled_errors(error, zeros(*error.shape[-3:]) if lbl is None else lbl,
                         profiles or [make_profile()] * ncol, settings or make_settings())


def test_one_watt_at_the_top_is_ratio_one():
    error = zeros()
    error[..., 0] = 1.0
    v, s = scaled(error)
    r = group_ratios(v, s)
    assert tuple(r) == GROUPS[:5]
    assert r["top"] == pytest.approx(1.0)
    assert r["forcing"] == pytest.approx(0.0)
    assert r["surface"] == r["heating below"] == r["heating above"] == 0.0
    assert mean_ratio(v, s) == pytest.approx(0.2)


def test_surface_is_the_last_interface_of_each_column():
    short = make_profile(P_INT[2:])
    error = zeros()
    error[0, :, -1] = 1.0
    error[1, :, short.p_int.size - 1] = 1.0
    error[1, :, short.p_int.size:] = np.nan
    v, s = scaled(error, profiles=[make_profile(), short])
    assert np.all(np.isfinite(v))
    assert group_ratios(v, s)["surface"] == pytest.approx(1.0)


def test_forcing_tolerance_is_relative_for_large_forcings():
    lbl, error = zeros(), zeros()
    lbl[:, 1:, [0, -1]] = 7.0
    error[:, 1:, [0, -1]] = 0.21
    v, s = scaled(error, lbl)
    assert group_ratios(v, s)["forcing"] == pytest.approx(1.0)
    assert v[..., s["forcing"]].shape == (2, 4)


def test_forcing_tolerance_is_absolute_for_small_forcings():
    error = zeros()
    error[:, 1:, [0, -1]] = 0.1
    v, s = scaled(error)
    assert group_ratios(v, s)["forcing"] == pytest.approx(1.0)


def heating_error(profile, rate):
    """Net-flux error that changes each layer's heating by ``rate`` K/day."""
    dF = rate * np.diff(profile.p_int) * profile.heat_capacity / (profile.gravity * 86400)
    return np.concatenate([[0.0], np.cumsum(dF)])


def test_heating_is_the_flux_divergence_below_and_above_100_hpa():
    p = make_profile(gravity=3.7, cp=800.0)
    rate = np.where(p.p_mid >= 1e4, 0.1, -0.2)
    error = zeros(1, 1)
    error[0, 0] = heating_error(p, rate)
    v, s = scaled(error, profiles=[p], settings=make_settings({}))
    np.testing.assert_allclose(v[0, s["heating below"]], np.ones(4), rtol=1e-12)
    np.testing.assert_allclose(v[0, s["heating above"]], -2 * np.ones(4), rtol=1e-12)


def test_heating_leaves_out_the_top_layer():
    error = zeros()
    error[..., 0] = 5.0
    v, s = scaled(error)
    assert np.all(v[..., s["heating above"]] == 0)


def test_heating_groups_are_mass_weighted():
    p = make_profile()
    below = np.flatnonzero(p.p_mid >= 1e4)          # seven layers: groups of 2, 2, 2, 1
    rate = np.zeros(p.p_mid.size)
    rate[below[0]] = 1.0
    error = zeros(1, 1)
    error[0, 0] = heating_error(p, rate)
    v, s = scaled(error, profiles=[p], settings=make_settings({}))
    dp = np.diff(p.p_int)
    assert v[0, s["heating below"]][0] == pytest.approx(
        dp[below[0]] / dp[below[:2]].sum() / 0.1)


@pytest.mark.parametrize("p_surface", [2e6, 600.0])
def test_split_is_the_coldest_level_away_from_earth_pressures(p_surface):
    p_int = p_surface * P_INT / P_INT[-1]
    T = np.full(p_int.size - 1, 250.0)
    T[3] = 150.0
    p = make_profile(p_int, T)
    error = zeros(1, 1)
    error[0, 0] = heating_error(p, np.where(p.p_mid >= p.p_mid[3], 0.1, -0.1))
    v, s = scaled(error, profiles=[p], settings=make_settings({}))
    np.testing.assert_allclose(v[0, s["heating below"]], np.ones(4), rtol=1e-10)
    np.testing.assert_allclose(v[0, s["heating above"]], -np.ones(2), rtol=1e-10)


def test_as_many_groups_as_the_shortest_side():
    short = make_profile(P_INT[2:])                 # two layers above 100 hPa besides the top one
    error = zeros()
    error[1, :, short.p_int.size:] = np.nan
    v, s = scaled(error, profiles=[make_profile(), short])
    assert s["heating above"].stop - s["heating above"].start == 2
    assert s["heating below"].stop - s["heating below"].start == 4
    assert np.all(np.isfinite(v))


def test_missing_side_and_missing_forcing_are_left_out_of_the_mean():
    p = make_profile(P_INT[6:])                     # no layer above 100 hPa
    error = zeros(1, 1, p.p_int.size)
    error[..., 0] = 1.0
    v, s = scaled(error, profiles=[p], settings=make_settings({}))
    assert tuple(s) == ("top", "surface", "heating below")
    assert np.isfinite(mean_ratio(v, s))
    assert v.shape == (1, s["heating below"].stop)


def test_scaled_errors_are_linear():
    r = np.random.default_rng(0)
    a, b, lbl = r.normal(size=(3, 2, 3, P_INT.size))
    np.testing.assert_allclose(scaled(a + b, lbl)[0], scaled(a, lbl)[0] + scaled(b, lbl)[0],
                               atol=1e-12)


def test_leading_axes_and_nan_intervals():
    r = np.random.default_rng(0)
    lbl = r.normal(size=(2, 3, P_INT.size))
    error = r.normal(size=(4, 5, 2, 3, P_INT.size))
    error[1, 2] = np.nan
    v, s = scaled(error, lbl)
    assert v.shape[:3] == (4, 5, 2)
    ratios, mean = group_ratios(v, s), mean_ratio(v, s)
    assert mean.shape == (4, 5) and np.isnan(mean[1, 2])
    one, _ = scaled(error[3, 4], lbl)
    np.testing.assert_allclose(v[3, 4], one, rtol=1e-12)
    for k, x in ratios.items():
        assert np.isnan(x[1, 2])
        assert x[3, 4] == pytest.approx(np.sqrt(np.mean(one[:, s[k]] ** 2)))
    assert mean[3, 4] == pytest.approx(np.mean([x[3, 4] for x in ratios.values()]))


def test_split_in_an_isothermal_stratosphere_is_at_its_highest_pressure():
    p_int = 2e6 * P_INT / P_INT[-1]
    T = np.full(p_int.size - 1, 250.0)
    T[:5] = 150.0                                   # layers 0 to 4 share the minimum
    p = make_profile(p_int, T)
    error = zeros(1, 1)
    error[0, 0] = heating_error(p, np.where(p.p_mid >= p.p_mid[4], 0.1, -0.1))
    v, s = scaled(error, profiles=[p], settings=make_settings({}))
    np.testing.assert_allclose(v[0, s["heating below"]], np.ones(4), rtol=1e-10)
    np.testing.assert_allclose(v[0, s["heating above"]], -np.ones(3), rtol=1e-10)


@pytest.mark.parametrize("nprofile", [1, 3])
def test_one_profile_per_column(nprofile):
    with pytest.raises(ValueError, match="profile"):
        scaled_errors(zeros(), zeros(), [make_profile()] * nprofile, make_settings())


def test_each_tolerance_is_used_for_its_own_group():
    s = make_settings()
    s.tolerances.update(flux_W_m2=2.0, forcing_W_m2=0.5, heating_K_day=0.25)
    p = make_profile()
    error = zeros(1)
    error[0, :] = heating_error(p, np.full(p.p_mid.size, 0.1))  # every state: no forcing
    error[..., 0] += 1.0                            # both ends of every state
    error[..., -1] += 1.0
    error[0, 1:, [0, -1]] += 1.0                    # forcing 1 at both ends
    v, sl = scaled(error, profiles=[p], settings=s)
    r = group_ratios(v, sl)
    assert r["top"] == pytest.approx(error[0, 0, 0] / 2.0)
    assert r["forcing"] == pytest.approx(1.0 / 0.5)
    np.testing.assert_allclose(v[0, sl["heating below"]][1:3], 0.1 / 0.25, rtol=1e-12)


def cloudy_settings(**tolerances):
    s = dataclasses.replace(make_settings(), clouds=(Cloud("low", ()), Cloud("deep", ())))
    s.tolerances.update(tolerances)
    return s


def test_cloud_group_is_the_error_of_the_flux_under_the_clouds():
    """At the top and the surface, over its tolerance, whatever the clear-sky error;
    the clear-sky groups and the forcing do not see it."""
    r = np.random.default_rng(0)
    clear, lbl = r.normal(size=(2, 2, 3, P_INT.size))
    ends = np.array([[0.5, -1.0], [2.0, 0.0]])          # (cloud, top and surface)
    cloudy = r.normal(size=(2, 2, P_INT.size))
    cloudy[..., [0, -1]] = ends
    line = np.concatenate([lbl, 100.0 + lbl[:, :2]], axis=1)
    v, s = scaled(np.concatenate([clear, cloudy], axis=1), line,
                  settings=cloudy_settings(cloudy_flux_W_m2=4.0))
    assert tuple(s) == GROUPS and GROUPS[-1] == "clouds"
    np.testing.assert_allclose(v[:, s["clouds"]], np.tile(ends.ravel() / 4.0, (2, 1)), rtol=1e-14)
    without, s0 = scaled(clear, lbl)
    np.testing.assert_array_equal(v[:, :s["clouds"].start], without)
    assert {k: x for k, x in s.items() if k != "clouds"} == s0
    ratios = group_ratios(v, s)
    assert ratios["clouds"] == pytest.approx(np.sqrt(np.mean(ends ** 2)) / 4.0)
    assert mean_ratio(v, s) == pytest.approx(
        (5 * mean_ratio(without, s0) + ratios["clouds"]) / 6)


def test_the_cloud_tolerance_scales_its_group_only():
    error = np.random.default_rng(0).normal(size=(2, 5, P_INT.size))
    one, two = (group_ratios(*scaled(error, settings=cloudy_settings(cloudy_flux_W_m2=x)))
                for x in (1.0, 2.0))
    assert two["clouds"] == pytest.approx(0.5 * one["clouds"], rel=1e-14) and one["clouds"] > 0
    assert {k: x for k, x in one.items() if k != "clouds"} == {
        k: x for k, x in two.items() if k != "clouds"}
