"""Errors of candidate bands (optimize/intervals.py), on synthetic absorption:
4 layers, 400 wavenumbers, seeded lognormal lines."""
import dataclasses

import numba
import numpy as np
import pytest

from climt._components.cork.lw.kernels import lw_transport
from scripts.spectral.cork.build import nu_grid
from scripts.spectral.cork.k_distribution import kappa_to_k_coeffs
from scripts.spectral.cork.planck_fraction import planck_flux
from scripts.spectral.data import continua
from scripts.spectral.optimize import intervals
from scripts.spectral.optimize.absorption import Absorption
from scripts.spectral.optimize.intervals import (cell_slices, gas_changes, interval_error,
                                                 interval_errors, layout_error, merge_sorted,
                                                 net_flux, prepare_column)
from scripts.spectral.optimize.profiles import Profile, gas_states
from scripts.spectral.optimize.settings import OptimizeSettings

DNU = 2.0
NU = 500.0 + DNU * np.arange(400)
EDGES = np.array([500.0, 560.0, 640.0, 650.0, 760.0, 800.0, 930.0, 1000.0, 1100.0, 1210.0, 1300.0])
N = EDGES.size - 1
LAYOUT5 = ((0, 1, 0), (1, 4, 2), (4, 5, 1), (5, 9, 2), (9, 10, 0))
P_INT = np.array([0.0, 1e4, 3e4, 6e4, 1e5])


def make_settings(gases=("H2O", "CO2", "O3"), drop=0.0, decouple=False, perturbations=None):
    if perturbations is None:
        perturbations = {g: (2.0, 0.0) for g in gases}
    return OptimizeSettings(
        profiles_search=[], profiles_held_out=[], runtime_gases=tuple(gases), axis_sets=[()],
        perturbations=perturbations, quadratures=[(2, None), (4, None), (3, (0.9, 2))],
        candidate_edges_cm1=None, fixed_edges_cm1=(), n_cells=N, max_gpoints=160, beam_width=10,
        cancellation_weight=0.25, tolerances={}, drop_gas_below_W_m2=drop,
        decouple_continuum=decouple)


def make_profile(name="a", warmer=0.0):
    return Profile(name=name, p_mid=0.5 * (P_INT[1:] + P_INT[:-1]), p_int=P_INT,
                   T_mid=np.array([210.0, 230.0, 262.0, 285.0]) + warmer, T_surface=295.0 + warmer,
                   vmr={}, gravity=9.8, heat_capacity=1004.0, zenith_angle=None,
                   surface_albedo=None)


def make_absorption(profile, gases=("H2O", "CO2", "O3"), seed=0, water=False):
    r = np.random.default_rng(seed)
    n = profile.p_mid.size
    amount = np.array([1e-5, 1e-3, 5e-3, 1e-2])
    return Absorption(
        nu=NU, gas={g: 3e-4 * r.lognormal(sigma=2.0, size=(n, NU.size)) for g in gases},
        background=1e-5 * r.lognormal(size=(n, NU.size)),
        air_mass=np.diff(profile.p_int) / profile.gravity, T=profile.T_mid, p=profile.p_mid,
        h2o_vmr=amount if water else None, h2o_mass_fraction=0.62 * amount if water else None)


@pytest.fixture
def continuum(monkeypatch):
    """MT_CKD coefficients of a visible size."""
    monkeypatch.setattr(continua, "mtckd_self_k",
                        lambda nu, T, **kw: 0.2 * (300.0 / T) ** 4 * (700.0 / nu) ** 3)
    monkeypatch.setattr(continua, "mtckd_foreign_k",
                        lambda nu, p, T, **kw: 1e-7 * p / T * nu)


def solve(tau, source, surface, w):
    """Net flux (layer + 1), top first, of bands x g-points in one solver call;
    tau (band, g, layer), source (band, layer), surface (band,), all top first."""
    nb, ng, _ = tau.shape
    up, dn = lw_transport(
        None, None, np.ascontiguousarray(tau[:, :, ::-1, None]),
        np.repeat(source[:, None, ::-1, None], ng, 1), np.repeat(surface[:, None, None], ng, 1),
        np.ones((nb, 1)), w, None)[2:]
    return (up - dn)[::-1, 0]


def direct_lbl(ab, p, states):
    out = []
    for m in states.values():
        tau = (ab.total(m) * ab.air_mass[:, None]).T[:, None, :]
        out.append(solve(tau, planck_flux(NU[:, None], p.T_mid) * DNU,
                         planck_flux(NU, p.T_surface) * DNU, np.ones((NU.size, 1))))
    return np.array(out)


def direct(ab, p, s, axis_set, stored, layout):
    """The layout's net flux (state, layer + 1), solved in one go for all its
    bands, with k(g) from the builder's own function."""
    edges = [EDGES[layout[0][0]]] + [EDGES[j] for _, j, _ in layout]
    additive = [g for g in s.runtime_gases if g not in axis_set]
    quads = [s.quadratures[q] for *_, q in layout]
    nmax = max(n for n, _ in quads)
    w = np.zeros((len(layout), nmax))

    def fit(kappa):                                 # (band, g, layer), padded with zeros
        out = np.zeros((len(layout), nmax, kappa.shape[0]))
        for b, (n, split) in enumerate(quads):
            k, wb = kappa_to_k_coeffs(kappa, NU, edges[b:b + 2], n, split)
            out[b, :n] = k[:, 0].T
            w[b, :n] = wb[0]
        return out

    masks = [(NU >= lo) & (NU < hi) for lo, hi in zip(edges[:-1], edges[1:])]
    source = np.array([(planck_flux(NU[m][:, None], p.T_mid) * DNU).sum(0) for m in masks])
    surface = np.array([(planck_flux(NU[m], p.T_surface) * DNU).sum() for m in masks])
    out = []
    for m in gas_states(s).values():
        x = {g: m.get(g, 1.0) for g in s.runtime_gases}
        cont = ab.h2o_continuum(x.get("H2O", 0.0))
        main = ab.background + sum(x[g] * ab.gas[g] for g in axis_set)
        if "H2O" in axis_set and not s.decouple_continuum:
            main = main + cont
        k = fit(main)
        for a, g in enumerate(additive):
            kg = x[g] * ab.gas[g]
            if g == "H2O" and not s.decouple_continuum:
                kg = kg + cont
            kg = fit(kg)
            for b, (i, j, _) in enumerate(layout):
                if stored[i, j, a]:
                    k[b] += kg[b]
        if s.decouple_continuum:
            for b, (i, j, _) in enumerate(layout):
                if "H2O" in axis_set or stored[i, j, additive.index("H2O")]:
                    k[b] += cont[:, masks[b]].mean(1)
        out.append(solve(k * ab.air_mass, source, surface, w))
    return np.array(out)


def test_net_flux_of_two_layers():
    tau, B, Bs = np.array([[0.3], [1.2]]), np.array([[5.0], [9.0]]), np.array([11.0])
    a, b = np.exp(-1.66 * tau[:, 0])
    up = [(11 * b + 9 * (1 - b)) * a + 5 * (1 - a), 11 * b + 9 * (1 - b), 11.0]
    down = [0.0, 5 * (1 - a), 5 * (1 - a) * b + 9 * (1 - b)]
    np.testing.assert_allclose(net_flux(tau, B, Bs)[:, 0], np.subtract(up, down), rtol=1e-14)


def test_net_flux_points_are_independent():
    r = np.random.default_rng(1)
    tau, B, Bs = r.lognormal(size=(4, 7)), r.uniform(1, 2, (4, 7)), r.uniform(2, 3, 7)
    f = net_flux(tau, B, Bs)
    assert f.shape == (5, 7)
    for m in range(7):
        np.testing.assert_array_equal(f[:, [m]], net_flux(tau[:, [m]], B[:, [m]], Bs[[m]]))


@pytest.mark.parametrize("axis_set", [(), ("H2O",), ("H2O", "CO2")])
@pytest.mark.parametrize("water, decouple, some", [(False, False, False), (True, False, False),
                                                   (True, True, False), (True, True, True),
                                                   (True, False, True)])
def test_layout_error_is_the_sum_of_its_bands(axis_set, water, decouple, some, continuum):
    p, s = make_profile(), make_settings(decouple=decouple)
    ab = make_absorption(p, water=water)
    if some:                    # a threshold that leaves each gas out of some of the bands
        col = prepare_column(p, ab, s, axis_set, EDGES)
        change = np.array([gas_changes(col, i, j) for i, j, _ in LAYOUT5])
        s = dataclasses.replace(s, drop_gas_below_W_m2=np.median(change))
    tab = interval_errors([p], [ab], s, axis_set, EDGES, 1)
    assert tab.stored.shape == (N, N + 1, 3 - len(axis_set))
    used = np.array([tab.stored[i, j] for i, j, _ in LAYOUT5])
    assert np.all(used.any(0)) and np.all(used.all(0) != some)
    lbl = direct_lbl(ab, p, gas_states(s))
    assert tab.states == list(gas_states(s))
    np.testing.assert_allclose(tab.lbl[0], lbl, atol=1e-9)
    want = direct(ab, p, s, axis_set, tab.stored, LAYOUT5) - lbl
    assert np.abs(want).max() > 0.1
    np.testing.assert_allclose(layout_error(tab, LAYOUT5)[0], want, atol=1e-9)


def test_table_shape_and_where_it_is_nan():
    p, s = make_profile(), make_settings()
    tab = interval_errors([p], [make_absorption(p)], s, ("H2O",), EDGES, 1)
    assert tab.error.shape == (N, N + 1, 3, 1, 7, 5) and tab.error.dtype == np.float64
    band = np.triu(np.ones((N, N + 1), bool), 1)
    assert np.all(np.isfinite(tab.error[band])) and np.all(np.isnan(tab.error[~band]))
    assert not tab.stored[~band].any()
    np.testing.assert_array_equal(tab.edges_cm1, EDGES)


def test_grey_band_has_no_error():
    p, s = make_profile(), make_settings()
    ab = make_absorption(p)
    ab.background[:] = 0.0
    for g in ab.gas:                                # constant in nu, different in each layer
        ab.gas[g][:] = ab.gas[g][:, :1]
    for axis_set in ((), ("H2O", "CO2")):
        tab = interval_errors([p], [ab], s, axis_set, EDGES, 1)
        assert np.nanmax(np.abs(tab.error)) < 1e-9


def test_additive_equals_axis_when_gases_absorb_in_step():
    p, s = make_profile(), make_settings(("H2O", "CO2"))
    ab = make_absorption(p, ("H2O", "CO2"))
    ab.background[:] = 0.0
    ab.gas["CO2"] = 0.3 * ab.gas["H2O"]
    axis = interval_errors([p], [ab], s, ("H2O", "CO2"), EDGES, 1)
    additive = interval_errors([p], [ab], s, ("H2O",), EDGES, 1)
    assert axis.stored.shape[-1] == 0 and np.nanmax(np.abs(axis.error)) > 0.1
    np.testing.assert_allclose(additive.error, axis.error, atol=1e-9)


@pytest.fixture
def local_ozone():
    """O3 absorbs in the third cell only."""
    p = make_profile()
    ab = make_absorption(p)
    ab.gas["O3"][:, (NU < EDGES[2]) | (NU >= EDGES[3])] = 0.0
    return p, ab


def test_gas_absent_from_interval_is_not_stored_there(local_ozone):
    p, ab = local_ozone
    tab = interval_errors([p], [ab], make_settings(drop=0.02), ("H2O", "CO2"), EDGES, 1)
    assert not tab.stored[0, 1, 0] and tab.stored[2, 3, 0]
    assert tab.stored[0, 5, 0] and not tab.stored[3, N, 0]


def test_storage_is_the_line_by_line_change_against_the_threshold(local_ozone):
    p, ab = local_ozone
    s = make_settings()
    without = [{**m, "O3": 0.0} for m in gas_states(s).values()]
    change = np.abs(direct_lbl(ab, p, gas_states(s))
                    - direct_lbl(ab, p, dict(enumerate(without)))).max()
    for drop, want in ((0.999 * change, True), (1.001 * change, False)):
        s = make_settings(drop=drop)
        tab = interval_errors([p], [ab], s, ("H2O", "CO2"), EDGES, 1)
        assert tab.stored[0, N, 0] == want
        # the choice does not depend on the quadrature
        one = interval_errors([p], [ab], dataclasses.replace(s, quadratures=[(1, None)]),
                              ("H2O", "CO2"), EDGES, 1)
        np.testing.assert_array_equal(one.stored, tab.stored)


def test_gas_needed_by_one_column_is_stored_for_all(local_ozone):
    p, ab = local_ozone
    q, no_ozone = make_profile("b", 5.0), make_absorption(make_profile("b", 5.0), seed=3)
    no_ozone.gas["O3"][:] = 0.0
    s = make_settings(drop=0.02)
    both = interval_errors([q, p], [no_ozone, ab], s, ("H2O", "CO2"), EDGES, 1)
    one = interval_errors([p], [ab], s, ("H2O", "CO2"), EDGES, 1)
    np.testing.assert_array_equal(both.stored, one.stored)
    np.testing.assert_array_equal(both.error[:, :, :, 1], one.error[:, :, :, 0])
    np.testing.assert_array_equal(both.lbl[1], one.lbl[0])


def test_given_storage_is_used_as_it_is(local_ozone):
    p, ab = local_ozone
    nothing = np.zeros((N, N + 1, 1), bool)
    tab = interval_errors([p], [ab], make_settings(), ("H2O", "CO2"), EDGES, 1, stored=nothing)
    assert not tab.stored.any()
    want = interval_errors([p], [ab], make_settings(drop=1e9), ("H2O", "CO2"), EDGES, 1)
    np.testing.assert_array_equal(tab.error, want.error)
    with pytest.raises(ValueError, match="stored"):
        interval_errors([p], [ab], make_settings(), ("H2O",), EDGES, 1, stored=nothing)


def test_layers_and_gases_without_absorption_are_finite(continuum):
    p, s = make_profile(), make_settings()
    ab = make_absorption(p, water=True)
    ab.background[:] = 0.0
    ab.gas["O3"][:] = 0.0                           # a gas with no lines
    ab.h2o_vmr[:2] = ab.h2o_mass_fraction[:2] = 0.0, 1e-73
    for k in ab.gas.values():
        k[0] = 0.0                                  # a transparent layer
    for axis_set in ((), ("H2O",), ("H2O", "CO2")):
        with np.errstate(all="raise", under="ignore"):
            tab = interval_errors([p], [ab], s, axis_set, EDGES, 1)
        assert np.all(np.isfinite(tab.error[np.triu(np.ones((N, N + 1), bool), 1)]))
        assert not tab.stored[..., -1].any()        # O3, even at a threshold of zero


def test_no_runtime_gas():
    p, s = make_profile(), make_settings(())
    tab = interval_errors([p], [make_absorption(p, ())], s, (), EDGES, 1)
    assert tab.stored.shape == (N, N + 1, 0) and tab.states == ["base"]
    assert np.all(np.isfinite(layout_error(tab, LAYOUT5)))


def test_one_interval_of_merged_cells_is_its_table_row(continuum):
    """What a search for candidate edges does: merge neighbours step by step."""
    p, s = make_profile(), make_settings(drop=1.5, decouple=True)
    ab = make_absorption(p, water=True)
    tab = interval_errors([p], [ab], s, ("H2O",), EDGES, 1)
    col = prepare_column(p, ab, s, ("H2O",), EDGES)
    k = merge_sorted(merge_sorted(col.cells[3], col.cells[4]), col.cells[5])
    for given in (k, None):
        got = interval_error(col, 3, 6, tab.stored[3, 6], given)
        np.testing.assert_array_equal(got, tab.error[3, 6, :, 0])
    np.testing.assert_array_equal(gas_changes(col, 3, 6) > 1.5, tab.stored[3, 6])
    # all additive gases, unless told otherwise
    np.testing.assert_array_equal(interval_error(col, 3, 6),
                                  interval_error(col, 3, 6, np.ones(2, bool)))
    # the cells an interval is made of do not matter
    whole = prepare_column(p, ab, s, ("H2O",), EDGES[[3, 6]])
    np.testing.assert_allclose(interval_error(whole, 0, 1, tab.stored[3, 6]),
                               tab.error[3, 6, :, 0], atol=1e-11)


def test_gas_changes_needs_the_runs_without_each_gas():
    p, ab = make_profile(), make_absorption(make_profile())
    col = prepare_column(p, ab, make_settings(), ("H2O",), EDGES, removals=False)
    with pytest.raises(ValueError, match="removals"):
        gas_changes(col, 0, 1)
    two = ("H2O", "CO2")            # no additive gas: nothing is missing
    col = prepare_column(p, make_absorption(p, two), make_settings(two), two, EDGES, removals=False)
    assert gas_changes(col, 0, 1).shape == (0,)


def test_input_check_is_public():
    p, q, s = make_profile(), make_profile("b", 5.0), make_settings()
    intervals.check_inputs([p], [make_absorption(p)], s)
    with pytest.raises(ValueError, match="b.*another column"):
        intervals.check_inputs([p, q], [make_absorption(p)] * 2, s)


def test_every_wavenumber_in_one_cell_and_binned_as_the_builder():
    nu = nu_grid(10.0, 3250.0, 0.1)
    edges = [10.0, 600.0, 667.0, 3250.0]
    s = cell_slices(nu, edges)
    for a, b, lo, hi in zip(s[:-1], s[1:], edges[:-1], edges[1:]):
        assert np.array_equal(np.flatnonzero((nu >= lo) & (nu < hi)), np.arange(a, b))


def test_edges_off_the_grid():
    s = cell_slices(np.arange(10.0), [0.5, 2.0, 2.5, 20.0])
    assert s.tolist() == [1, 2, 3, 10]


def test_empty_cell_is_an_error():
    nu = nu_grid(10.0, 20.0, 0.1)
    with pytest.raises(ValueError, match="no wavenumber.*12.01.*12.02"):
        cell_slices(nu, [10.0, 12.01, 12.02, 20.0])


def test_same_table_on_one_and_two_processes():
    ps = [make_profile("a"), make_profile("b", 5.0), make_profile("c", -5.0)]
    abs_ = [make_absorption(p, seed=i) for i, p in enumerate(ps)]
    s = make_settings(drop=1.0)
    one = interval_errors(ps, abs_, s, ("H2O",), EDGES, 1)
    two = interval_errors(ps, abs_, s, ("H2O",), EDGES, 2)
    for name in ("error", "lbl", "stored"):
        np.testing.assert_array_equal(getattr(one, name), getattr(two, name))
    assert not np.array_equal(one.lbl[0], one.lbl[1])


@pytest.mark.parametrize("jobs", [1, 2])
def test_columns_of_different_size(jobs):
    p = make_profile()
    short = dataclasses.replace(p, name="b", p_mid=p.p_mid[1:], p_int=P_INT[1:], T_mid=p.T_mid[1:])
    ab, ab_short = make_absorption(p), make_absorption(short, seed=5)
    s = make_settings(drop=1.0)
    for order in ([(p, ab), (short, ab_short)], [(short, ab_short), (p, ab)]):
        both = interval_errors([x for x, _ in order], [a for _, a in order], s, ("H2O",), EDGES, jobs)
        assert both.error.shape == (N, N + 1, 3, 2, 7, 5) and both.lbl.shape == (2, 7, 5)
        for c, (x, a) in enumerate(order):
            alone = interval_errors([x], [a], s, ("H2O",), EDGES, 1, stored=both.stored)
            size = x.p_int.size
            total = layout_error(both, LAYOUT5)
            np.testing.assert_array_equal(both.error[:, :, :, c, :, :size], alone.error[:, :, :, 0])
            np.testing.assert_array_equal(both.lbl[c, :, :size], alone.lbl[0])
            np.testing.assert_array_equal(total[c, :, :size], layout_error(alone, LAYOUT5)[0])
            assert np.all(np.isfinite(total[c, :, :size]))
            for padded in (both.error[:, :, :, c], both.lbl[c], total[c]):
                assert np.all(np.isnan(padded[..., size:]))
        first = interval_errors([p], [ab], s, ("H2O",), EDGES, 1)
        second = interval_errors([short], [ab_short], s, ("H2O",), EDGES, 1)
        np.testing.assert_array_equal(both.stored, first.stored | second.stored)


def test_columns_that_do_not_fit_together_are_errors():
    p, s = make_profile(), make_settings()
    ab = make_absorption(p)
    with pytest.raises(ValueError, match="jobs"):
        interval_errors([p], [ab], s, (), EDGES, 0)
    with pytest.raises(ValueError, match="jobs"):
        interval_errors([p], [ab], s, (), EDGES, intervals.MAX_JOBS + 1)
    with pytest.raises(ValueError, match="1 profiles and 2 absorptions"):
        interval_errors([p], [ab, ab], s, (), EDGES, 1)
    with pytest.raises(ValueError, match="b.*absorption"):
        interval_errors([p, make_profile("b", 1.0)], [ab, ab], s, (), EDGES, 1)
    other = dataclasses.replace(ab, nu=NU + 1e-3)
    with pytest.raises(ValueError, match="wavenumber"):
        interval_errors([p, p], [ab, other], s, (), EDGES, 1)
    for wrong in (dataclasses.replace(p, gravity=3.7),
                  dataclasses.replace(p, p_int=P_INT * 1.01)):
        with pytest.raises(ValueError, match="air mass"):
            interval_errors([wrong], [ab], s, (), EDGES, 1)
    for gases in (("H2O", "CO2"), ("H2O", "CO2", "O3", "CH4")):
        with pytest.raises(ValueError, match="runtime gases"):
            interval_errors([p], [make_absorption(p, gases)], s, (), EDGES, 1)


def test_one_job_runs_on_one_numba_thread_and_restores_the_setting(monkeypatch):
    seen, job = [], intervals._errors_job

    def spy(x):
        seen.append(numba.get_num_threads())
        return job(x)

    monkeypatch.setattr(intervals, "_errors_job", spy)
    before = numba.get_num_threads()
    numba.set_num_threads(numba.config.NUMBA_NUM_THREADS)
    try:
        p, s = make_profile(), make_settings()
        interval_errors([p], [make_absorption(p)], s, (), EDGES, 1)
        assert seen == [1]
        assert numba.get_num_threads() == numba.config.NUMBA_NUM_THREADS

        def fail(x):
            raise RuntimeError("stop")

        monkeypatch.setattr(intervals, "_errors_job", fail)
        with pytest.raises(RuntimeError, match="stop"):
            interval_errors([p], [make_absorption(p)], s, (), EDGES, 1)
        assert numba.get_num_threads() == numba.config.NUMBA_NUM_THREADS
    finally:
        numba.set_num_threads(before)


@pytest.mark.parametrize("layout", [(), ((0, 0, 0),), ((0, 2, 0), (3, 2, 0))])
def test_layouts_without_bands_are_errors(layout):
    p, s = make_profile(), make_settings()
    tab = interval_errors([p], [make_absorption(p)], s, (), EDGES, 1)
    with pytest.raises(ValueError, match="layout|band"):
        layout_error(tab, layout)


@pytest.mark.parametrize("band", [(-1, 2, 0), (2, N + 1, 0), (3, 3, 0)])
def test_layout_error_rejects_a_band_outside_the_cells(band):
    p, s = make_profile(), make_settings(())
    tab = interval_errors([p], [make_absorption(p, ())], s, (), EDGES, 1)
    with pytest.raises(ValueError, match="band from cell"):
        layout_error(tab, (band,))
