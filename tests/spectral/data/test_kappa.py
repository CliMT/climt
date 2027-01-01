"""CORK's kappa grid on the shared line-by-line engine (data/kappa.py).

The line lists and the MT_CKD coefficients are faked throughout: no test
touches the network or a cache. hapi (PyPI ``hitran-api``) supplies the
partition sums and masses that ``lines.adjust_lines`` uses.
"""
import hapi  # noqa: F401  (required: any CORK build needs hapi's partition sums)
import numpy as np
import pytest

from scripts.spectral.data import continua, kappa, lbl, lines
from scripts.spectral.data.kappa import LineSettings

# g mol-1, the values kappa.py weights by (as CORK's CIA conversion uses).
M = {"CO2": 44.01, "H2O": 18.015, "air": 28.97, "N2": 28.014}
MOL_ID = {"H2O": 1, "CO2": 2}
# Lines in the middle of a 1 cm-1 window: every line's core window (at least
# +-0.5 cm-1, widened to coarse nodes) spans the whole window, where the
# engine's two-grid sum is exact, so it equals the brute-force sum.
CENTRES = {"CO2": [1000.450, 1000.475, 1000.500, 1000.525, 1000.550],
           "H2O": [1000.460, 1000.480, 1000.510, 1000.530, 1000.540]}

T_GRID = np.array([220.0, 290.0])
P_GRID = np.array([1.0e4, 1.0e5])
# dnu = 1/64 cm-1: every grid point is exact in binary, so nu0 + i * dnu is
# the same grid however the spacing is recovered from the array.
DNU = 1.0 / 64.0
NU = 1000.0 + DNU * np.arange(50)         # 2T x 2p x 50 nu
NU_1CM = 1000.0 + DNU * np.arange(65)     # a 1 cm-1 window

CO2 = LineSettings(cutoff_cm1=100.0, chi_factor=None, subtract_cutoff=False,
                   isotopologues="all", sha256=None)
H2O = LineSettings(cutoff_cm1=25.0, chi_factor=None, subtract_cutoff=True,
                   isotopologues="all", sha256=None)


def _fake_lines(gas):
    nu = np.asarray(CENTRES[gas])
    n = nu.size
    return lines.LineList(
        nu=nu, S296=np.linspace(1.0, 3.0, n) * 1e-20, elower=np.linspace(0.0, 500.0, n),
        gamma_air=np.full(n, 0.07), gamma_self=np.full(n, 0.09), n_air=np.full(n, 0.75),
        mol_id=np.full(n, MOL_ID[gas], dtype=np.int64), iso_id=np.ones(n, dtype=np.int64))


@pytest.fixture
def fake_lines(monkeypatch):
    """lines.load_lines returns 5 fixed lines per gas; the calls are recorded."""
    calls = []

    def load(gas, nu_min, nu_max, source="hitran", *, isotopologues="all", sha256=None):
        calls.append(dict(gas=gas, nu_min=nu_min, nu_max=nu_max, source=source,
                          isotopologues=isotopologues, sha256=sha256))
        return _fake_lines(gas.upper())
    monkeypatch.setattr(lines, "load_lines", load)
    return calls


def _k_self(nu, T, closure=False, path=None):
    return 1e-3 * (300.0 / T) * (1.0 + 1e-3 * (np.asarray(nu) - 1000.0))


def _k_foreign(nu, p, T, closure=False, path=None):
    return 1e-9 * p / T * np.ones_like(np.asarray(nu, dtype=float))


@pytest.fixture
def fake_mtckd(monkeypatch):
    monkeypatch.setattr(continua, "mtckd_self_k", _k_self)
    monkeypatch.setattr(continua, "mtckd_foreign_k", _k_foreign)


def _gas_k(gas, T, p, f, settings, brute=False, nu=NU):
    """Line k of ``gas`` per kg of that gas, straight from the engine."""
    adj = lines.adjust_lines(_fake_lines(gas), T, p, f)
    k = lbl.absorption(nu[0], DNU, nu.size, adj, settings.cutoff_cm1, T=T,
                       chi_factor=settings.chi_factor,
                       subtract_cutoff=settings.subtract_cutoff, brute=brute)
    return np.maximum(k, 0.0)


def _mtckd_k(T, p, x):
    """MT_CKD per kg of H2O: self at the H2O density, foreign at the rest."""
    rho_h2o = x * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
    return _k_self(NU, T) * rho_h2o + _k_foreign(NU, p, T) * (1.0 - x)


def test_shape_contract(fake_lines, fake_mtckd):
    common = dict(background_gas="air", T_grid=T_GRID, p_grid=P_GRID, nu_grid=NU)
    k = kappa.kappa_grid(composition={"CO2": 4e-4}, lines={"CO2": CO2}, **common)
    assert k.shape == (2, 2, 50)
    k = kappa.kappa_grid(composition={"CO2": 4e-4}, lines={"CO2": CO2, "H2O": H2O},
                         h2o_vmr_grid=np.array([1e-4, 1e-3, 1e-2]), **common)
    assert k.shape == (2, 2, 3, 50)
    k = kappa.kappa_grid(composition={}, lines={"CO2": CO2, "H2O": H2O},
                         h2o_vmr_grid=np.array([1e-4, 1e-3, 1e-2]),
                         co2_vmr_grid=np.array([1e-4, 1e-3]), **common)
    assert k.shape == (2, 2, 3, 2, 50)
    assert k.dtype == np.float64 and np.all(np.isfinite(k)) and np.all(k >= 0.0)


def test_mass_fraction_weighting(fake_lines):
    x = 0.1
    k = kappa.kappa_grid(composition={"CO2": x}, background_gas="air", T_grid=T_GRID,
                         p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2}, mtckd=False)
    q = x * M["CO2"] / (x * M["CO2"] + (1.0 - x) * M["air"])
    for iT, T in enumerate(T_GRID):
        for iP, p in enumerate(P_GRID):
            want = _gas_k("CO2", T, p, x, CO2) * q   # self-broadened at its VMR
            np.testing.assert_allclose(k[iT, iP], want, rtol=1e-12, atol=0.0)


def test_matches_brute_lbl(fake_lines):
    x = 4e-4
    k = kappa.kappa_grid(composition={"CO2": x}, background_gas="air", T_grid=T_GRID,
                         p_grid=P_GRID, nu_grid=NU_1CM, lines={"CO2": CO2}, mtckd=False)
    q = x * M["CO2"] / (x * M["CO2"] + (1.0 - x) * M["air"])
    for iT, T in enumerate(T_GRID):
        for iP, p in enumerate(P_GRID):
            brute = _gas_k("CO2", T, p, x, CO2, brute=True, nu=NU_1CM) * q
            assert brute.min() > 0.0
            np.testing.assert_allclose(k[iT, iP], brute, rtol=1e-10, atol=0.0)


def test_h2o_axis_self_broadening_and_mtckd(fake_lines, fake_mtckd):
    """At H2O node x: H2O lines self-broadened by x, MT_CKD self at x p and
    foreign at (1 - x) p, every gas weighted by its mass fraction at that node."""
    xs = np.array([1e-3, 3e-2])
    co2 = 4e-4
    k = kappa.kappa_grid(composition={"CO2": co2}, background_gas="N2", T_grid=T_GRID,
                         p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2, "H2O": H2O},
                         h2o_vmr_grid=xs)
    for iX, x in enumerate(xs):
        m_mix = co2 * M["CO2"] + x * M["H2O"] + (1.0 - co2 - x) * M["N2"]
        for iT, T in enumerate(T_GRID):
            for iP, p in enumerate(P_GRID):
                want = (co2 * M["CO2"] / m_mix * _gas_k("CO2", T, p, co2, CO2)
                        + x * M["H2O"] / m_mix * (_gas_k("H2O", T, p, x, H2O)
                                                  + _mtckd_k(T, p, x)))
                np.testing.assert_allclose(k[iT, iP, iX], want, rtol=1e-12, atol=0.0)


def test_co2_axis_self_broadened_at_node(fake_lines):
    xs, cs = np.array([1e-3]), np.array([1e-4, 1e-2])
    k = kappa.kappa_grid(composition={}, background_gas="air", T_grid=T_GRID,
                         p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2, "H2O": H2O},
                         h2o_vmr_grid=xs, co2_vmr_grid=cs, mtckd=False)
    x = xs[0]
    for iC, c in enumerate(cs):
        m_mix = c * M["CO2"] + x * M["H2O"] + (1.0 - c - x) * M["air"]
        for iT, T in enumerate(T_GRID):
            for iP, p in enumerate(P_GRID):
                # mtckd=False: H2O lines keep their value at the cut-off as
                # the settings ask (subtract_cutoff=True here).
                want = (c * M["CO2"] / m_mix * _gas_k("CO2", T, p, c, CO2)
                        + x * M["H2O"] / m_mix * _gas_k("H2O", T, p, x, H2O))
                np.testing.assert_allclose(k[iT, iP, 0, iC], want, rtol=1e-12, atol=0.0)


def test_node_over_one_drops_the_background(fake_lines, fake_mtckd):
    """Earth's grids put X_H2O = 1 beside X_CO2 up to 1e-2. At such a node the
    absorbers' VMRs sum past 1: the background is absent and the VMRs weight
    only in ratio, so the mass fractions are v M / sum(v M) and sum to 1. The
    broadening and MT_CKD still see the VMRs as given."""
    xs, cs = np.array([1.0]), np.array([1e-2])
    k = kappa.kappa_grid(composition={}, background_gas="air", T_grid=T_GRID,
                         p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2, "H2O": H2O},
                         h2o_vmr_grid=xs, co2_vmr_grid=cs)
    x, c = 1.0, 1e-2
    vm = x * M["H2O"] + c * M["CO2"]
    for iT, T in enumerate(T_GRID):
        for iP, p in enumerate(P_GRID):
            want = (c * M["CO2"] / vm * _gas_k("CO2", T, p, c, CO2)
                    + x * M["H2O"] / vm * (_gas_k("H2O", T, p, x, H2O) + _mtckd_k(T, p, x)))
            np.testing.assert_allclose(k[iT, iP, 0, 0], want, rtol=1e-12, atol=0.0)


def test_composition_over_one_is_refused(fake_lines):
    with pytest.raises(ValueError, match=r"composition.*sum"):
        kappa.kappa_grid(composition={"CO2": 0.9, "CH4": 0.2}, background_gas="N2",
                         T_grid=T_GRID, p_grid=P_GRID, nu_grid=NU,
                         lines={"CO2": CO2, "CH4": CO2}, mtckd=False)


def test_decoupled_sums(fake_lines, fake_mtckd):
    kw = dict(composition={"CO2": 4e-4}, background_gas="air", T_grid=T_GRID,
              p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2, "H2O": H2O},
              h2o_vmr_grid=np.array([1e-4, 1e-2]))
    coupled = kappa.kappa_grid(**kw)
    k_lines, k_cont = kappa.kappa_grid(**kw, decouple_continuum=True)
    assert k_lines.shape == k_cont.shape == coupled.shape
    assert np.all(k_cont >= 0.0) and k_cont.max() > 0.0
    np.testing.assert_allclose(k_lines + k_cont, coupled, rtol=1e-12, atol=0.0)

    # With a CO2 axis the continuum has none (the table stores it per H2O
    # node only); it is the one sampled without the CO2 axis.
    kw2 = dict(kw, composition={}, co2_vmr_grid=np.array([1e-4, 1e-3]))
    k_lines, k_cont = kappa.kappa_grid(**kw2, decouple_continuum=True)
    assert k_lines.shape == (2, 2, 2, 2, 50) and k_cont.shape == (2, 2, 2, 50)
    no_co2 = dict(kw, composition={}, lines={"H2O": H2O})
    want_lines, want_cont = kappa.kappa_grid(**no_co2, decouple_continuum=True)
    np.testing.assert_allclose(k_cont, want_cont, rtol=1e-12, atol=0.0)


def test_lines_loaded_once_per_gas_over_grid_plus_cutoff(fake_lines, fake_mtckd):
    pinned = CO2._replace(isotopologues=[1, 2], sha256="ab" * 32)
    kappa.kappa_grid(composition={"CO2": 4e-4}, background_gas="air", T_grid=T_GRID,
                     p_grid=P_GRID, nu_grid=NU, lines={"CO2": pinned, "H2O": H2O},
                     h2o_vmr_grid=np.array([1e-4, 1e-2]))
    by_gas = {c["gas"]: c for c in fake_lines}
    assert len(fake_lines) == 2 and set(by_gas) == {"CO2", "H2O"}
    assert by_gas["CO2"] == dict(gas="CO2", nu_min=NU[0] - 100.0, nu_max=NU[-1] + 100.0,
                                 source="hitran", isotopologues=[1, 2], sha256="ab" * 32)
    assert by_gas["H2O"]["nu_min"] == NU[0] - 25.0
    assert by_gas["H2O"]["nu_max"] == NU[-1] + 25.0


@pytest.mark.parametrize("change, match", [
    (dict(lines={}), r"CO2.*no line settings"),
    (dict(lines={"CO2": CO2, "CH4": CO2}), r"CH4.*not an absorber"),
    (dict(co2_vmr_grid=np.array([1e-4])), r"co2_vmr_grid.*h2o_vmr_grid"),
    (dict(nu_grid=np.array([1000.0, 1000.1, 1000.3])), r"uniform"),
    (dict(h2o_vmr_grid=np.array([1e-3]), lines={"CO2": CO2, "H2O": H2O},
          composition={"CO2": 4e-4, "H2O": 1e-3}), r"H2O.*composition.*h2o_vmr_grid"),
    (dict(decouple_continuum=True), r"decouple_continuum"),
    (dict(composition={"XX": 1e-3}, lines={"XX": CO2}), r"XX"),
])
def test_bad_arguments(fake_lines, change, match):
    kw = dict(composition={"CO2": 4e-4}, background_gas="air", T_grid=T_GRID,
              p_grid=P_GRID, nu_grid=NU, lines={"CO2": CO2})
    with pytest.raises(ValueError, match=match):
        kappa.kappa_grid(**{**kw, **change})


def test_line_range_starts_at_zero(fake_lines):
    """Lines are requested from 0 cm-1 when the grid minus the cut-off would
    go below it (no line has a negative centre; HITRANonline needs numin >= 0)."""
    nu = 10.0 + DNU * np.arange(50)
    kappa.kappa_grid(composition={"CO2": 4e-4}, background_gas="air", T_grid=T_GRID,
                     p_grid=P_GRID, nu_grid=nu, lines={"CO2": CO2}, mtckd=False)
    assert fake_lines[0]["nu_min"] == 0.0
    assert fake_lines[0]["nu_max"] == nu[-1] + 100.0


@pytest.mark.parametrize("dnu, step", [(0.5, 1), (0.1, 2), (0.05, 4), (0.02, 10), (0.01, 20), (0.001, 20)])
def test_wings_are_computed_every_fifth_of_a_wavenumber(dnu, step):
    assert kappa.wing_step(dnu) == step


@pytest.mark.parametrize("gas, settings", [("CO2", CO2), ("H2O", H2O)])
def test_absorption_between_lines_on_the_recipes_grid(gas, settings):
    """At 0.1 cm-1, the spacing of the CORK recipes, and 200 hPa, near and far from a line: within 5 %, just
    outside the core. With the kernel's default step it was up to 67 % off (climt issue 299)."""
    nu, T, p, f = 980.0 + 0.1 * np.arange(401), 220.0, 2.0e4, 4.0e-4
    lines_of_gas = _fake_lines(gas)
    exact, default = (lbl.absorption(nu[0], 0.1, nu.size, lines.adjust_lines(lines_of_gas, T, p, f),
                                     settings.cutoff_cm1, T=T, subtract_cutoff=settings.subtract_cutoff, **kw)
                      for kw in ({"brute": True}, {}))
    k = kappa.line_k(lines_of_gas, settings, nu[0], 0.1, nu.size, T, p, f)
    np.testing.assert_allclose(k, exact, rtol=0.05)
    assert np.max(np.abs(default / exact - 1.0)) > 0.6
