"""Line data (lines.py) and the two-grid line-by-line kernel (lbl.py), on
seeded synthetic line lists.

Every accuracy test compares the two-grid sum with the brute-force sum of the
same line kernel on the same fine grid.
"""
import numpy as np
import pytest

pytest.importorskip("hapi")

from climt.lbl import kernel, lines  # noqa: E402
from tests.lbl.conftest import write_synthetic_par  # noqa: E402

# Synthetic line lists (seeded; no network): dense enough that the two-grid and
# brute-force sums are tested over many overlapping lines, with HITRAN-like
# widths (H2O broad enough that Lorentz cores at 10 bar pass the cut-off).
_SYNTH = {"co2": (2, 500.0, 900.0, 0.07, (1, 2, 3)),
          "h2o": (1, 250.0, 450.0, 0.10, (1, 2))}


@pytest.fixture(scope="module", autouse=True)
def _synthetic_lines(tmp_path_factory):
    d = tmp_path_factory.mktemp("lines")
    for gas, (mol, lo, hi, ga, isos) in _SYNTH.items():
        write_synthetic_par(d / f"{gas}.par", mol, lo, hi, per_cm1=20.0, gamma_air=ga,
                            isos=isos)
    _PAR.update({g: str(d / f"{g}.par") for g in _SYNTH})


_PAR = {}


def _load(gas, lo, hi):
    return lines.load_lines(gas, lo, hi, _PAR[gas])

N_A = 6.02214076e23
DNU = 1e-3


def _absorption(gas, b0, b1, cutoff, p, T, gf, **kw):
    ll = _load(gas, b0 - cutoff, b1 + cutoff)
    adj = lines.adjust_lines(ll, T, p, gf)
    n = int(round((b1 - b0) / DNU))
    two = kernel.absorption(b0 + 0.5 * DNU, DNU, n, adj, cutoff, T=T, **kw)
    brute = kernel.absorption(b0 + 0.5 * DNU, DNU, n, adj, cutoff, T=T, brute=True, **kw)
    return two, brute


def _band_transmission(k, u):
    return np.mean(np.exp(-k * u))


@pytest.mark.parametrize("p", [1e5, 10.0])
def test_twogrid_matches_brute(p):
    two, brute = _absorption("co2", 640.0, 700.0, 25.0, p, 250.0, 1.0)
    rel = np.abs(two - brute) / np.maximum(brute, 1e-300)
    print(f"p={p}: rel err median {np.median(rel):.2e} p99 {np.percentile(rel, 99):.2e} "
          f"max {rel.max():.2e}")
    assert np.percentile(rel, 99) < 2e-3
    for u in (1e-3, 1e-1, 10.0):
        dt = abs(_band_transmission(two, u) - _band_transmission(brute, u))
        print(f"  u={u:g}: |dT|={dt:.2e}")
        assert dt < 1e-5


@pytest.mark.parametrize("subtract_cutoff", [False, True])
def test_twogrid_high_pressure(subtract_cutoff):
    p, T = 1e6, 300.0
    ll = _load("h2o", 300.0 - 25.0, 400.0 + 25.0)
    adj = lines.adjust_lines(ll, T, p, 0.0)
    # The case the kernel must survive: Lorentz cores broader than the cut-off.
    assert np.max(30.0 * adj[2]) > 25.0
    two, brute = _absorption("h2o", 300.0, 400.0, 25.0, p, T, 0.0,
                             subtract_cutoff=subtract_cutoff)
    assert np.all(np.isfinite(two))
    if not subtract_cutoff:
        assert two.min() >= 0.0
    rel = np.abs(two - brute) / np.maximum(brute, 1e-300)
    print(f"subtract={subtract_cutoff}: min k {two.min():.3e}, rel err p99 "
          f"{np.percentile(rel, 99):.2e} max {rel.max():.2e}")
    for u in (1e-3, 1e-1, 10.0):
        dt = abs(_band_transmission(two, u) - _band_transmission(brute, u))
        print(f"  u={u:g}: |dT|={dt:.2e}")
        assert dt < 1e-5


@pytest.mark.parametrize("subtract_cutoff", [False, True])
@pytest.mark.parametrize("chi", [None, "co2_perrin_hartmann_1989"])
def test_cores_wider_than_cutoff_are_exact(subtract_cutoff, chi):
    # Synthetic lines with 30*(alpha_L + alpha_D) > cutoff: every core window is
    # clamped to the cut-off, so the two-grid sum is the exact sum (round-off only).
    lc = np.array([500.0, 503.0123, 510.0])
    aL = np.array([1.5, 2.0, 0.8])
    adj = (lc, np.ones(3), aL, 0.4 * aL, 0.6 * aL, np.full(3, 1e-3))
    nu0, n = 480.0, 50000
    kw = dict(T=250.0, subtract_cutoff=subtract_cutoff, chi_factor=chi)
    two = kernel.absorption(nu0, DNU, n, adj, 10.0, **kw)
    brute = kernel.absorption(nu0, DNU, n, adj, 10.0, brute=True, **kw)
    assert two.min() >= 0.0
    assert np.all(two[brute == 0.0] == 0.0)
    np.testing.assert_allclose(two, brute, rtol=0, atol=1e-12 * brute.max())


def test_deterministic():
    ll = _load("co2", 660.0 - 25.0, 670.0 + 25.0)
    adj = lines.adjust_lines(ll, 250.0, 1e4, 0.5)
    n = int(round(10.0 / DNU))
    runs = [kernel.absorption(660.0, DNU, n, adj, 25.0, T=250.0,
                           chi_factor="co2_perrin_hartmann_1989") for _ in range(3)]
    for k in runs[1:]:
        assert np.array_equal(k, runs[0])


def _one_line(centre, S, aL, aD, a_air=None, a_self=None):
    a_air = aL if a_air is None else a_air
    a_self = 0.0 if a_self is None else a_self
    return tuple(np.array([v], dtype=float) for v in (centre, S, aL, a_air, a_self, aD))


def test_single_line_integral():
    # Doppler-dominated line off the grid nodes; cut-off 50 widths (alpha_L + alpha_D).
    aL, aD, S = 0.002, 0.01, 3.0
    centre = 667.0123
    cutoff = 50.0 * (aL + aD)
    adj = _one_line(centre, S, aL, aD)
    nu0 = centre - cutoff - 1.0
    n = int(round((2.0 * cutoff + 2.0) / DNU))
    for brute in (False, True):
        k = kernel.absorption(nu0, DNU, n, adj, cutoff, T=250.0, brute=brute)
        integral = k.sum() * DNU
        print(f"brute={brute}: integral/S = {integral / S:.5f}")
        assert integral == pytest.approx(S, rel=1e-2)


def test_chi_factor_values():
    T = 250.0
    b1 = 0.0888 - 0.16 * np.exp(-0.0041 * T)
    b2 = 0.0 + 0.0526 * np.exp(-0.00152 * T)
    expected = np.exp(-b1 * 27.0 - b2 * 20.0)
    b_co2, b_n2 = kernel.ph1989_coefficients(T)
    np.testing.assert_allclose(b_co2[:2], [b1, b2], rtol=1e-14)
    # Pure self-broadening (alpha_air = 0) gives the CO2-broadened factor alone.
    assert kernel.chi_ph1989(50.0, 0.0, 1.0, b_co2, b_n2) == pytest.approx(expected, rel=1e-13)
    assert kernel.chi_ph1989(-50.0, 0.0, 1.0, b_co2, b_n2) == pytest.approx(expected, rel=1e-13)
    assert kernel.chi_ph1989(2.0, 0.3, 1.0, b_co2, b_n2) == 1.0

    # End to end: one self-broadened line, k at 50 cm-1 with and without chi.
    centre = 700.0
    adj = _one_line(centre, 1.0, 0.1, 1e-3, a_air=0.0, a_self=0.1)
    n = 200001
    nu0 = centre - 100.0
    for brute in (True, False):
        k0 = kernel.absorption(nu0, DNU, n, adj, 100.0, T=T, brute=brute)
        k1 = kernel.absorption(nu0, DNU, n, adj, 100.0, T=T, brute=brute,
                            chi_factor="co2_perrin_hartmann_1989")
        i = int(round(50.0 / DNU))  # nu = centre - 50, on a coarse node
        assert k1[i] / k0[i] == pytest.approx(expected, rel=1e-9)


def test_adjust_lines_hand_value():
    import hapi
    ll = _load("co2", 667.0, 668.0)
    j = int(np.argmax(ll.S296))
    one = lines.LineList(*(np.asarray(getattr(ll, f))[j:j + 1] for f in lines.LineList._fields))
    M = hapi.molecularMass(int(one.mol_id[0]), int(one.iso_id[0]))
    centre, S_adj, aL, aL_air, aL_self, aD = lines.adjust_lines(one, 296.0, 101325.0, 0.0)
    assert centre[0] == one.nu[0]
    assert S_adj[0] == pytest.approx(one.S296[0] * N_A / (M * 1e-3) * 1e-4, rel=1e-12)
    assert aL[0] == pytest.approx(one.gamma_air[0], rel=1e-14)
    assert aL_self[0] == 0.0
    expected_aD = one.nu[0] / 2.99792458e8 * np.sqrt(
        2.0 * np.log(2.0) * 8.314462618 * 296.0 / (M * 1e-3))
    assert aD[0] == pytest.approx(expected_aD, rel=1e-12)
    # Self broadening uses gamma_self with the air temperature exponent.
    _, _, aL1, aL1_air, aL1_self, _ = lines.adjust_lines(one, 250.0, 5e4, 1.0)
    assert aL1_air[0] == 0.0
    assert aL1[0] == pytest.approx(
        one.gamma_self[0] * (5e4 / 101325.0) * (296.0 / 250.0) ** one.n_air[0], rel=1e-14)


def test_partition_sums_once_per_isotopologue(monkeypatch):
    import hapi
    calls = []
    real = hapi.partitionSum

    def counting(M, I, T, *a, **kw):
        calls.append((M, I, T))
        return real(M, I, T, *a, **kw)

    monkeypatch.setattr(hapi, "partitionSum", counting)
    ll = _load("co2", 660.0, 670.0)
    lines.adjust_lines(ll, 250.0, 1e5, 0.0)
    n_iso = len(set(zip(ll.mol_id.tolist(), ll.iso_id.tolist())))
    assert len(ll.nu) > 100
    assert len(calls) == 2 * n_iso


def test_load_par_file(tmp_path):
    # Two CO2 lines in HITRAN 160-character format, isotopologue codes '1' and 'A'.
    # Fortran F5.4 / F8.6 drop the leading zero: gamma_air 0.0700 is ".0700".
    def rec(iso, nu, S, ga, gs, el, n):
        return (f"{2:2d}{iso:1s}{nu:12.6f}{S:10.3E}{1.0:10.3E}" + f"{ga:6.4f}"[1:]
                + f"{gs:5.3f}{el:10.4f}{n:4.2f}-.001000")

    rows = [
        rec("A", 667.5, 1.0e-20, 0.0700, 0.090, 100.0, 0.75),
        rec("1", 667.1, 3.0e-19, 0.0710, 0.095, 50.0, 0.70),
        rec("1", 900.0, 3.0e-19, 0.0710, 0.095, 50.0, 0.70),
    ]
    assert all(len(r) == 67 for r in rows)
    path = tmp_path / "co2.par"
    path.write_text("".join(r.ljust(160) + "\n" for r in rows))
    ll = lines.load_lines("co2", 600.0, 700.0, source=str(path))
    np.testing.assert_allclose(ll.nu, [667.1, 667.5])
    np.testing.assert_array_equal(ll.iso_id, [1, 11])
    np.testing.assert_array_equal(ll.mol_id, [2, 2])
    np.testing.assert_allclose(ll.S296, [3.0e-19, 1.0e-20])
    np.testing.assert_allclose(ll.gamma_air, [0.0710, 0.0700])
    np.testing.assert_allclose(ll.gamma_self, [0.095, 0.090])
    np.testing.assert_allclose(ll.elower, [50.0, 100.0])
    np.testing.assert_allclose(ll.n_air, [0.70, 0.75])
    assert lines.PAR_ISO_CODES["0"] == 10 and lines.PAR_ISO_CODES["B"] == 12


def test_mask_zeroes_excluded_points():
    adj = _one_line(667.0, 1.0, 0.05, 1e-3)
    n = 4000
    keep = np.ones(n, dtype=bool)
    keep[1000:3000] = False
    for brute in (False, True):
        full = kernel.absorption(665.0, DNU, n, adj, 25.0, T=250.0, brute=brute)
        k = kernel.absorption(665.0, DNU, n, adj, 25.0, T=250.0, mask=keep, brute=brute)
        assert np.all(k[~keep] == 0.0)
        assert np.array_equal(k[keep], full[keep])


def test_no_lines_gives_zero():
    empty = tuple(np.zeros(0) for _ in range(6))
    for brute in (False, True):
        k = kernel.absorption(600.0, DNU, 1000, empty, 25.0, T=250.0, brute=brute)
        assert k.shape == (1000,) and np.all(k == 0.0)
