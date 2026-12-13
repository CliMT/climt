"""Continua (CIA, MT_CKD H2O) and UV/visible cross-sections."""
import numpy as np
import pytest

from tests.socrates_spectral.conftest import SOCRATES_SRC
from scripts.socrates_spectral import continua

O3_XSC = SOCRATES_SRC / "data/gases/ser_bdm_o3.xsc"
O2_XSC = SOCRATES_SRC / "data/gases/jpl_o2.xsc"
CO2_CIA = SOCRATES_SRC / "data/continua/CO2-CO2_2018.cia"
M_O3 = 47.9982


def _blocks(Ts, val):
    nu = np.linspace(100.0, 200.0, 11)
    return [continua.CIABlock(T=T, nu=nu, sigma=np.full_like(nu, v)) for T, v in zip(Ts, val)]


def test_cia_units():
    k = continua.cia_k(_blocks([250.0], [1e-46]), np.array([150.0]), 250.0, 44.0, 44.0)
    np.testing.assert_allclose(k, 1e-56 * continua.N_A**2 / 0.044**2, rtol=1e-12)


def test_cia_t_interp_and_clamps_outside_range():
    blocks = _blocks([200.0, 300.0], [1e-46, 3e-46])
    nu = np.array([50.0, 150.0, 250.0])
    k = lambda T: continua.cia_k(blocks, nu, T, 44.0, 44.0)
    scale = 1e-10 * continua.N_A**2 / 0.044**2
    np.testing.assert_allclose(k(250.0), [0, 2e-46 * scale, 0], rtol=1e-12)
    np.testing.assert_allclose(k(100.0), [0, 1e-46 * scale, 0], rtol=1e-12)
    np.testing.assert_allclose(k(400.0), [0, 3e-46 * scale, 0], rtol=1e-12)


def test_load_cia_file():
    blocks = continua.load_cia(CO2_CIA)
    assert len(blocks) == 20
    assert blocks[0].T == 200.0 and blocks[0].nu.size == 750
    assert blocks[0].sigma[0] == pytest.approx(3.439e-46)
    k = continua.cia_k(blocks, np.linspace(1.0, 750.0, 50), 250.0, 44.0, 44.0)
    assert np.all(np.isfinite(k)) and np.all(k >= 0) and k.max() > 0


def test_xsc_o3_peak():
    blocks = continua.load_xsc(O3_XSC)
    assert len(blocks) == 15
    nu = 1e7 / np.linspace(250.0, 260.0, 41)
    k = continua.xsc_k(blocks, nu, 1e4, 273.0, M_O3)
    sigma = k * M_O3 * 1e-3 / (1e-4 * continua.N_A)
    assert sigma.max() == pytest.approx(1.1e-17, rel=0.1)


def test_xsc_o3_t_interp():
    # Huggins band, between the 243 K and 253 K data sets: linear in T
    blocks = continua.load_xsc(O3_XSC)
    nu = np.linspace(29000.0, 32000.0, 3001)
    k = {T: continua.xsc_k(blocks, nu, 1e4, T, M_O3) for T in (243.0, 248.0, 253.0)}
    lo, hi = np.minimum(k[243.0], k[253.0]), np.maximum(k[243.0], k[253.0])
    differ = hi > lo
    assert differ.sum() > 100
    assert np.all(k[248.0][differ] > lo[differ]) and np.all(k[248.0][differ] < hi[differ])
    np.testing.assert_allclose(k[248.0], 0.5 * (k[243.0] + k[253.0]), rtol=1e-12)


def test_xsc_clamps_and_p0():
    blocks = continua.load_xsc(O3_XSC)
    nu = np.array([30000.0, 8000.0])
    cold = continua.xsc_k(blocks, nu, 1e4, 150.0, M_O3)
    np.testing.assert_allclose(cold, continua.xsc_k(blocks, nu, 1e4, 193.0, M_O3))
    np.testing.assert_allclose(cold, continua.xsc_k(blocks, nu, 10.0, 150.0, M_O3))
    assert cold[1] == 0.0
    o2 = continua.load_xsc(O2_XSC)
    k = continua.xsc_k(o2, np.array([45000.0]), 1e4, 250.0, 31.9988)
    assert k[0] > 0


@pytest.fixture(scope="module")
def lpl():
    pytest.importorskip("linepyline")
    from linepyline import phys, rtm
    return rtm(), phys


def test_mtckd_self_matches_linepyline(lpl):
    r, phys = lpl
    T, p_h2o = 280.0, 1500.0
    ref = r.get_kappa_mtckd(100.0, 2900.0, 0.37, p=p_h2o, T=T, p_H2O=p_h2o)
    nu = ref.nu.values
    rho_w = p_h2o * phys.gases["H2O"].MolecularWeight * 1e-3 / (phys.Rstar * 1e-3 * T)
    mine = continua.mtckd_self_k(nu, T) * rho_w
    np.testing.assert_allclose(mine, ref.values, rtol=1e-6)


def test_mtckd_foreign_matches_linepyline_dry_limit(lpl):
    r, phys = lpl
    T, p = 260.0, 8e4
    eps = 1e-6
    ref = r.get_kappa_mtckd(100.0, 2900.0, 0.37, p=p, T=T, p_H2O=eps)
    mine = continua.mtckd_foreign_k(ref.nu.values, p, T)
    np.testing.assert_allclose(mine, ref.values, rtol=1e-6)


def test_mtckd_zero_above_range(lpl):
    nu = np.array([25000.0, -100.0])
    assert np.all(continua.mtckd_self_k(nu, 280.0) == 0.0)
    assert np.all(continua.mtckd_foreign_k(nu, 1e5, 280.0) == 0.0)
    assert np.all(continua.mtckd_foreign_k(nu, 1e5, 280.0, closure=True) == 0.0)
