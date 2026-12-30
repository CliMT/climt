"""ColumnOptics: optical depths of a column, with line absorption kept between
calls. Layers are surface first."""
import numpy as np
import pytest

pytest.importorskip("hapi")

from sympl import get_constant  # noqa: E402
from climt.lbl import ColumnOptics, absorption_coefficient, continua, molar_mass  # noqa: E402
from climt.lbl import cia_files  # noqa: E402

G = 9.80665
NU = np.arange(650.0, 660.0, 0.01)
P = np.array([9e4, 5e4, 1e4])
T = np.array([285.0, 255.0, 215.0])
DP = np.array([2e4, 6e4, 2e4])
VMR = {"H2O": np.array([1e-2, 2e-3, 5e-6]), "CO2": np.full(3, 4e-4)}


def optics(gases=("H2O", "CO2"), **kwargs):
    return ColumnOptics(gases, NU, **kwargs)


def test_tau_is_absorption_times_column_mass(synthetic_hitran, synthetic_mtckd):
    tau = optics().optical_depth(P, T, DP, VMR, G)
    assert tau.shape == (3, NU.size)
    M_dry = get_constant("molar_mass_of_dry_air", "kg/mol")
    for k in range(3):
        x_w = VMR["H2O"][k]
        M_air = (1.0 - x_w) * M_dry + x_w * molar_mass("H2O")
        expected = sum(absorption_coefficient(g, NU, P[k], T[k], VMR[g][k])
                       * VMR[g][k] * molar_mass(g) / M_air * DP[k] / G for g in VMR)
        np.testing.assert_allclose(tau[k], expected, rtol=1e-12)


def test_same_state_reuses_every_gas(synthetic_hitran, synthetic_mtckd):
    opt = optics()
    first = opt.optical_depth(P, T, DP, VMR, G)
    assert opt.stats == {"line_k_computed": 2, "line_k_reused": 0}
    np.testing.assert_array_equal(opt.optical_depth(P, T, DP, VMR, G), first)
    assert opt.stats == {"line_k_computed": 2, "line_k_reused": 2}
    assert len(synthetic_hitran.calls) == 2      # lines are loaded once per gas


def test_rescaled_co2_matches_a_fresh_column(synthetic_hitran, synthetic_mtckd):
    opt = optics()
    opt.optical_depth(P, T, DP, VMR, G)
    doubled = {**VMR, "CO2": 2 * VMR["CO2"]}
    tau = opt.optical_depth(P, T, DP, doubled, G)
    assert opt.stats == {"line_k_computed": 2, "line_k_reused": 2}
    np.testing.assert_allclose(tau, optics().optical_depth(P, T, DP, doubled, G), rtol=1e-3)


def test_changed_water_is_recomputed(synthetic_hitran, synthetic_mtckd):
    # water broadens its own lines about five times as much as air does
    opt = optics()
    opt.optical_depth(P, T, DP, VMR, G)
    wetter = {**VMR, "H2O": 2 * VMR["H2O"]}
    tau = opt.optical_depth(P, T, DP, wetter, G)
    assert opt.stats == {"line_k_computed": 3, "line_k_reused": 1}
    np.testing.assert_array_equal(tau, optics().optical_depth(P, T, DP, wetter, G))


def test_much_more_co2_is_recomputed(synthetic_hitran):
    # from 400 ppm to pure CO2, its own broadening is no longer negligible
    opt = optics(["CO2"])
    opt.optical_depth(P, T, DP, {"CO2": np.full(3, 4e-4)}, G)
    pure = {"CO2": np.ones(3)}
    tau = opt.optical_depth(P, T, DP, pure, G)
    np.testing.assert_array_equal(tau, optics(["CO2"]).optical_depth(P, T, DP, pure, G))


def test_new_temperature_recomputes(synthetic_hitran, synthetic_mtckd):
    opt = optics()
    opt.optical_depth(P, T, DP, VMR, G)
    opt.optical_depth(P, T + 1.0, DP, VMR, G)
    assert opt.stats == {"line_k_computed": 4, "line_k_reused": 0}


def test_dry_column(synthetic_hitran, synthetic_mtckd):
    tau = optics().optical_depth(P, T, DP, {**VMR, "H2O": np.zeros(3)}, G)
    alone = optics(["CO2"]).optical_depth(P, T, DP, {"CO2": VMR["CO2"]}, G)
    np.testing.assert_allclose(tau, alone, rtol=1e-12)


def test_no_gases_no_absorption():
    assert np.all(ColumnOptics([], NU).optical_depth(P, T, DP, {}, G) == 0.0)


def test_missing_gas_is_named(synthetic_hitran):
    with pytest.raises(ValueError, match="CO2"):
        optics(["CO2"]).optical_depth(P, T, DP, {}, G)


@pytest.fixture
def fake_cia(tmp_path, monkeypatch):
    path = tmp_path / "pair.cia"
    header = f"{'CO2-CO2':>20}{600.0:10.3f}{700.0:10.3f}{2:7d}{200.0:7.1f}{1e-44:10.3E}"
    path.write_text(header + "\n  600.0 1.0E-44\n  700.0 1.0E-44\n")
    monkeypatch.setattr(cia_files, "cia_path", lambda pair, offline=None: path)
    return path


def test_cia_is_an_option(synthetic_hitran, fake_cia):
    vmr = {"CO2": np.full(3, 0.95)}
    without = optics(["CO2"]).optical_depth(P, T, DP, vmr, G)
    with_cia = optics(["CO2"], cia=["CO2-CO2"]).optical_depth(P, T, DP, vmr, G)
    # pairs per area: sigma n1 n2 dz, with n = x p / (k_B T) and dz = dp / (rho g)
    kB, NA = continua.K_BOLTZ, continua.N_A
    M_air = get_constant("molar_mass_of_dry_air", "kg/mol")
    n = P / (kB * T)
    pairs = (0.95 * n) ** 2 * DP / (n * M_air / NA * G)
    np.testing.assert_allclose(with_cia - without, (1e-54 * pairs)[:, None] * np.ones(NU.size),
                               rtol=1e-3)


def test_unknown_cia_pair():
    with pytest.raises(ValueError, match="CO2-CO2"):
        optics([], cia=["H2-He"])
