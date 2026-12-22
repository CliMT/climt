import numpy as np
import pytest

from scripts.spectral.data import sources
from scripts.spectral.socrates.bands import wavelength_to_cm1
from scripts.spectral.socrates.specfile import read_spectral_file

from tests.spectral.conftest import SOCRATES_SRC, need

SOLAR = SOCRATES_SRC / "data/solar"
_ID_TO_NAME = {v[0]: k for k, v in sources._GAS.items()}


def _bands(spec):
    return wavelength_to_cm1(spec.bands_m)


def _rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300))


def test_planck_table_matches_giri(ref_files):
    spec = read_spectral_file(need(ref_files["trappist_lw"]))
    ref = spec.planck
    ours = sources.planck_table(_bands(spec), spec.exclusions, 1.0, 500.0, 500,
                                bands_m=spec.bands_m)
    assert ours.t_ref == pytest.approx(ref.t_ref, rel=1e-6)
    assert _rel(ours.theta, ref.theta) < 1e-6
    vals = np.asarray(ref.values).reshape(spec.n_band, -1)
    # Entries that underflow to 0 at 1 K are compared by exact equality below.
    mask = vals > 0.0
    rel = np.abs(ours.values - vals)[mask] / vals[mask]
    print("planck max rel", rel.max())
    assert rel.max() < 1e-6
    assert np.all(ours.values[~mask] == 0.0)


def test_planck_table_excluded_band(ref_files):
    spec = read_spectral_file(need(ref_files["ga9_lw"]))
    b = _bands(spec)
    assert 4 in spec.exclusions[2]
    kw = dict(t_min=280.0, t_max=1120.0, n=3)
    tab = sources.planck_table(b, spec.exclusions, **kw)
    b3 = sources.planck_table(b[2:3], None, **kw).values[0, 0]
    b4 = sources.planck_table(b[3:4], None, **kw).values[0, 0]
    assert tab.theta[0] * tab.t_ref == pytest.approx(280.0)
    assert tab.values[2, 0] == pytest.approx(b3 - b4, rel=1e-12)
    assert tab.values[2, 0] < b3


@pytest.mark.parametrize("name", ["trappist1", "lean_12", "cmip6_picontrol"])
def test_read_solar_formats(name):
    s = sources.read_solar_spectrum(need(SOLAR / name))
    assert s.wavelength_m.size > 100
    assert np.all(s.wavelength_m != 0.0)
    assert np.all(s.irradiance_per_m[s.irradiance_per_m != 0] > 0)
    assert np.any(s.irradiance_per_m > 0)
    assert np.all(s.irradiance_per_m >= 0)
    if name == "trappist1":
        assert s.t_eff == 2600.0 and s.radius_m == pytest.approx(8.13969e7)
    if name == "cmip6_picontrol":
        assert s.bin_bounds_m is not None


def test_stellar_weight_jacobian():
    wl = np.linspace(1e-7, 1e-4, 1000)
    s = sources.SolarSpectrum(wl, np.ones_like(wl), 5000.0, 7e8)
    nu = np.linspace(200.0, 5000.0, 50)
    w = sources.stellar_weight(nu, s)
    np.testing.assert_allclose(w * nu ** 2, (w * nu ** 2)[0], rtol=1e-12)


def test_solar_fractions_match_giri(ref_files):
    spec = read_spectral_file(need(ref_files["trappist_sw"]))
    sol = sources.read_solar_spectrum(need(SOLAR / "trappist1"))
    f = sources.solar_fractions(_bands(spec), spec.exclusions, sol, enhance=True)
    err = np.max(np.abs(f - spec.solar_fraction))
    print("trappist solar max abs", err, "max rel", _rel(f, spec.solar_fraction))
    assert err < 1e-5


def test_solar_fractions_match_mars_sun(ref_files):
    spec = read_spectral_file(need(ref_files["mars_sw"]))
    sol = sources.read_solar_spectrum(need(SOLAR / "sun"))
    f = sources.solar_fractions(_bands(spec), spec.exclusions, sol, enhance=True)
    err = np.max(np.abs(f - spec.solar_fraction))
    print("mars sun solar max abs", err, "max rel", _rel(f, spec.solar_fraction))
    assert err < 1e-4


def test_rayleigh_per_gas_matches_giri(ref_files):
    spec = read_spectral_file(need(ref_files["trappist_sw"]))
    sol = sources.read_solar_spectrum(need(SOLAR / "trappist1"))
    r = spec.rayleigh
    assert r.subtype == 1
    names = [_ID_TO_NAME[spec.gases[i - 1]] for i in r.gases]
    assert names == ["h2o", "co2", "n2"]
    ours = sources.rayleigh_per_gas(_bands(spec), spec.exclusions, sol, names)
    ref = np.asarray(r.coeff).reshape(spec.n_band, len(names))
    rel = _rel(ours, ref)
    print("rayleigh per gas max rel", rel)
    assert rel < 1e-4


def test_rayleigh_air_matches_ga9(ref_files):
    spec = read_spectral_file(need(ref_files["ga9_sw"]))
    sol = sources.read_solar_spectrum(need(SOLAR / "lean_12"))
    assert spec.rayleigh.subtype == 0
    ours = sources.rayleigh_air(_bands(spec), spec.exclusions, sol)
    rel = _rel(ours, spec.rayleigh.coeff)
    print("rayleigh air max rel", rel)
    assert rel < 1e-4
