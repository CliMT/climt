import os
from pathlib import Path
import re

import numpy as np
import pytest

from scripts.spectral.socrates import specfile as sf
from tests.spectral.conftest import R_AIR, R_CO2, need, standard_column


def _read(ref_files, key):
    return sf.read_spectral_file(need(ref_files[key]))


def _gas(spec, band, gas_index):
    return next(g for g in spec.gas_k if g.band == band and g.gas_index == gas_index)


def _block_type(text):
    m = re.match(r"\*BLOCK:\s*TYPE\s*=\s*(\d+)", text, re.I)
    return int(m.group(1))


def test_read_giri_lw_summary(ref_files):
    spec = _read(ref_files, "trappist_lw")
    assert spec.bands_m.shape == (17, 2)
    # Column 0 is the long-wavelength limit, column 1 the short one.
    np.testing.assert_allclose(spec.bands_m[0], [1.0e-2, 4.0e-5])
    assert spec.gases == [1, 2, 13]
    assert spec.continua == [(1, 1), (2, 2), (3, 3)]
    h2o = _gas(spec, 1, 1)
    assert len(h2o.k) == 46 and len(h2o.w) == 46
    assert h2o.scale_fn == 9
    assert h2o.lookup.shape == (46, 61, 13)
    co2 = _gas(spec, 1, 2)
    assert co2.lookup.ndim == 4 and co2.lookup.shape[-1] == 2
    assert spec.self_broadened == [0, 1, 0]
    np.testing.assert_array_equal(spec.gas_fractions, [0.0, 1.0])
    assert spec.lookup_p.shape == (61,) and spec.lookup_t.shape == (61, 13)
    assert spec.cont_lookup_t.shape == (31,)
    assert isinstance(spec.planck, sf.PlanckTable)
    assert spec.planck.values.shape == (17, 500)
    assert spec.nd_sub_band_gas == 28597 and spec.sub_band_k_text is not None
    assert spec.band_gases[5] == [2, 1]  # band 6 lists CO2 first


def test_read_ga9_sw_summary(ref_files):
    spec = _read(ref_files, "ga9_sw")
    assert spec.bands_m.shape == (6, 2)
    assert len(spec.gases) == 8
    assert [_block_type(b) for b in spec.verbatim_blocks].count(17) == 1
    assert spec.nd_sub_band_gas == 6
    assert spec.sub_band_k_text.startswith("*BLOCK: sub-band mapping")
    assert spec.solar_fraction.shape == (6,)
    assert spec.rayleigh.subtype == 0 and spec.rayleigh.coeff.shape == (6,)


def test_read_ga9_lw_formats(ref_files):
    spec = _read(ref_files, "ga9_lw")
    assert isinstance(spec.planck, sf.PlanckPoly)
    assert spec.planck.coeffs.shape == (9, 5)  # degree 4
    h2o = _gas(spec, 1, 1)
    assert h2o.scale_fn == 9
    assert h2o.i_scat is not None and h2o.i_scat[0] == 2 and h2o.i_scat[6] == 1
    analytic = [g for g in spec.gas_k if g.scale_fn == 2]
    assert analytic
    for g in analytic:
        assert g.scale_params.shape == (len(g.k), 3)
    g = _gas(spec, 5, 9)
    np.testing.assert_allclose(g.scale_params[0], [0.0, -5.683288685e-01, 2.164766335])
    assert (g.p_ref, g.t_ref) == (1.0e2, 2.53e2)
    assert len(spec.aerosols) == 26
    lc = spec.legacy_continuum
    assert lc is not None and lc.index_water == 1
    assert lc.band_continua[0] == [] and lc.band_continua[1] == [1]
    assert len(lc.terms) == 7 and lc.terms[0].scale_params.shape == (3,)
    assert spec.exclusions[2] == [4] and spec.exclusions[4] == [6]


def test_read_mars_lw_formats(ref_files):
    spec = _read(ref_files, "mars_lw")
    assert spec.block4_version == 0
    assert spec.band_overlap is None
    h2o_h2o = spec.continua.index((1, 1)) + 1
    terms = [c for c in spec.cont_k if c.band == 1 and c.cont_index == h2o_h2o]
    assert len(terms) == 1 and terms[0].overlap == 1
    assert terms[0].lookup.shape == (15, 31)
    assert [c.cont_index for c in spec.cont_k if c.band == 1] == [2, 1]


def test_unknown_blocks_preserved(ref_files, tmp_path):
    spec = _read(ref_files, "ga9_lw")
    out = str(tmp_path / "sp_lw_ga9")
    sf.write_spectral_file(spec, out)
    back = sf.read_spectral_file(out)
    types = [_block_type(b) for b in back.verbatim_blocks]
    assert types.count(11) == 26
    assert back.verbatim_blocks == spec.verbatim_blocks


@pytest.mark.parametrize("value, fmt, expected", [
    (1.0, (13, 6, None), " 1.000000E+00"),
    (-2.5e-3, (13, 6, None), "-2.500000E-03"),
    (0.0, (16, 9, None), " 0.000000000E+00"),
    (1.234567e-120, (13, 6, None), " 1.234567-120"),
    (4.47213595e-2, (16, 8, 3), " 4.47213595E-002"),
    (1.0e100, (16, 8, 3), " 1.00000000E+100"),
])
def test_fortran_e_format(value, fmt, expected):
    w, d, e = fmt
    assert sf.fortran_e(value, w, d, e) == expected
    assert sf.parse_fortran_float(expected) == pytest.approx(value, rel=1e-6)


def test_fixed_width_parse_handles_adjacent_negatives():
    lines = [" 1.000000E+00-2.500000E-03 3.000000-120"]
    np.testing.assert_allclose(sf.parse_fixed_width(lines, 13), [1.0, -2.5e-3, 3e-120])


def test_write_built_spec_reads_back(tmp_path):
    """A file assembled in Python (as the builder will) reads back unchanged."""
    rng = np.random.default_rng(0)
    p = np.array([1e2, 1e3, 1e4, 1e5])
    t = np.array([[150.0, 250.0], [160.0, 260.0], [170.0, 270.0], [180.0, 280.0]])
    tab = rng.uniform(0.0, 1.0, (2, 4, 2, 2))
    tab[0, 0, 0, 1] = 1.234567e-120  # written without the E, as gfortran does
    co2 = sf.GasKTerms(band=1, gas_index=1, k=np.array([1e-3, 2.5e1]), w=np.array([0.7, 0.3]),
                       lookup=tab)
    h2o = sf.GasKTerms(band=2, gas_index=2, k=np.array([1e-2]), w=np.array([1.0]),
                       lookup=rng.uniform(0.0, 1.0, (1, 4, 2)))
    cont = sf.ContKTerms(band=2, cont_index=1, k=np.array([1e-5]), w=np.array([1.0]),
                         overlap=2, lookup=rng.uniform(0.0, 1.0, (1, 3)))
    spec = sf.SpectralFile(
        bands_m=np.array([[1e-2, 2e-5], [2e-5, 3e-6]]), gases=[2, 1],
        band_gases=[[1], [2]], gas_k=[h2o, co2], continua=[(2, 2)],
        band_continua=[[], [1]], cont_k=[cont], self_broadened=[1, 0],
        lookup_p=p, lookup_t=t, gas_fractions=np.array([0.0, 1.0]),
        cont_lookup_t=np.array([150.0, 250.0, 350.0]),
        planck=sf.PlanckTable(t_ref=100.0, theta=np.array([1.0, 2.0, 3.0]),
                              values=rng.uniform(0.0, 100.0, (2, 3))))
    out = str(tmp_path / "sp_built")
    sf.write_spectral_file(spec, out)
    back = sf.read_spectral_file(out)
    assert back.gases == [2, 1] and back.band_gases == [[1], [2]]
    np.testing.assert_allclose(back.bands_m, spec.bands_m, rtol=1e-9)
    np.testing.assert_allclose(back.lookup_t, t)
    got = {(g.band, g.gas_index): g for g in back.gas_k}
    np.testing.assert_allclose(got[1, 1].lookup, co2.lookup, rtol=1e-6)
    np.testing.assert_allclose(got[2, 2].lookup, h2o.lookup, rtol=1e-6)
    assert back.cont_k[0].overlap == 2
    np.testing.assert_allclose(back.cont_k[0].lookup, cont.lookup, rtol=1e-6)
    np.testing.assert_allclose(back.planck.values, spec.planck.values, rtol=1e-8)
    assert back.cont_major == [False, False]


# Round trip through SOCRATES itself: read, write to tmp, and compare the fluxes.
_LW = dict(source="lw")
_SW = dict(source="sw", cos_zen=0.6, solar_irrad=1000.0)
_CASES = {
    "trappist_lw": (_LW, R_AIR, {"n2": 0.98}),
    "trappist_sw": (_SW, R_AIR, {"n2": 0.98}),
    "ga9_lw": (_LW, R_AIR, {"o3": 1e-6, "n2o": 4.5e-7, "ch4": 1e-6}),
    "ga9_sw": (_SW, R_AIR, {"o3": 1e-6, "o2": 0.23}),
    "mars_lw": (_LW, R_CO2, {"co2": 0.95, "n2": 0.03, "ar": 0.02}),
    "mars_sw": (_SW, R_CO2, {"co2": 0.95, "n2": 0.03, "ar": 0.02}),
}


@pytest.mark.socrates_harness
@pytest.mark.parametrize("key", list(_CASES))
def test_roundtrip_fluxes(ref_files, tmp_path, key):
    from scripts.spectral.socrates.harness import harness

    kw, r_gas, extra = _CASES[key]
    kw = dict(kw)
    source = kw.pop("source")
    ref = need(ref_files[key])
    out = str(tmp_path / os.path.basename(ref))
    sf.write_spectral_file(sf.read_spectral_file(ref), out)
    assert os.path.exists(out + "_k")

    p, t, gases = standard_column()
    gases = {**gases, **extra}
    a = harness.column_fluxes(source, ref, p, t, gases, r_gas=r_gas, **kw)
    b = harness.column_fluxes(source, out, p, t, gases, r_gas=r_gas, **kw)
    assert np.all(np.isfinite(a["flux_up"])) and a["flux_up"][0] > 0.0
    for name in ("flux_up", "flux_down", "flux_up_band", "flux_down_band"):
        np.testing.assert_allclose(b[name], a[name], rtol=1e-10, atol=0, err_msg=name)


def test_write_is_atomic(ref_files, tmp_path, monkeypatch):
    """Both files go through temp names and os.replace; a failed replace
    leaves the old files and no temp files."""
    spec = _read(ref_files, "mars_lw")
    path = str(tmp_path / "sp")
    sf.write_spectral_file(spec, path)
    assert sorted(os.listdir(tmp_path)) == ["sp", "sp_k"]
    old = Path(path).read_text(), Path(path + "_k").read_text()
    calls = []

    def boom(src, dst):
        calls.append(dst)
        raise OSError("interrupted")

    monkeypatch.setattr(sf.os, "replace", boom)
    with pytest.raises(OSError):
        sf.write_spectral_file(spec, path)
    assert calls[0] == path + "_k"
    assert (Path(path).read_text(), Path(path + "_k").read_text()) == old
    assert sorted(os.listdir(tmp_path)) == ["sp", "sp_k"]
