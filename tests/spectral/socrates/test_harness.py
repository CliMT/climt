import json
import os
import subprocess
import sys

import numpy as np
import pytest

from scripts.spectral.socrates.harness import harness
from tests.spectral.conftest import R_AIR, R_CO2, standard_column
from tests.spectral.conftest import REPO as _REPO
from tests.spectral.conftest import need as _need

pytestmark = pytest.mark.socrates_harness

REPO = str(_REPO)  # repo root, from tests/spectral/conftest.py


def test_ga9_lw_olr_reasonable(ref_files):
    p, t, gases = standard_column()
    out = harness.column_fluxes("lw", _need(ref_files["ga9_lw"]), p, t, gases,
                                r_gas=R_AIR)
    assert 250.0 < out["flux_up"][0] < 300.0
    # RUNES returns ~-3e-7 W m-2 at the top, not an exact zero (solver round-off).
    assert abs(out["flux_down"][0]) < 1e-6
    assert out["flux_up_band"].shape == (61, 9)


def test_trappist_sw_toa_down(ref_files):
    p, t, gases = standard_column()
    cz, s0 = 0.6, 900.0
    out = harness.column_fluxes("sw", _need(ref_files["trappist_sw"]), p, t, gases,
                                r_gas=R_AIR, cos_zen=cz, solar_irrad=s0)
    np.testing.assert_allclose(out["flux_down"][0], s0 * cz, rtol=1e-10, atol=0)


def test_reload_different_sizes(ref_files):
    p, t, gases = standard_column()
    ga9, giri = _need(ref_files["ga9_lw"]), _need(ref_files["trappist_lw"])
    a = harness.column_fluxes("lw", ga9, p, t, gases, r_gas=R_AIR)
    b = harness.column_fluxes("lw", giri, p, t, gases, r_gas=R_AIR)
    c = harness.column_fluxes("lw", ga9, p, t, gases, r_gas=R_AIR)
    for k in ("flux_up", "flux_down", "flux_up_band", "flux_down_band"):
        np.testing.assert_array_equal(a[k], c[k])
    code = (
        "import json, numpy as np\n"
        "from scripts.spectral.socrates.harness import harness\n"
        "from tests.spectral.conftest import standard_column\n"
        "p, t, g = standard_column()\n"
        f"o = harness.column_fluxes('lw', {giri!r}, p, t, g, r_gas={R_AIR})\n"
        "print(json.dumps({'up': o['flux_up'].tolist(), 'dn': o['flux_down'].tolist()}))\n"
    )
    env = dict(os.environ, PYTHONPATH=REPO)
    res = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                         capture_output=True, text=True, check=True)
    fresh = json.loads(res.stdout.strip().splitlines()[-1])
    np.testing.assert_allclose(b["flux_up"], fresh["up"], rtol=1e-12, atol=0)
    np.testing.assert_allclose(b["flux_down"], fresh["dn"], rtol=1e-12, atol=0)


@pytest.mark.parametrize("overlap", ["k_eqv_scl", "random", "random_resort_rebin"])
def test_overlap_methods_run(ref_files, overlap):
    p, t, _ = standard_column()
    out = harness.column_fluxes("lw", _need(ref_files["trappist_lw"]), p, t,
                                {"co2": 1.0}, r_gas=R_CO2, gas_overlap=overlap)
    assert np.all(np.isfinite(out["flux_up"]))
    assert np.all(np.isfinite(out["flux_down"]))
    assert out["flux_up"][0] > 0.0


def test_overlap_codes_from_rad_pcf():
    assert harness.overlap_codes() == {
        "k_eqv_scl": 4, "random": 2, "random_resort_rebin": 8}


def test_r_gas_required():
    with pytest.raises(TypeError):
        harness.column_fluxes("lw", "x", [1.0, 2.0], [200.0, 200.0], {})


def _fresh(source):
    """Force the next column_fluxes call to read the file again."""
    harness._LOADED.pop(source, None)


def test_cached_load_matches_reload(ref_files):
    """Skipping the reload of an already-loaded file changes no flux, whatever
    overlap methods ran in between (RUNES must not modify the spectrum)."""
    p, t, gases = standard_column()
    f = _need(ref_files["ga9_lw"])     # exact random is cheap on GA9's few k-terms
    seq = ["k_eqv_scl", "random", "random_resort_rebin", "k_eqv_scl", "random"]
    cached = [harness.column_fluxes("lw", f, p, t, gases, r_gas=R_AIR, gas_overlap=ov)
              for ov in seq]
    for ov, c in zip(seq, cached):
        _fresh("lw")
        r = harness.column_fluxes("lw", f, p, t, gases, r_gas=R_AIR, gas_overlap=ov)
        for k in ("flux_up", "flux_down", "flux_up_band", "flux_down_band"):
            np.testing.assert_array_equal(c[k], r[k])


def test_t_layer_override(ref_files):
    p, t, gases = standard_column()
    f = _need(ref_files["ga9_lw"])
    a = harness.column_fluxes("lw", f, p, t, gases, r_gas=R_AIR)
    b = harness.column_fluxes("lw", f, p, t, gases, r_gas=R_AIR,
                              t_layer=0.5 * (t[1:] + t[:-1]))
    np.testing.assert_array_equal(a["flux_up"], b["flux_up"])
    c = harness.column_fluxes("lw", f, p, t, gases, r_gas=R_AIR,
                              t_layer=0.5 * (t[1:] + t[:-1]) + 5.0)
    assert c["flux_up"][0] > a["flux_up"][0] + 1.0


def test_direct_set_spectrum_invalidates_cache(ref_files):
    """A direct set_spectrum call replaces the slot, so a later column_fluxes
    call on the previously cached file must read it again."""
    p, t, gases = standard_column()
    ga9, giri = _need(ref_files["ga9_lw"]), _need(ref_files["trappist_lw"])
    a = harness.column_fluxes("lw", ga9, p, t, gases, r_gas=R_AIR)
    harness.set_spectrum("lw", giri)
    b = harness.column_fluxes("lw", ga9, p, t, gases, r_gas=R_AIR)
    np.testing.assert_array_equal(a["flux_up"], b["flux_up"])
