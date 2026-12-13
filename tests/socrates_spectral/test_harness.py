import json
import os
import subprocess
import sys

import numpy as np
import pytest

from scripts.socrates_spectral.harness import harness

pytestmark = pytest.mark.socrates_harness

R_AIR = 287.05
R_CO2 = 188.9
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _need(path):
    if not os.path.exists(path):
        pytest.skip(f"missing reference file {path} (run tools/extract_reference.sh)")
    return path


def standard_column():
    p0 = 1e5
    p = np.linspace(100.0, p0, 61)
    t = np.clip(288.0 * (p / p0) ** (287.05 * 0.0065 / 9.80665), 200.0, 300.0)
    p_lay = 0.5 * (p[1:] + p[:-1])
    gases = {"co2": 6.07e-4, "h2o": 3e-3 * (p_lay / p0) ** 3}
    return p, t, gases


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
        "from scripts.socrates_spectral.harness import harness\n"
        "from tests.socrates_spectral.test_harness import standard_column\n"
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
