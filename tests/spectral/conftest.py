import os
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
# Test defaults for the builder's path variables (the builder itself has
# none): recipes resolve socrates: and ref: through them.
SOCRATES_SRC = Path(os.environ.get(
    "SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511"))
SPECTRAL_REF_DIR = Path(os.environ.get(
    "SPECTRAL_REF_DIR",
    REPO / "debug_data/socrates_spectral/reference/spectral_files_THAI"))
os.environ.setdefault("SOCRATES_SRC", str(SOCRATES_SRC))
os.environ.setdefault("SPECTRAL_REF_DIR", str(SPECTRAL_REF_DIR))


R_AIR = 287.05
R_CO2 = 188.9


def need(path):
    """Skip the test when a reference spectral file has not been extracted."""
    if not os.path.exists(path):
        pytest.skip(f"missing reference file {path} (run tools/extract_reference.sh)")
    return path


def standard_column():
    """61-level column, top (100 Pa) to surface (1e5 Pa), with CO2 and H2O."""
    p0 = 1e5
    p = np.linspace(100.0, p0, 61)
    t = np.clip(288.0 * (p / p0) ** (287.05 * 0.0065 / 9.80665), 200.0, 300.0)
    p_lay = 0.5 * (p[1:] + p[:-1])
    gases = {"co2": 6.07e-4, "h2o": 3e-3 * (p_lay / p0) ** 3}
    return p, t, gases


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "socrates_harness: needs the built SOCRATES RUNES harness library")


def _harness_available():
    from scripts.spectral.socrates.harness import harness
    return os.path.exists(harness.default_lib_path())


def pytest_collection_modifyitems(config, items):
    if _harness_available():
        return
    skip = pytest.mark.skip(reason="libsocharness not built (run build_harness.sh)")
    for item in items:
        if "socrates_harness" in item.keywords:
            item.add_marker(skip)


@pytest.fixture
def ref_files():
    spectra = SOCRATES_SRC / "data/spectra"
    files = {
        "ga9_lw": spectra / "ga9/sp_lw_ga9",
        "ga9_sw": spectra / "ga9/sp_sw_ga9",
        "trappist_lw": SPECTRAL_REF_DIR / "trappist_1e/sp_lw_17_trappist1e",
        "trappist_sw": SPECTRAL_REF_DIR / "trappist_1e/sp_sw_42_trappist1e",
        "mars_lw": SPECTRAL_REF_DIR / "dsa_mars/sp_lw_17_dsa_mars",
        "mars_sw": spectra / "mars_dsa/sp_sw_42_dsa_mars_sun_so2",
    }
    return {k: str(v) for k, v in files.items()}
