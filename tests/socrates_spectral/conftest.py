import os
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SOCRATES_SRC = Path(os.environ.get(
    "SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511"))
SOCRATES_REF_DIR = Path(os.environ.get(
    "SOCRATES_REF_DIR",
    REPO / "debug_data/socrates_spectral/reference/spectral_files_THAI"))


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "socrates_harness: needs the built SOCRATES RUNES harness library")


def _harness_available():
    from scripts.socrates_spectral.harness import harness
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
        "trappist_lw": SOCRATES_REF_DIR / "trappist_1e/sp_lw_17_trappist1e",
        "trappist_sw": SOCRATES_REF_DIR / "trappist_1e/sp_sw_42_trappist1e",
        "mars_lw": SOCRATES_REF_DIR / "dsa_mars/sp_lw_17_dsa_mars",
        "mars_sw": spectra / "mars_dsa/sp_sw_42_dsa_mars_sun_so2",
    }
    return {k: str(v) for k, v in files.items()}
