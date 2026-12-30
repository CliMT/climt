import os
from pathlib import Path

import numpy as np
import pytest

# The faked HITRANonline is shared with climt.lbl's own tests.
from tests.lbl.conftest import (  # noqa: F401
    SyntheticFetch, synthetic_hitran, synthetic_record, write_synthetic_par)

REPO = Path(__file__).resolve().parents[2]
# Recipes resolve socrates: through SOCRATES_SRC and ref: through
# SPECTRAL_REF_DIR. SOCRATES_SRC has no default: tests that need SOCRATES's
# data, and the harness tests, skip when it is unset (need(), need_socrates(),
# pytest_collection_modifyitems). SPECTRAL_REF_DIR
# defaults to the reference files extracted into this checkout.
SOCRATES_SRC_SET = bool(os.environ.get("SOCRATES_SRC"))
# When unset, a path that never exists, so need() skips (with the reason).
SOCRATES_SRC = Path(os.environ["SOCRATES_SRC"] if SOCRATES_SRC_SET
                    else "/nonexistent/SOCRATES_SRC-unset")
SPECTRAL_REF_DIR = Path(os.environ.get(
    "SPECTRAL_REF_DIR",
    REPO / "debug_data/socrates_spectral/reference/spectral_files_THAI"))
os.environ.setdefault("SPECTRAL_REF_DIR", str(SPECTRAL_REF_DIR))

SOCRATES_SRC_SKIP = ("SOCRATES_SRC is not set: point it at a SOCRATES source tree "
                     "(e.g. export SOCRATES_SRC=~/github/other_libs/socrates_2511) to run "
                     "this test")


def need_socrates():
    """Skip the test when SOCRATES_SRC is unset; else return it."""
    if not SOCRATES_SRC_SET:
        pytest.skip(SOCRATES_SRC_SKIP)
    return SOCRATES_SRC


R_AIR = 287.05
R_CO2 = 188.9


def need(path):
    """Skip the test when a reference spectral file has not been extracted
    (or lives under SOCRATES_SRC and that is unset)."""
    if not SOCRATES_SRC_SET and str(path).startswith(str(SOCRATES_SRC)):
        pytest.skip(SOCRATES_SRC_SKIP)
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
    # The harness is SOCRATES's own code, built from SOCRATES_SRC: without it
    # set, the harness tests skip, whether or not a library was built before.
    if not SOCRATES_SRC_SET:
        reason = SOCRATES_SRC_SKIP
    elif not _harness_available():
        reason = "libsocharness not built (run build_harness.sh)"
    else:
        return
    skip = pytest.mark.skip(reason=reason)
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
