import os
from pathlib import Path

import numpy as np
import pytest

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


def synthetic_record(mol, iso, nu, S, gamma_air=0.07, gamma_self=0.09, elower=100.0,
                     n_air=0.75):
    """One 160-character HITRAN record (only the fields lines.py reads are set)."""
    # F5.4 gamma_air: HITRAN drops the leading zero (".0700").
    rec = (f"{mol:2d}{iso}{nu:12.6f}{S:10.3E}{1e-1:10.3E}" + f"{gamma_air:.4f}"[1:] + f"{gamma_self:5.3f}{elower:10.4f}{n_air:4.2f}")
    return rec.ljust(160)


class SyntheticFetch:
    """Stands in for hapi.fetch_by_ids: writes a seeded synthetic line list
    (``per_cm1`` lines per cm-1 of molecule ``mol_id`` with intensities
    log-uniform in ``s_range``) over [numin, numax] to hapi's table. No
    network; the same request always gives the same lines."""

    def __init__(self, per_cm1=4.0, s_range=(1e-24, 3e-19), gamma_air=0.07, seed=0):
        self.per_cm1, self.s_range, self.gamma_air, self.seed = per_cm1, s_range, gamma_air, seed
        self.calls = []

    def __call__(self, table, ids, numin, numax, ParameterGroups=[], Parameters=[]):
        import hapi
        self.calls.append((table, list(ids), numin, numax))
        mol = next(m for (m, _), v in hapi.ISO.items() if v[0] == ids[0])
        path = os.path.join(hapi.VARIABLES["BACKEND_DATABASE_NAME"], table + ".data")
        write_synthetic_par(path, mol, numin, numax, per_cm1=self.per_cm1,
                            s_range=self.s_range, gamma_air=self.gamma_air, seed=self.seed)


def write_synthetic_par(path, mol, nu_min, nu_max, per_cm1=4.0, s_range=(1e-24, 3e-19),
                        gamma_air=0.07, seed=0, isos=(1,)):
    """A seeded synthetic HITRAN .par file: ``per_cm1`` lines per cm-1 of
    molecule ``mol`` over [nu_min, nu_max], intensities log-uniform in
    ``s_range``, lower-state energies uniform in 0-2000 cm-1, isotopologues
    drawn from ``isos``."""
    rng = np.random.default_rng(seed)
    n = max(1, int(per_cm1 * (nu_max - nu_min)))
    nu = np.sort(rng.uniform(nu_min, nu_max, n))
    lo, hi = np.log10(s_range)
    S = 10.0 ** rng.uniform(lo, hi, n)
    el = rng.uniform(0.0, 2000.0, n)
    iso = rng.choice(np.asarray(isos), n)
    with open(path, "w") as f:
        for v, s, e, i in zip(nu, S, el, iso):
            f.write(synthetic_record(mol, int(i), v, s, gamma_air, elower=e) + "\n")


@pytest.fixture
def synthetic_hitran(tmp_path, monkeypatch):
    """HITRANonline faked with SyntheticFetch, cached under tmp_path."""
    hapi = pytest.importorskip("hapi")
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "hitran_cache"))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)      # the fetch is faked
    f = SyntheticFetch()
    monkeypatch.setattr(hapi, "fetch_by_ids", f)
    return f
