"""Build provenance (wave B): cache keys pinned, line-data digests and code
state in the log and cache meta, warnings logged, .par coverage checked."""
import json
import os
import textwrap
import tomllib

import numpy as np
import pytest

pytest.importorskip("linepyline")

from scripts.spectral.socrates import build as B  # noqa: E402
from scripts.spectral.socrates.recipe import Recipe  # noqa: E402
from tests.spectral.conftest import REPO, need_socrates  # noqa: E402
from tests.spectral.socrates.test_build_small import TOY  # noqa: E402

GA9_LW = os.path.join(REPO, "scripts", "spectral", "recipes", "socrates", "earth_ga9_lw.toml")


def test_cache_keys_pinned():
    """Existing caches must stay valid: these keys were taken at 5ea6571a and
    may change only with a deliberate CACHE_VERSION bump. The key includes
    the linepyline install path, so the pin is machine/env specific: a failure
    after moving the env is not a key change."""
    need_socrates()
    r = Recipe.load(GA9_LW)
    ex = B._excluded_ranges(r, 3, B.bands_mod.wavelength_to_cm1(r.bands_m))
    h2o = B._gas_hash(r, "H2O", 3, ex)
    assert h2o == "84c0476d3e49770fcb22"
    assert B._gas_hash(r, "CO2", 3, ex) == "060b3660e12f4068474b"
    assert B._cont_hash(r, "H2O-H2O", 3, ex, h2o) == "dee73e1fb7de6a7736f5"


def _par(path, nus):
    path.write_text("".join(f" 21{nu:12.6f} 1.000E-20 1.000E+00.07000.090  100.00000.75 0.000000\n"
                            for nu in nus))


def _recipe(tmp_path, extra=""):
    text = textwrap.dedent(TOY).replace(
        'line_profile = "co2_perrin_hartmann_1989"',
        'line_profile = "co2_perrin_hartmann_1989"' + extra)
    return Recipe.from_dict(tomllib.loads(text), str(tmp_path / "r.toml"))


def test_line_data_provenance_digests(tmp_path):
    par = tmp_path / "co2.par"
    _par(par, [650.0, 750.0])
    lp = B._line_data_provenance("linepyline", "CO2")
    assert lp["version"] not in (None, "?")
    assert os.path.basename(lp["file"]) == "CO2_hitran_line_data.nc"
    assert len(lp["sha256"]) == 64
    pp = B._line_data_provenance(str(par), "CO2")
    assert pp["sha256"] == B._file_digest(str(par))


def test_par_coverage_warning(tmp_path):
    # band 2 is 700-800 cm-1 with a 25 cm-1 cut-off: needs 675-825.
    par = tmp_path / "co2.par"
    _par(par, [690.0, 810.0])
    r = _recipe(tmp_path, '\nsource_by_band = {2 = "co2.par"}')
    msgs = B._par_coverage_warnings(r)
    assert len(msgs) == 1 and "band 2" in msgs[0]
    _par(par, [600.0, 900.0])
    assert B._par_coverage_warnings(r) == []


def test_build_log_and_meta(tmp_path, monkeypatch):
    """Log carries line-data digests, warnings and the cache meta the git
    state; fits are faked (no line-by-line work)."""
    par = tmp_path / "co2.par"
    _par(par, [690.0, 810.0])
    r = _recipe(tmp_path, '\nsource_by_band = {2 = "co2.par"}')
    monkeypatch.setattr(B, "_fit_gas", lambda *a, **k: (None, {}))
    out = str(tmp_path / "out")
    with pytest.warns(UserWarning, match="does not cover"):
        B.build(r, out)
    log = json.load(open(os.path.join(out, "sp_lw_toy_co2.build.json")))
    assert len(log["line_data"]["CO2"]["sha256"]) == 64
    assert log["line_data_by_band"]["CO2"]["2"]["sha256"] == B._file_digest(str(par))
    assert any("does not cover" in w for w in log["warnings"])
    z = np.load(os.path.join(out, "cache", "CO2_b1.npz"))
    meta = json.loads(str(z["meta"]))
    assert "commit" in meta["git"]


def test_fit_warnings_logged_and_cached(tmp_path, monkeypatch):
    """Warnings raised inside a fit reach the log, and again on a cache hit."""
    import warnings
    r = _recipe(tmp_path)

    def fake_fit(*a, **k):
        warnings.warn("optimal_k: ill-conditioned")
        return None, {}

    monkeypatch.setattr(B, "_fit_gas", fake_fit)
    out = str(tmp_path / "out")
    log_path = os.path.join(out, "sp_lw_toy_co2.build.json")
    for _ in range(2):          # fresh fit, then cache hit
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            B.build(r, out)
        w = json.load(open(log_path))["warnings"]
        assert "CO2 band 1: optimal_k: ill-conditioned" in w
        assert "CO2 band 2: optimal_k: ill-conditioned" in w
