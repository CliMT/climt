"""Build provenance (wave B): cache keys pinned, line-data digests and code
state in the log and cache meta, warnings logged, .par coverage checked."""
import json
from pathlib import Path
import os
import textwrap
import tomllib

import numpy as np
import pytest

from scripts.spectral.socrates import build as B  # noqa: E402
from scripts.spectral.socrates.recipe import Recipe  # noqa: E402
from tests.spectral.conftest import REPO, need_socrates  # noqa: E402
from tests.spectral.socrates.test_build_small import TOY  # noqa: E402

GA9_LW = os.path.join(REPO, "scripts", "spectral", "recipes", "socrates", "earth_ga9_lw.toml")


def test_cache_keys_pinned():
    """Existing caches must stay valid: these keys may change only with a
    deliberate CACHE_VERSION bump. Taken at Task 7 of the unified builder,
    when the recipe moved from linepyline lines to source = "hitran" (which
    changed every line key; the keys pinned at 5ea6571a were linepyline's).
    The "hitran" key holds the source, isotopologues and pinned sha256, not
    the cached file, so it needs no fetch."""
    need_socrates()
    r = Recipe.load(GA9_LW)
    ex = B._excluded_ranges(r, 3, B.bands_mod.wavelength_to_cm1(r.bands_m))
    h2o = B._gas_hash(r, "H2O", 3, ex)
    assert h2o == "5045cd97b35492a20775"
    assert B._gas_hash(r, "CO2", 3, ex) == "3a030f35a223b8ce9472"
    assert B._cont_hash(r, "H2O-H2O", 3, ex, h2o) == "2ce51a63e2b4834e1725"


def _par(path, nus):
    path.write_text("".join(f" 21{nu:12.6f} 1.000E-20 1.000E+00.07000.090  100.00000.75 0.000000\n"
                            for nu in nus))


def _recipe(tmp_path, extra=""):
    text = textwrap.dedent(TOY).replace(
        'line_profile = "co2_perrin_hartmann_1989"',
        'line_profile = "co2_perrin_hartmann_1989"' + extra)
    return Recipe.from_dict(tomllib.loads(text), str(tmp_path / "r.toml"))


def test_line_data_provenance_digests(tmp_path, synthetic_hitran):
    from scripts.spectral.data import hitran
    par = tmp_path / "co2.par"
    _par(par, [650.0, 750.0])
    fetched = str(hitran.fetch_lines("CO2", 575.0, 825.0))
    hp = B._line_data_provenance("hitran", "CO2", fetched)
    assert hp["file"] == fetched
    assert hp["sha256"] == B._file_digest(fetched)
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


def test_build_log_and_meta(tmp_path, monkeypatch, synthetic_hitran):
    """Log carries line-data digests, warnings and the cache meta the git
    state; fits are faked (no line-by-line work)."""
    par = tmp_path / "co2.par"
    _par(par, [690.0, 810.0])
    r = _recipe(tmp_path, '\nsource_by_band = {2 = "co2.par"}')
    monkeypatch.setattr(B, "_fit_gas", lambda *a, **k: (None, {}))
    out = str(tmp_path / "out")
    with pytest.warns(UserWarning, match="does not cover"):
        B.build(r, out)
    log = json.loads(Path(os.path.join(out, "sp_lw_toy_co2.build.json")).read_text())
    assert len(log["line_data"]["CO2"]["sha256"]) == 64
    assert log["line_data_by_band"]["CO2"]["2"]["sha256"] == B._file_digest(str(par))
    assert any("does not cover" in w for w in log["warnings"])
    z = np.load(os.path.join(out, "cache", "CO2_b1.npz"))
    meta = json.loads(str(z["meta"]))
    assert "commit" in meta["git"]


def test_fit_warnings_logged_and_cached(tmp_path, monkeypatch, synthetic_hitran):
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
        w = json.loads(Path(log_path).read_text())["warnings"]
        assert "CO2 band 1: optimal_k: ill-conditioned" in w
        assert "CO2 band 2: optimal_k: ill-conditioned" in w
