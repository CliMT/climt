"""The unified recipe format (scripts/spectral/recipe.py) and command
(scripts/spectral/__main__.py)."""
import dataclasses
import json
import os
import pickle
import textwrap
from pathlib import Path

import numpy as np
import pytest

from scripts.spectral import recipe as unified
from tests.spectral.conftest import REPO, need, need_socrates

FIXTURES = Path(__file__).parent / "fixtures" / "recipes_pre_migration"
RECIPES = REPO / "scripts" / "spectral" / "recipes" / "socrates"
STEMS = ["earth_ga9_lw", "earth_ga9_sw", "mars_lw17", "mars_sw42",
         "trappist1e_lw17", "trappist1e_sw42"]


# ---------------------------------------------------------------------------
# The 6 SOCRATES recipes parse as they did before the migration
# ---------------------------------------------------------------------------

def _roots(repo, socrates_data, ref_dir):
    """Path prefixes replaced by tokens, longest first, so that a recipe parsed
    in another checkout (or with SOCRATES_SRC elsewhere) compares equal."""
    pairs = [("{REF}", ref_dir), ("{SOCRATES_DATA}", socrates_data), ("{REPO}", repo)]
    pairs = [(t, os.path.normpath(str(r))) for t, r in pairs]
    return sorted(pairs, key=lambda x: -len(x[1]))


def _norm_path(s, roots):
    # Paths are compared after normpath: the recipes moved directory, so a
    # recipe-relative path ("../../../../debug_data/...") resolves to a
    # different string that names the same file.
    s = os.path.normpath(s)
    for tok, root in roots:
        if s == root or s.startswith(root + os.sep):
            return tok + s[len(root):]
    return s


def _assert_same(a, b, roots, where):
    if dataclasses.is_dataclass(a):
        assert type(a) is type(b), where
        for f in dataclasses.fields(a):
            _assert_same(getattr(a, f.name), getattr(b, f.name), roots, f"{where}.{f.name}")
    elif isinstance(a, np.ndarray):
        assert isinstance(b, np.ndarray) and a.dtype == b.dtype, where
        assert np.array_equal(a, b), where
    elif isinstance(a, dict):
        assert isinstance(b, dict), where
        # Order matters: it sets gas and continuum indices in the file.
        assert list(a) == list(b), where
        for k in a:
            _assert_same(a[k], b[k], roots, f"{where}[{k!r}]")
    elif isinstance(a, (list, tuple)):
        assert type(a) is type(b) and len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            _assert_same(x, y, roots, f"{where}[{i}]")
    elif isinstance(a, str) and os.path.isabs(a):
        assert isinstance(b, str) and _norm_path(a, roots[0]) == _norm_path(b, roots[1]), \
            f"{where}: {a} != {b}"
    else:
        assert type(a) is type(b) and a == b, f"{where}: {a!r} != {b!r}"


@pytest.mark.parametrize("stem", STEMS)
def test_socrates_recipes_parse_identically(stem):
    """load(new recipe) equals the pre-migration Recipe field by field
    (``path`` and ``raw`` aside), after Task 7's change of line source."""
    from scripts.spectral.socrates.recipe import resolve_path
    need_socrates()
    need(resolve_path("socrates:spectra/ga9/sp_lw_ga9"))
    need(resolve_path("ref:trappist_1e/sp_sw_42_trappist1e"))
    with open(FIXTURES / f"{stem}.pkl", "rb") as f:
        old = pickle.load(f)
    # The one deliberate change since the migration (Task 7): every gas reads
    # lines fetched from HITRANonline (all isotopologues), so linepyline is
    # gone (earth_ga9_lw_iso, whose band-4 .par override this replaced, was
    # retired on 21 Dec 2026).
    old.lines = {g: dataclasses.replace(lg, source="hitran", source_by_band={})
                 for g, lg in old.lines.items()}
    new = unified.load(str(RECIPES / f"{stem}.toml"))
    assert type(new) is type(old)
    frozen = json.loads((FIXTURES / "roots.json").read_text())
    roots = (_roots(frozen["repo"], frozen["socrates_data"], frozen["ref_dir"]),
             _roots(REPO, resolve_path("socrates:"), resolve_path("ref:")))
    for f in dataclasses.fields(old):
        if f.name in ("path", "raw"):
            continue
        _assert_same(getattr(old, f.name), getattr(new, f.name), roots, f.name)


# ---------------------------------------------------------------------------
# Validation of the shared layer
# ---------------------------------------------------------------------------

SOC = """
format = "socrates"
kind = "lw"
name = "toy"
[bands]
edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]
[weighting]
kind = "planck"
[lines.H2O]
cutoff_cm1 = 25.0
[lines.H2O.socrates]
max_path_kg_m2 = 1.1e3
[socrates.grid]
pressures_pa = [1.0e2, 1.0e4, 1.0e5]
temperatures_k = [200.0, 280.0]
"""

CORK = """
format = "cork"
kind = "lw"
name = "toy_cork"
[bands]
edges_cm1 = [10.0, 500.0, 800.0]
[lines.H2O]
cutoff_cm1 = 25.0
[cork]
ngpt = 8
"""


def _write(tmp_path, text, name="r.toml"):
    path = tmp_path / name
    path.write_text(textwrap.dedent(text))
    return str(path)


def test_wrong_format_section_rejected(tmp_path):
    # A [socrates] table in a CORK recipe.
    bad = CORK + "[socrates.grid]\npt_file = \"socrates:gases/pt793\"\n"
    with pytest.raises(ValueError) as e:
        unified.load(_write(tmp_path, bad))
    assert "[socrates]" in str(e.value) and 'format = "cork"' in str(e.value)
    # A per-gas SOCRATES table in a CORK recipe.
    bad = CORK.replace("[cork]", "[lines.H2O.socrates]\nmax_path_kg_m2 = 1.0\n[cork]")
    with pytest.raises(ValueError) as e:
        unified.load(_write(tmp_path, bad))
    assert "[lines.H2O.socrates]" in str(e.value) and 'format = "cork"' in str(e.value)
    # ... and a [cork] table in a SOCRATES recipe.
    with pytest.raises(ValueError) as e:
        unified.load(_write(tmp_path, SOC + "[cork]\nngpt = 8\n"))
    assert "[cork]" in str(e.value) and 'format = "socrates"' in str(e.value)

    # A misspelt key in [lines.H2O], in either format, is named.
    for text in (SOC, CORK):
        bad = text.replace("cutoff_cm1 = 25.0", "cutoff_cm1 = 25.0\ncutof_cm1 = 25.0")
        with pytest.raises(ValueError, match=r"lines\.H2O\.cutof_cm1"):
            unified.load(_write(tmp_path, bad))
    # A SOCRATES key written in the shared table names the key and its section.
    bad = SOC.replace("cutoff_cm1 = 25.0", "cutoff_cm1 = 25.0\ntolerance = 1.0e-3")
    with pytest.raises(ValueError, match=r"lines\.H2O\.tolerance.*\[lines\.H2O\.socrates\]"):
        unified.load(_write(tmp_path, bad))
    # A misspelt key inside a format table.
    bad = SOC.replace("max_path_kg_m2 = 1.1e3", "max_path_kg_m2 = 1.1e3\nmax_pth = 1.0")
    with pytest.raises(ValueError, match=r"lines\.H2O\.socrates\.max_pth"):
        unified.load(_write(tmp_path, bad))
    # Unknown or missing format.
    with pytest.raises(ValueError, match="format"):
        unified.load(_write(tmp_path, SOC.replace('"socrates"', '"rrtmg"', 1)))
    with pytest.raises(ValueError, match="format"):
        unified.load(_write(tmp_path, SOC.replace('format = "socrates"', "")))


def test_cork_recipe_dispatches(tmp_path):
    """format = "cork" goes to the CORK parser, which checks [cork] and the
    [lines.GAS] tables it reads (one per absorber, for the shared
    line-by-line engine)."""
    ok = (CORK.replace("[lines.H2O]\ncutoff_cm1 = 25.0\n",
                       "[lines.CO2]\ncutoff_cm1 = 100.0\n")
              .replace("ngpt = 8", 'ngpt = 8\ndnu_cm1 = 0.1\n'
                       'background_gas = "air"\ncomposition = {CO2 = 4e-4}\n'
                       "T_grid_K = [200.0, 300.0]\np_grid_Pa = [1e3, 1e5]"))
    r = unified.load(_write(tmp_path, ok))
    assert type(r).__name__ == "CorkRecipe" and r.ngpt == 8 and r.kind == "lw"
    assert set(r.lines) == {"CO2"} and r.lines["CO2"].cutoff_cm1 == 100.0
    # H2O is not an absorber of this recipe.
    with pytest.raises(ValueError, match=r"\[lines\.H2O\]"):
        unified.load(_write(tmp_path, ok.replace("[cork]", "[lines.H2O]\ncutoff_cm1 = 25.0\n[cork]")))
    with pytest.raises(ValueError, match=r"cork\.ngtp"):
        unified.load(_write(tmp_path, ok.replace("ngpt = 8", "ngpt = 8\nngtp = 8")))


def test_old_schema_without_format_points_to_new_keys(tmp_path):
    """A pre-unified SOCRATES recipe (no format, top-level source and grid)
    gets the migration hints, not only 'format must be one of'."""
    old = SOC.replace('format = "socrates"\n', "").replace('kind = "lw"', 'source = "thermal"')
    old = old.replace("[socrates.grid]", "[grid]")
    with pytest.raises(ValueError) as e:
        unified.load(_write(tmp_path, old))
    msg = str(e.value)
    assert "old-schema" in msg and 'format = "socrates"' in msg
    assert "kind" in msg and "[socrates.grid]" in msg


def test_kind_maps_to_source(tmp_path):
    r = unified.load(_write(tmp_path, SOC))
    assert r.source == "thermal"
    sw = (SOC.replace('kind = "lw"', 'kind = "sw"')
             .replace('kind = "planck"', 'kind = "stellar"\nfile = "sun.txt"'))
    r = unified.load(_write(tmp_path, sw))
    assert r.source == "solar"
    with pytest.raises(ValueError, match="kind"):
        unified.load(_write(tmp_path, SOC.replace('kind = "lw"', 'kind = "thermal"')))
    # The old key is refused with a pointer to the new one.
    old = SOC.replace('kind = "lw"', 'source = "thermal"')
    with pytest.raises(ValueError, match="kind"):
        unified.load(_write(tmp_path, old))


def test_flat_band_edges(tmp_path):
    """edges_cm1 as CORK writes it (N + 1 contiguous edges) gives the same
    bands as the [lo, hi] pairs."""
    pairs = unified.load(_write(tmp_path, SOC))
    flat = unified.load(_write(tmp_path, SOC.replace(
        "edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]", "edges_cm1 = [600.0, 700.0, 800.0]")))
    assert np.array_equal(pairs.bands_m, flat.bands_m)
    with pytest.raises(ValueError, match="edges_cm1"):
        unified.load(_write(tmp_path, SOC.replace(
            "edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]", "edges_cm1 = [600.0, 500.0]")))


def test_path_prefixes_need_their_env(tmp_path, monkeypatch):
    from scripts.spectral.socrates.recipe import resolve_path
    monkeypatch.delenv("SPECTRAL_REF_DIR", raising=False)
    with pytest.raises(ValueError, match="SPECTRAL_REF_DIR"):
        resolve_path("ref:trappist_1e/sp_sw_42_trappist1e")
    monkeypatch.setenv("SPECTRAL_REF_DIR", str(tmp_path))
    assert resolve_path("ref:a/b") == os.path.join(str(tmp_path), "a/b")
    monkeypatch.delenv("SOCRATES_SRC", raising=False)
    monkeypatch.delenv("SOCRATES_DATA", raising=False)
    with pytest.raises(ValueError, match="SOCRATES_SRC"):
        resolve_path("socrates:gases/pt793")
    monkeypatch.setenv("SOCRATES_SRC", str(tmp_path))
    assert resolve_path("socrates:gases/pt793") == os.path.join(str(tmp_path), "data",
                                                                "gases/pt793")
    # Plain relative paths need neither.
    assert resolve_path("x.par", "/base") == "/base/x.par"


# ---------------------------------------------------------------------------
# The command
# ---------------------------------------------------------------------------

def test_build_default_out_dir(tmp_path, monkeypatch):
    """build writes to ./spectral_build/<recipe stem>/ unless --out is given."""
    from scripts.spectral import __main__ as cli
    from scripts.spectral.socrates import build as build_mod
    calls = []
    monkeypatch.setattr(build_mod, "build",
                        lambda recipe, out, bands=None: calls.append((out, bands)) or "x")
    monkeypatch.setattr(cli, "_inspect_socrates", lambda path: "")
    path = _write(tmp_path, SOC, "my_toy.toml")
    monkeypatch.chdir(tmp_path)
    assert cli.main(["build", path]) == 0
    assert calls[-1] == (os.path.join(".", "spectral_build", "my_toy"), None)
    assert cli.main(["build", path, "--out", "elsewhere", "--bands", "2,1"]) == 0
    assert calls[-1] == ("elsewhere", [2, 1])


def test_inspect_dispatches_on_file_type(tmp_path, monkeypatch, capsys):
    from scripts.spectral import __main__ as cli
    seen = []
    monkeypatch.setattr(cli, "_inspect_socrates", lambda p: seen.append(("socrates", p)) or "s")
    monkeypatch.setattr(cli, "_inspect_cork", lambda p: seen.append(("cork", p)) or "c")
    cli.main(["inspect", "table.nc"])
    cli.main(["inspect", "sp_lw_ga9"])
    assert seen == [("cork", "table.nc"), ("socrates", "sp_lw_ga9")]
    with pytest.raises(SystemExit):
        cli.main(["compare", "a.nc", "sp_lw_ga9"])


def test_inspect_and_compare_cork_table(tmp_path, capsys):
    """CORK .nc files: inspect prints the bands and grids, compare the
    largest k difference per band."""
    from scripts.spectral import __main__ as cli
    from scripts.spectral.cork.netcdf_writer import write_lw_table
    rng = np.random.default_rng(0)
    nband, ngpt, nT, nP = 2, 4, 3, 2
    k = rng.random((1, nband, ngpt, nT, nP))
    kw = dict(gpoint_weights=np.full((nband, ngpt), 0.25), T_grid=np.array([200., 250., 300.]),
              log_p_grid=np.log([1e2, 1e5]), band_edges=np.array([10.0, 500.0, 800.0]),
              planck_fraction=np.full((nband, ngpt, nT), 0.25), h2o_vmr_grid=None,
              source="test")
    a, b = str(tmp_path / "a.nc"), str(tmp_path / "b.nc")
    write_lw_table(a, k_coefficients=k, **kw)
    write_lw_table(b, k_coefficients=k * 1.5, **kw)
    cli.main(["inspect", a])
    out = capsys.readouterr().out
    assert "bands: 2" in out and "g-points: 4" in out and "500" in out
    cli.main(["compare", a, b])
    out = capsys.readouterr().out
    assert "5.000e-01" in out          # max |k_b / k_a - 1| in each band
