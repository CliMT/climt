"""CORK recipes and back end against the code that built each shipped table.

Two old code paths built the shipped linepyline tables (frozen copies, tests only):

- ``_old_driver.build_table`` (``scripts/generate_cork_tables_linepyline.py``):
  ``earth_hifi_lw`` (built ``earth_low_res_lw`` until 23 Dec 2026; MANIFEST: verified command) and ``titan_{lw,sw}``
  (MANIFEST: inferred command);
- ``_old_phase3_build_tables`` (``scripts/experiments/socrates_phase3/build_tables.py``):
  the 18 Mars and TRAPPIST-1e tables, ``_g2``/``_g8`` and the default copy of
  ``_g8``. It samples kappa once over a union range (SW 500-50000 cm-1), stores
  it as float32, samples in two halves above 6 GB (Hab1 SW), then writes each
  table through the old driver's ``write_table_from_kappa``.

Since plan Task 8 the new back end computes kappa with the shared line-by-line
engine (``scripts.spectral.data.kappa.kappa_grid``: Voigt lines, cut at
25 cm-1 for H2O and 100 cm-1 for the other gases, all isotopologues, fetched
HITRAN lines), not with linepyline's sampler, so its kappa differs from the
shipped tables' by design. What still holds, and is checked here:

- ``test_recipe_grids_match_old_scenario``: the new build samples the same
  (T, p[, X_H2O[, X_CO2]], nu) grids, gases, background and continuum switch
  as the old code did, call for call (a decoupled build's three old calls are
  one ``kappa_grid(decouple_continuum=True)`` call), at the recipes' real
  settings. Neither kernel runs: both samplers are faked.
- ``test_writer_args_match_old``: given the same kappa arrays, the new build
  writes the same table (the ``write_lw_table``/``write_sw_table`` arguments)
  as the old code, but for the ``source`` attribute (now
  ``spectral:<recipe stem>``). Every case but Titan runs at a coarser dnu, set
  the same way in the old and the new code.

Phase 3's own scripts, kept for its experiment tables, are checked against the
frozen build_tables.py (f6784629) the same way: the kappa grids and the memmap
for recipe R and the ``nocont`` variant, the job list of each ``--variant``,
and line_variants.py's table against the old driver's
``write_table_from_kappa`` given the same kappa.
"""
from __future__ import annotations

import dataclasses
import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.io import netcdf_file

from climt._components.cork.optics.correlated_k import RELEASE_TABLES
from scripts.spectral import recipe as unified
from scripts.spectral.cork import build as build_mod
from scripts.spectral.data import hitran as _hitran
from scripts.spectral.data.kappa import LineSettings
from tests.spectral.cork import _old_driver as old
from tests.spectral.cork import _old_phase3_build_tables as p3

REPO = Path(__file__).resolve().parents[3]
RECIPES = REPO / "scripts" / "spectral" / "recipes" / "cork"
SHIPPED = REPO / "climt" / "_data" / "cork" / "correlated_k"

# shipped table -> (recipe stem, (old code path, its arguments))
CASES = {
    "earth_hifi_lw": ("earth_hifi_lw", ("driver", dict(
        scenario="earth_hifi", kind="lw", ngpt=8, dnu=0.1, line_shape="pseudovoigt",
        binning=False, decouple_continuum=True))),
    "titan_lw": ("titan_lw", ("driver", dict(
        scenario="titan", kind="lw", ngpt=2, dnu=0.5, line_shape="lorentz", binning=True,
        decouple_continuum=False))),
    "titan_sw": ("titan_sw", ("driver", dict(
        scenario="titan", kind="sw", ngpt=2, dnu=0.5, line_shape="lorentz", binning=True,
        decouple_continuum=False))),
}
for _planet in ("trappist1e_hab1", "trappist1e_hab2", "mars"):
    for _kind in ("lw", "sw"):
        for _suffix, _n in (("", 8), ("_g2", 2), ("_g8", 8)):
            _name = f"{_planet}_{_kind}{_suffix}"
            CASES[_name] = (_name, ("phase3", dict(planet=_planet, kind=_kind, ngpt=_n)))

# Tables the old drivers could not build (minor gases, ln k, a split g range):
# shipped table -> recipe stem. RELEASE_TABLES are downloaded, not in SHIPPED.
NEW_ENGINE = {"earth_lw": "earth_lw", "earth_high_res_lw": "earth_high_res_lw",
              "earth_low_res_lw": "earth_low_res_lw", "earth_sw": "earth_sw",
              "earth_low_res_sw": "earth_low_res_sw"}
STEMS = {**{table: case[0] for table, case in CASES.items()}, **NEW_ENGINE}
# Recipes kept with no shipped table: earth_hifi_lw built earth_low_res_lw until 23 Dec
# 2026; the tour's spectrum table and the old-driver comparison above still read it.
RECIPE_ONLY = {"earth_hifi_lw"}

COARSE_DNU = {"lw": 5.0, "sw": 25.0}
_REAL_FETCH = _hitran.fetch_lines     # before _no_real_kernel replaces it


@pytest.fixture(autouse=True)
def _no_real_kernel(monkeypatch):
    """Belt and braces: the real samplers and any HITRAN or MT_CKD download
    fail loudly if anything reaches them."""
    from scripts.spectral.data import hitran, mtckd

    def refuse(*a, **k):
        raise AssertionError("a real kappa sampler or data download ran; every test "
                             "here must fake it")
    monkeypatch.setattr(old, "sample_kappa_grid", refuse)
    monkeypatch.setattr(build_mod, "kappa_grid", refuse)
    monkeypatch.setattr(hitran, "fetch_lines", refuse)
    monkeypatch.setattr(mtckd, "mtckd_path", refuse)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _kappa_shape(kw):
    shape = (len(kw["T_grid"]), len(kw["p_grid"]))
    if kw["h2o_vmr_grid"] is not None:
        shape += (len(kw["h2o_vmr_grid"]),)
        if kw["co2_vmr_grid"] is not None:
            shape += (len(kw["co2_vmr_grid"]),)
    return shape + (len(kw["nu_grid"]),)


def _zeros(i, shape):
    return np.broadcast_to(np.float32(0.0), shape)


def _random(i, shape):
    """Seeded (seed 0, then the call index) random kappa, so old and new get the
    same array for their i-th call. Distinct calls differ, so the decoupled
    continuum (third call minus second) is not zero."""
    return np.random.default_rng([0, i]).uniform(1e-6, 1e-2, size=shape)


def _fake_sampler(calls, fill):
    """The old code's ``sample_kappa_grid``: call i returns fill(i, shape)."""
    def fake(**kw):
        calls.append(kw)
        return fill(len(calls) - 1, _kappa_shape(kw))
    return fake


def _fake_kappa_grid(calls, fill):
    """The new code's ``kappa_grid``, returning what the old sampler's calls
    gave: a coupled call takes the next index; a decoupled call stands for the
    old build's three (lines; lines and lines + MT_CKD without the CO2 axis),
    so it returns (fill(i), fill(i + 2) - fill(i + 1)), the continuum the old
    build took before clipping it."""
    n = [0]

    def fake(**kw):
        calls.append(kw)
        i = n[0]
        if kw.get("decouple_continuum"):
            n[0] += 3
            shape = _kappa_shape(dict(kw, co2_vmr_grid=None))
            return fill(i, _kappa_shape(kw)), fill(i + 2, shape) - fill(i + 1, shape)
        n[0] += 1
        return fill(i, _kappa_shape(kw))
    return fake


def _as_kappa_grid_calls(old_calls):
    """The old ``sample_kappa_grid`` calls as ``kappa_grid`` calls, without
    ``lines``: same grids, gases, background and continuum switch; the old
    decoupled build's three calls become one. linepyline's options
    (line_shape, binning) have no counterpart: the recipes' [lines] replace them."""
    out, i = [], 0
    while i < len(old_calls):
        kw = old_calls[i]
        new = dict(composition=kw["absorbers"], background_gas=kw["background_gas"],
                   T_grid=kw["T_grid"], p_grid=kw["p_grid"], nu_grid=kw["nu_grid"],
                   h2o_vmr_grid=kw["h2o_vmr_grid"], co2_vmr_grid=kw["co2_vmr_grid"],
                   mtckd=kw["include_mtckd_continuum"], decouple_continuum=False)
        third = old_calls[i + 2] if i + 2 < len(old_calls) else None
        if (third is not None and not kw["include_mtckd_continuum"]
                and not old_calls[i + 1]["include_mtckd_continuum"]
                and third["include_mtckd_continuum"]
                and old_calls[i + 1]["co2_vmr_grid"] is None
                and np.array_equal(third["nu_grid"], kw["nu_grid"])):
            for o in old_calls[i + 1:i + 3]:      # lines and lines + MT_CKD, no CO2 axis
                _same({k: o[k] for k in ("absorbers", "T_grid", "p_grid", "nu_grid",
                                         "h2o_vmr_grid")},
                      {k: kw[k] for k in ("absorbers", "T_grid", "p_grid", "nu_grid",
                                          "h2o_vmr_grid")}, "decoupled calls")
            new.update(mtckd=True, decouple_continuum=True)
            i += 3
        else:
            i += 1
        out.append(new)
    return out


def _without_lines(calls):
    return [{k: v for k, v in kw.items() if k != "lines"} for kw in calls]


def _check_lines(calls, recipe):
    """Every kappa_grid call carries the recipe's line settings, with each H2O
    line's value at the cut-off removed exactly when MT_CKD is added."""
    for kw in calls:
        want = {g: s._replace(subtract_cutoff=(g == "H2O" and kw["mtckd"]))
                for g, s in recipe.lines.items()}
        assert kw["lines"] == want


def _recorder(writes, kind):
    def rec(path, **kw):
        writes.append((kind, str(path), kw))
    return rec


def _same(a, b, where):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        assert isinstance(a, np.ndarray) and isinstance(b, np.ndarray), where
        assert a.dtype == b.dtype, f"{where}: dtype {a.dtype} != {b.dtype}"
        assert a.shape == b.shape, f"{where}: shape {a.shape} != {b.shape}"
        assert np.array_equal(a, b), f"{where}: values differ"
    elif isinstance(a, dict) or isinstance(b, dict):
        assert isinstance(a, dict) and isinstance(b, dict), where
        assert list(a) == list(b), f"{where}: keys {list(a)} != {list(b)}"
        for k in a:
            _same(a[k], b[k], f"{where}.{k}")
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        assert len(a) == len(b), f"{where}: length {len(a)} != {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, f"{where}[{i}]")
    else:
        assert type(a) is type(b) or (isinstance(a, (int, float)) and isinstance(b, (int, float))
                                      and not isinstance(a, bool) and not isinstance(b, bool)), \
            f"{where}: {a!r} ({type(a).__name__}) vs {b!r} ({type(b).__name__})"
        assert a == b, f"{where}: {a!r} != {b!r}"


def _same_calls(a, b, where):
    assert len(a) == len(b), f"{where}: {len(a)} calls vs {len(b)}"
    for i, (x, y) in enumerate(zip(a, b)):
        _same(x, y, f"{where} call {i}")


def _phase3_pieces(planet, kind):
    """The (nu_min, nu_max) of every ``gen.sample_kappa`` call that
    ``get_kappa`` of the frozen build_tables.py makes, from its own constants.
    ``test_phase3_pieces_match_frozen_get_kappa`` checks this against the
    frozen function itself."""
    lo, hi = p3.RANGES[kind]
    if np.prod(p3.kappa_shape(planet, kind)) * 8 / 1e9 > p3.SPLIT_GB:
        dnu = p3.RECIPE["dnu"]
        n_lo = int(round((p3.SPLIT_NU - lo) / dnu))
        return [(lo, lo + (n_lo - 1) * dnu), (lo + n_lo * dnu, hi)]
    return [(lo, hi)]


def _phase3_splits(planet, kind):
    """Whether the real build (dnu 0.1) sampled in two halves."""
    return np.prod(p3.kappa_shape(planet, kind)) * 8 / 1e9 > p3.SPLIT_GB


def _load(table):
    """The recipe of ``table``. Loading resolves ``socrates:`` paths without
    opening the files, so without a SOCRATES tree a placeholder root will do."""
    stem = STEMS[table]
    with pytest.MonkeyPatch.context() as mp:
        if not (os.environ.get("SOCRATES_DATA") or os.environ.get("SOCRATES_SRC")):
            mp.setenv("SOCRATES_DATA", "/no-socrates-tree")
        return unified.load(str(RECIPES / f"{stem}.toml"))


def _quiet_build(monkeypatch):
    """The new build without numba thread setting or HITRAN/MT_CKD downloads
    (``resolve_data`` fetches the line files and pins their sha256)."""
    monkeypatch.setattr(build_mod, "set_numba_threads", lambda requested=None: 1)
    monkeypatch.setattr(build_mod, "resolve_data", lambda recipe: (recipe, {}))


# ---------------------------------------------------------------------------
# coverage
# ---------------------------------------------------------------------------

def _source_attr(path):
    with netcdf_file(str(path), "r", mmap=False) as nc:
        v = nc._attributes.get("source", b"")
    return v.decode() if isinstance(v, bytes) else str(v)


def test_every_linepyline_table_has_a_recipe():
    """Every shipped table built by line-by-line sampling (source
    ``linepyline:<scenario>``, or ``spectral:<recipe stem>`` once rebuilt) is
    a case, and every CORK recipe is one. A rebuilt table's source names its
    recipe."""
    built = {p.stem for p in SHIPPED.glob("*.nc")
             if _source_attr(p).startswith(("linepyline:", "spectral:"))}
    assert built | set(RELEASE_TABLES) | RECIPE_ONLY == set(STEMS)
    assert {p.stem for p in RECIPES.glob("*.toml")} == set(STEMS.values())
    for table in STEMS:
        r = _load(table)
        assert r.name == table
        assert r.source_attr == f"spectral:{STEMS[table]}"
    for table in NEW_ENGINE:
        if (SHIPPED / f"{table}.nc").exists():
            assert _source_attr(SHIPPED / f"{table}.nc") == _load(table).source_attr


def test_recipes_line_settings():
    """Each recipe's absorbers have Voigt lines from HITRANonline, all
    isotopologues, cut at 25 cm-1 (H2O) or 100 cm-1 (every other gas)."""
    for table in STEMS:
        r = _load(table)
        gases = set(r.composition) | ({"H2O"} if r.h2o_vmr_grid is not None else set()) \
            | ({"CO2"} if r.co2_vmr_grid is not None else set())
        assert set(r.lines) == gases, table
        for g, s in {**r.lines, **r.minor_lines}.items():
            assert s.cutoff_cm1 == (25.0 if g == "H2O" else 100.0), (table, g)
            assert s.chi_factor is None and s.isotopologues == "all" and s.sha256 is None
        raw = r.raw["lines"]
        assert all(raw[g]["line_profile"] == "voigt" for g in raw), table


# ---------------------------------------------------------------------------
# kappa calls at the real settings
# ---------------------------------------------------------------------------

def _old_kappa_calls(how, a, monkeypatch):
    calls = []
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(calls, _zeros))
    monkeypatch.chdir(REPO)          # the old CIA paths are relative to the repo
    if how == "driver":
        monkeypatch.setattr(old, "write_table_from_kappa", lambda *x, **k: None)
        old.build_table(a["scenario"], a["kind"], "unused.nc", ngpt=a["ngpt"], dnu=a["dnu"],
                        line_shape=a["line_shape"], binning=a["binning"],
                        decouple_continuum=a["decouple_continuum"])
    else:
        for lo, hi in _phase3_pieces(a["planet"], a["kind"]):
            old.sample_kappa(a["planet"], lo, hi, **p3.RECIPE)
    return calls


@pytest.mark.parametrize("table", list(CASES))
def test_recipe_grids_match_old_scenario(table, monkeypatch):
    how, a = CASES[table][1]
    old_calls = _old_kappa_calls(how, a, monkeypatch)
    assert old_calls
    recipe = _load(table)
    new_calls = build_mod.kappa_call_args(recipe)
    _same_calls(_without_lines(new_calls), _as_kappa_grid_calls(old_calls), table)
    _check_lines(new_calls, recipe)


@pytest.mark.parametrize("split", [False, True])
def test_phase3_pieces_match_frozen_get_kappa(split, monkeypatch, tmp_path):
    """``_phase3_pieces`` reproduces the frozen get_kappa's calls, with and
    without the split (run at a coarse dnu, so it can run)."""
    monkeypatch.setitem(p3.RECIPE, "dnu", COARSE_DNU["sw"])
    monkeypatch.setattr(p3, "SPLIT_GB", 0.0 if split else 1e9)
    monkeypatch.setattr(p3, "KAPPA_DIR", tmp_path / "kappa")
    frozen, mirror = [], []
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(frozen, _random))
    p3.get_kappa("trappist1e_hab1", "sw")
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(mirror, _random))
    for lo, hi in _phase3_pieces("trappist1e_hab1", "sw"):
        old.sample_kappa("trappist1e_hab1", lo, hi, **p3.RECIPE)
    assert len(frozen) == (2 if split else 1)
    _same_calls(mirror, frozen, f"split={split}")


def test_only_hab1_sw_splits():
    splits = {(pl, k) for pl in p3.PLANETS for k in ("lw", "sw") if _phase3_splits(pl, k)}
    assert splits == {("trappist1e_hab1", "sw")}
    assert _load("trappist1e_hab1_sw").kappa_split_cm1 == p3.SPLIT_NU
    for table in CASES:
        if table.startswith("trappist1e_hab1_sw"):
            continue
        assert _load(table).kappa_split_cm1 is None


# ---------------------------------------------------------------------------
# table-writer calls
# ---------------------------------------------------------------------------

def _old_writes(table, how, a, dnu, monkeypatch, tmp_path):
    calls, writes = [], []
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(calls, _random))
    monkeypatch.setattr(old, "write_lw_table", _recorder(writes, "lw"))
    monkeypatch.setattr(old, "write_sw_table", _recorder(writes, "sw"))
    monkeypatch.chdir(REPO)
    path = str(tmp_path / "old" / f"{table}.nc")
    if how == "driver":
        old.build_table(a["scenario"], a["kind"], path, ngpt=a["ngpt"], dnu=dnu,
                        line_shape=a["line_shape"], binning=a["binning"],
                        decouple_continuum=a["decouple_continuum"])
    else:
        planet, kind = a["planet"], a["kind"]
        split = _phase3_splits(planet, kind)
        monkeypatch.setitem(p3.RECIPE, "dnu", dnu)
        monkeypatch.setattr(p3, "SPLIT_GB", 0.0 if split else 1e9)
        monkeypatch.setattr(p3, "KAPPA_DIR", tmp_path / "kappa")
        kappa, nu_grid = p3.get_kappa(planet, kind)
        edges = old._default_edges(old.SCENARIOS[planet], kind)   # p3.jobs_for "shipped"
        old.write_table_from_kappa(planet, kind, kappa, nu_grid, edges, a["ngpt"], path,
                                   solar_band_flux=None, attrs={"built_by": "frozen"})
    return calls, writes


@pytest.mark.parametrize("table", list(CASES))
def test_writer_args_match_old(table, monkeypatch, tmp_path):
    how, a = CASES[table][1]
    recipe = _load(table)
    dnu = a["dnu"] if table.startswith("titan") else COARSE_DNU[recipe.kind]
    old_calls, old_w = _old_writes(table, how, a, dnu, monkeypatch, tmp_path)

    new_calls, new_w = [], []
    _quiet_build(monkeypatch)
    monkeypatch.setattr(build_mod, "kappa_grid", _fake_kappa_grid(new_calls, _random))
    monkeypatch.setattr(build_mod, "write_lw_table", _recorder(new_w, "lw"))
    monkeypatch.setattr(build_mod, "write_sw_table", _recorder(new_w, "sw"))
    monkeypatch.chdir(tmp_path)      # the recipes' paths must not depend on the cwd
    coarse = dataclasses.replace(recipe, dnu_cm1=dnu)
    path = build_mod.build(coarse, str(tmp_path / "new"))

    assert Path(path).name == f"{table}.nc"
    _same_calls(_without_lines(new_calls), _as_kappa_grid_calls(old_calls), f"{table} kappa")
    _same_calls(build_mod.kappa_call_args(coarse), new_calls, f"{table} kappa_call_args")
    assert len(new_w) == len(old_w) == 1
    (nk, npath, nkw), (ok, _, okw) = new_w[0], old_w[0]
    assert nk == ok == recipe.kind
    assert npath == path
    nkw, okw = dict(nkw), dict(okw)
    assert "build_command" in nkw.pop("attrs")     # provenance differs by design
    okw.pop("attrs")
    # The source names the recipe, not linepyline: it differs by design.
    assert nkw.pop("source") == f"spectral:{CASES[table][0]}"
    assert okw.pop("source").startswith("linepyline:")
    _same(nkw, okw, f"{table} writer")


# ---------------------------------------------------------------------------
# the recipe parser and an end-to-end build
# ---------------------------------------------------------------------------

TOY = """
format = "cork"
kind = "lw"
name = "toy_lw"
[bands]
edges_cm1 = [10.0, 40.0, 100.0]
[lines.CO2]
cutoff_cm1 = 100.0
line_profile = "voigt"
[cork]
ngpt = 2
dnu_cm1 = 1.0
background_gas = "N2"
composition = {CO2 = 1.0e-3}
T_grid_K = [200.0, 300.0]
p_grid_Pa = {logspace = [3.0, 5.0, 2]}
"""


def _write(tmp_path, text, name="toy_lw.toml"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_toy_recipe_parses(tmp_path):
    r = unified.load(_write(tmp_path, TOY))
    assert type(r).__name__ == "CorkRecipe"
    assert r.kind == "lw" and r.ngpt == 2 and r.composition == {"CO2": 1.0e-3}
    assert r.lines == {"CO2": LineSettings(cutoff_cm1=100.0, chi_factor=None,
                                           subtract_cutoff=False, isotopologues="all",
                                           sha256=None)}
    np.testing.assert_array_equal(r.band_edges, [10.0, 40.0, 100.0])
    np.testing.assert_array_equal(r.p_grid, np.logspace(3.0, 5.0, 2))
    assert r.h2o_vmr_grid is None and r.co2_vmr_grid is None
    assert r.source_attr == "spectral:toy_lw"
    assert r.kappa_dtype == "float64" and r.kappa_range_cm1 is None
    assert r.include_mtckd_continuum is True and r.decouple_continuum is False


@pytest.mark.parametrize("edit, match", [
    (("ngpt = 2", "ngpt = 2\nnpgt = 2"), r"cork\.npgt"),
    (("[cork]", "[lines.H2O]\ncutoff_cm1 = 25.0\n[cork]"), r"\[lines\.H2O\].*not an absorber"),
    (("dnu_cm1 = 1.0", "dnu_cm1 = 1.0\ntoa_irradiance_W_m2 = 1361.0"),
     r"toa_irradiance_W_m2.*sw"),
    (('background_gas = "N2"', ""), r"background_gas"),
    (("T_grid_K = [200.0, 300.0]", "T_grid_K = {linspace = [200.0, 300.0]}"), r"T_grid_K"),
    (("dnu_cm1 = 1.0", "dnu_cm1 = 1.0\nco2_vmr_grid = [1e-4, 1e-3]"), r"co2_vmr_grid"),
    (("dnu_cm1 = 1.0", "dnu_cm1 = 1.0\ndecouple_continuum = true"), r"decouple_continuum"),
    (("edges_cm1 = [10.0, 40.0, 100.0]", 'from_reference = "x"'), r"bands\.from_reference"),
    (("edges_cm1 = [10.0, 40.0, 100.0]", "edges_cm1 = [10.0, 40.0, 100.0]\nexclude = {1 = [2]}"),
     r"bands\.exclude"),
    (("edges_cm1 = [10.0, 40.0, 100.0]\n", ""), r"bands\.edges_cm1"),
    (("[cork]", '[weighting]\nkind = "planck"\nenhance = true\n[cork]'), r"weighting\.enhance"),
    (("[cork]", '[socrates]\ngrid = "x"\n[cork]'), r"\[socrates\]"),
    (("[cork]", '[continua.N2-N2]\nsource = "hitran_cia"\nfile = "x.cia"\n'
                '[continua.N2-N2.socrates]\nfoo = 1\n[cork]'), r"continua\.N2-N2\.socrates"),
    # linepyline's options are gone: the [lines] tables say how lines are computed.
    (("dnu_cm1 = 1.0", 'dnu_cm1 = 1.0\nline_shape = "pseudovoigt"'),
     r"cork\.line_shape.*\[lines\.GAS\]"),
    (("dnu_cm1 = 1.0", "dnu_cm1 = 1.0\nbinning = false"), r"cork\.binning.*\[lines\.GAS\]"),
    # every absorber has one [lines.GAS] table, with a cut-off
    (('[lines.CO2]\ncutoff_cm1 = 100.0\nline_profile = "voigt"\n', ""),
     r"CO2.*no \[lines\.CO2\]"),
    (("cutoff_cm1 = 100.0\n", ""), r"lines\.CO2.*cutoff_cm1"),
    (("cutoff_cm1 = 100.0", "cutoff_cm1 = -1.0"), r"lines\.CO2\.cutoff_cm1"),
    (("cutoff_cm1 = 100.0", 'cutoff_cm1 = 100.0\nsource = "linepyline"'),
     r"lines\.CO2\.source.*hitran"),
    (("cutoff_cm1 = 100.0", "cutoff_cm1 = 100.0\nself_broadening_fractions = [0.0, 1.0]"),
     r"lines\.CO2\.self_broadening_fractions"),
    (("cutoff_cm1 = 100.0", "cutoff_cm1 = 100.0\nsource_by_band = {1 = \"x.par\"}"),
     r"lines\.CO2\.source_by_band"),
    (('line_profile = "voigt"', 'line_profile = "lorentz"'), r"lines\.CO2\.line_profile"),
    (("cutoff_cm1 = 100.0", 'cutoff_cm1 = 100.0\nisotopologues = "main"'),
     r"lines\.CO2\.isotopologues"),
    (("[cork]", "[lines.CO2.cork]\nfoo = 1\n[cork]"), r"\[lines\.CO2\.cork\]"),
    (("composition = {CO2 = 1.0e-3}", "composition = {CO2 = 1.0e-3, H2O = 1e-3}\n"
      "h2o_vmr_grid = [1e-4, 1e-3]"), r"H2O.*composition.*h2o_vmr_grid"),
])
def test_bad_recipes_name_the_key(tmp_path, edit, match):
    with pytest.raises(ValueError, match=match):
        unified.load(_write(tmp_path, TOY.replace(*edit)))


def test_sw_needs_stellar_weighting(tmp_path):
    sw = (TOY.replace('kind = "lw"', 'kind = "sw"').replace('"toy_lw"', '"toy_sw"')
          + "toa_irradiance_W_m2 = 1361.0\nmean_molar_mass_g = 28.0\n"
            "rayleigh_refractivity = 2.97e-4\n")
    with pytest.raises(ValueError, match="weighting"):
        unified.load(_write(tmp_path, sw, "toy_sw.toml"))
    star = REPO / "climt/_data/cork/stellar_spectra/sun.npz"
    ok = sw.replace("[cork]", f'[weighting]\nkind = "stellar"\nfile = "{star}"\n[cork]')
    r = unified.load(_write(tmp_path, ok, "toy_sw.toml"))
    assert r.stellar_file == str(star) and r.toa_irradiance_W_m2 == 1361.0
    with pytest.raises(ValueError, match="weighting.kind"):
        unified.load(_write(tmp_path, ok.replace('kind = "stellar"', 'kind = "planck"'),
                            "toy_sw.toml"))


def test_toy_build_writes_a_table(tmp_path, monkeypatch):
    _quiet_build(monkeypatch)
    monkeypatch.setattr(build_mod, "kappa_grid", _fake_kappa_grid([], _random))
    recipe_path = _write(tmp_path, TOY)
    path = build_mod.build(unified.load(recipe_path), str(tmp_path / "out"))
    assert path == os.path.join(str(tmp_path / "out"), "toy_lw.nc")
    with netcdf_file(path, "r", mmap=False) as nc:
        attrs = {k: (v.decode() if isinstance(v, bytes) else v)
                 for k, v in nc._attributes.items()}
        assert nc.variables["k_coefficients"].shape == (1, 2, 2, 2, 2)
    assert attrs["source"] == "spectral:toy_lw"
    assert attrs["build_command"].startswith("python -m scripts.spectral build ")
    assert attrs["recipe_sha256"] == hashlib.sha256(Path(recipe_path).read_bytes()).hexdigest()
    assert attrs["numba_threads"] == 1


def test_build_records_data_provenance(tmp_path, monkeypatch, capsys):
    """The table records the fetched line file of each gas (name, sha256,
    fetch date, HITRAN edition), the MT_CKD file and the citations, and the
    kappa is computed from exactly the recorded files (their sha256 pinned in
    the line settings). Nothing names linepyline. HITRANonline is faked."""
    import json
    import hapi
    from scripts.spectral.data import hitran, mtckd
    from tests.spectral.data.test_hitran import FakeFetch

    monkeypatch.setattr(hitran, "fetch_lines", _REAL_FETCH)
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "cache"))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)      # the fetch is faked
    fetch = FakeFetch()
    monkeypatch.setattr(hapi, "fetch_by_ids", fetch)
    monkeypatch.setattr(mtckd, "mtckd_path",
                        lambda offline=None: tmp_path / "cache" / "mtckd" / mtckd.MTCKD_NAME)
    monkeypatch.setattr(build_mod, "set_numba_threads", lambda requested=None: 1)
    calls = []
    monkeypatch.setattr(build_mod, "kappa_grid", _fake_kappa_grid(calls, _random))
    moist = (TOY.replace("[cork]", "[lines.H2O]\ncutoff_cm1 = 25.0\n[cork]")
                .replace("composition = {CO2 = 1.0e-3}",
                         "composition = {CO2 = 1.0e-3}\nh2o_vmr_grid = [1e-4, 1e-2]"))
    path = build_mod.build(unified.load(_write(tmp_path, moist)), str(tmp_path / "out"))
    with netcdf_file(path, "r", mmap=False) as nc:
        attrs = {k: (v.decode() if isinstance(v, bytes) else v)
                 for k, v in nc._attributes.items()}
    assert len(fetch.calls) == 2                        # one fetch per gas
    assert len(calls) == 1
    for gas, cut in (("CO2", 100.0), ("H2O", 25.0)):
        par = hitran.fetch_lines(gas, max(0.0, 10.0 - cut), 100.0 + cut)  # the cached file
        side = json.loads(Path(str(par) + ".json").read_text())
        assert attrs[f"lines_{gas}_file"] == par.name
        assert attrs[f"lines_{gas}_sha256"] == side["sha256"]
        assert attrs[f"lines_{gas}_fetched_utc"] == side["fetched_utc"]
        assert attrs[f"lines_{gas}_hitran_edition"] == side["hitran_edition"]
        assert attrs[f"lines_{gas}_isotopologues"] == "all"
        assert attrs[f"lines_{gas}_cutoff_cm1"] == cut
        assert attrs[f"lines_{gas}_line_profile"] == "voigt"
        assert calls[0]["lines"][gas].sha256 == side["sha256"]
    assert len(fetch.calls) == 2                        # the cache served the rest
    assert attrs["mtckd_file"] == mtckd.MTCKD_NAME
    assert attrs["mtckd_sha256"] == mtckd.MTCKD_SHA256
    assert "Gordon" in attrs["citation"] and "Mlawer" in attrs["citation"]
    assert attrs["source"] == "spectral:toy_lw"
    # The build log (stdout) carries the citations and the data provenance,
    # before the kappa sampling starts.
    log = capsys.readouterr().out
    for cite in attrs["citation"].split("; "):
        assert cite in log
    for gas in ("CO2", "H2O"):
        assert attrs[f"lines_{gas}_file"] in log and attrs[f"lines_{gas}_sha256"] in log
    assert attrs["mtckd_sha256"] in log
    assert log.index("Gordon") < log.index("sampling kappa")
    assert not any("linepyline" in f"{k}={v}" for k, v in attrs.items())


@pytest.mark.parametrize("table", ["trappist1e_hab1_sw", "earth_hifi_lw", "mars_sw"])
def test_resolved_line_files_cover_every_call(table, monkeypatch, tmp_path):
    """``resolve_data`` fetches each gas once over a range that covers every
    kappa call's grid widened by the cut-off, so no call needs another file
    (with the sha256 pinned, it would find none). Hab1 SW is sampled in two
    pieces whose last point lies a rounding error above the one-piece grid's.
    Earth LW starts at 10 cm-1, so its ranges start at 0, not below."""
    from scripts.spectral.data import hitran
    recipe = _load(table)
    fetched = {}

    def fetch(gas, lo, hi, *, isotopologues="all", sha256=None, offline=None):
        fetched[gas] = (lo, hi)
        return tmp_path / f"{gas}.par"
    monkeypatch.setattr(hitran, "fetch_lines", fetch)
    monkeypatch.setattr(hitran, "provenance", lambda path: {
        "sha256": "0" * 64, "nu_min": 0.0, "nu_max": 1.0})
    monkeypatch.setattr(build_mod.mtckd, "mtckd_path", lambda offline=None: tmp_path / "m.nc")
    pinned, _ = build_mod.resolve_data(recipe)
    assert set(fetched) == set(recipe.lines)
    for kw in build_mod.kappa_call_args(pinned):
        for gas, s in kw["lines"].items():
            lo, hi = fetched[gas]
            assert lo == max(0.0, lo)
            assert lo <= max(0.0, kw["nu_grid"][0] - s.cutoff_cm1)
            assert hi >= kw["nu_grid"][-1] + s.cutoff_cm1
            assert s.sha256 == "0" * 64


def test_scenario_view_matches_old_registry():
    """``CorkRecipe.scenario()``, the old SCENARIOS-style dict that experiment
    scripts read, agrees with the frozen registry."""
    for table, (stem, (how, a)) in CASES.items():
        name = a.get("scenario") or a["planet"]
        cfg, want = _load(table).scenario(), old.SCENARIOS[name]
        for k in ("background_gas", "absorbers", "h2o_vmr_grid", "T_grid", "p_grid"):
            _same(cfg[k], want[k], f"{table}.{k}")
        _same(cfg.get("co2_vmr_grid"), want.get("co2_vmr_grid"), f"{table}.co2_vmr_grid")
        _same(cfg[f"{_load(table).kind}_band_edges"],
              old._default_edges(want, _load(table).kind), f"{table} edges")


# ---------------------------------------------------------------------------
# the old entry point
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("args, want", [
    (["--scenario", "earth_hifi", "--kind", "lw", "--ngpt", "8"], ["earth_hifi_lw.toml"]),
    (["--scenario", "mars", "--kind", "sw", "--ngpt", "2,8"],
     ["mars_sw_g2.toml", "mars_sw_g8.toml"]),
    ([], []),
])
def test_old_driver_is_a_stub(args, want):
    """The old command builds nothing: it prints the new one and exits 2."""
    import subprocess
    import sys
    res = subprocess.run([sys.executable, str(REPO / "scripts" / "generate_cork_tables_linepyline.py"),
                          *args, "--output", "never_written.nc"],
                         capture_output=True, text=True, cwd=REPO)
    assert res.returncode == 2
    assert "python -m scripts.spectral build" in res.stderr
    for stem in want:
        assert f"scripts/spectral/recipes/cork/{stem}" in res.stderr
    assert not (REPO / "never_written.nc").exists()


# ---------------------------------------------------------------------------
# Phase 3's build_tables.py (kept for its experiment tables): bounded memory
# ---------------------------------------------------------------------------

def _new_build_tables():
    import importlib.util
    path = REPO / "scripts" / "experiments" / "socrates_phase3" / "build_tables.py"
    spec = importlib.util.spec_from_file_location("_p3_build_tables_new", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("variant", ["default", "nocont"])
@pytest.mark.parametrize("planet, kind, split", [
    ("trappist1e_hab1", "sw", True), ("trappist1e_hab2", "lw", False)])
def test_build_tables_split_writes_through_memmap(planet, kind, split, variant,
                                                  monkeypatch, tmp_path):
    """With kappa_split_cm1, build_tables.get_kappa samples each piece straight
    into a float32 ``open_memmap`` file (never one in-memory array), as the
    frozen script did; without it, no memmap. Either way it samples the frozen
    script's grids, and, given the same kappa from the faked samplers, returns
    the same float32 kappa (coarse dnu), for recipe R and for the ``nocont``
    variant (MT_CKD off)."""
    bt = _new_build_tables()
    dnu = COARSE_DNU[kind]
    real_recipe = bt.recipe
    assert (real_recipe(planet, kind).kappa_split_cm1 is not None) == split
    monkeypatch.setattr(bt, "recipe", lambda p, k, v="default": dataclasses.replace(
        real_recipe(p, k, v), dnu_cm1=dnu))
    monkeypatch.setattr(bt, "KAPPA_DIR", tmp_path / "new")

    memmaps, sample_outs = [], []
    real_open = np.lib.format.open_memmap

    def spy_open(*a, **k):
        m = real_open(*a, **k)
        if k.get("mode") == "w+":            # np.load(mmap_mode="r") reads through it too
            memmaps.append((a, k, m))
        return m
    monkeypatch.setattr(np.lib.format, "open_memmap", spy_open)
    real_sample = build_mod.sample_kappa

    def spy_sample(recipe, out=None):
        sample_outs.append(out)
        return real_sample(recipe, out=out)
    monkeypatch.setattr(build_mod, "sample_kappa", spy_sample)
    new_calls = []
    monkeypatch.setattr(build_mod, "kappa_grid", _fake_kappa_grid(new_calls, _random))
    kappa, nu = bt.get_kappa(planet, kind, variant)
    assert {kw["mtckd"] for kw in new_calls} == {variant == "default"}
    _check_lines(new_calls, real_recipe(planet, kind))

    if split:
        assert len(memmaps) == 1 and len(new_calls) == 2
        a, k, m = memmaps[0]
        assert k["dtype"] == np.float32 and k["shape"] == bt.kappa_shape(planet, kind)
        assert sample_outs == [m]            # the pieces went into the memmap
        assert isinstance(kappa, np.memmap)  # read back from the file
    else:
        assert memmaps == [] and sample_outs == [None] and len(new_calls) == 1

    # the frozen script, same dnu, same fake kernel
    monkeypatch.setattr(np.lib.format, "open_memmap", real_open)
    monkeypatch.setitem(p3.RECIPE, "dnu", dnu)
    monkeypatch.setitem(p3.NOCONT_RECIPE, "dnu", dnu)
    monkeypatch.setattr(p3, "SPLIT_GB", 0.0 if split else 1e9)
    monkeypatch.setattr(p3, "KAPPA_DIR", tmp_path / "old")
    old_calls = []
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(old_calls, _random))
    want, want_nu = p3.get_kappa(planet, kind, variant)
    _same_calls(_without_lines(new_calls), _as_kappa_grid_calls(old_calls),
                f"{planet}_{kind} {variant} kappa")
    # The kappa cache is named as before but for the recipe tag, which names
    # the shared engine, so a linepyline-sampled cache file is never reused.
    tag, old_tag = ((bt.NOCONT_TAG, p3.NOCONT_TAG) if variant == "nocont"
                    else (bt.RECIPE_TAG, p3.RECIPE_TAG))
    assert tag != old_tag and "lbl" in tag
    assert sorted(os.listdir(tmp_path / "new")) == sorted(
        f.replace(old_tag, tag) for f in os.listdir(tmp_path / "old"))
    assert kappa.dtype == want.dtype == np.float32
    assert np.array_equal(np.asarray(kappa), np.asarray(want))
    assert np.array_equal(nu, want_nu)


def _fake_resolve(seen):
    """resolve_data stand-in: pins a fake sha256 and returns one data attr."""
    def resolve(recipe):
        pinned = {g: s._replace(sha256="f" * 64) for g, s in recipe.lines.items()}
        seen.append(recipe.path)
        return dataclasses.replace(recipe, lines=pinned), {"lines_CO2_sha256": "f" * 64,
                                                           "citation": "C"}
    return resolve


def test_build_tables_run_records_data_provenance(monkeypatch, tmp_path):
    """build_tables.run samples with the resolved recipe (line files pinned)
    and writes the data provenance into every table it builds."""
    bt = _new_build_tables()
    _socrates_files_or_skip(bt)
    seen, got, writes = [], [], []
    monkeypatch.setattr(build_mod, "resolve_data", _fake_resolve(seen))

    def get_kappa(planet, kind, variant="default", r=None):
        got.append(r)
        return np.zeros(bt.kappa_shape(planet, kind)), np.zeros(1)
    monkeypatch.setattr(bt, "get_kappa", get_kappa)
    monkeypatch.setattr(build_mod, "write_table_from_kappa",
                        lambda r, *a, attrs=None, **k: writes.append((r, attrs)))
    monkeypatch.setattr(bt, "REPO", Path("/"))             # run() prints paths relative to it
    monkeypatch.setattr(bt, "TABLE_DIR", tmp_path / "tables")
    n = bt.run("trappist1e_hab2", "lw")
    assert n == len(writes) > 0 and len(seen) == 1
    assert got[0].lines["CO2"].sha256 == "f" * 64
    for r, attrs in writes:
        assert r.lines["CO2"].sha256 == "f" * 64
        assert attrs["lines_CO2_sha256"] == "f" * 64 and attrs["citation"] == "C"
        assert attrs["built_by"].endswith("build_tables.py")


def test_tour_spectrum_script_records_data_provenance(monkeypatch, tmp_path):
    """generate_tour_spectrum_table.py builds from the resolved recipe and
    writes the data provenance."""
    import importlib.util
    path = REPO / "scripts" / "generate_tour_spectrum_table.py"
    spec = importlib.util.spec_from_file_location("_tour_spectrum", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    seen, built = [], []
    monkeypatch.setattr(mod, "resolve_data", _fake_resolve(seen))

    def build_table(r, out, attrs=None):
        built.append((r, attrs))
        Path(out).write_bytes(b"")
    monkeypatch.setattr(mod, "build_table", build_table)
    out = tmp_path / "tour.nc"
    monkeypatch.setattr(sys, "argv", ["x", "--output", str(out), "--nsub", "1",
                                      "--co2-nodes", "2"])
    mod.main()
    (r, attrs), = built
    assert len(seen) == 1 and r.name == "tour"
    assert r.lines["H2O"].sha256 == r.lines["CO2"].sha256 == "f" * 64
    assert attrs == {"lines_CO2_sha256": "f" * 64, "citation": "C"}


def _socrates_files_or_skip(bt):
    import spectral_text as st      # on sys.path once build_tables.py is loaded
    for planet in bt.PLANETS:
        for kind in ("lw", "sw"):
            path = bt.socrates_path(st.PLANET_FILES[planet][kind])
            if not path.exists():
                pytest.skip(f"SOCRATES spectral file {path} not in the cache "
                            "(CLIMT_SOCRATES_CACHE)")


@pytest.mark.parametrize("variant", ["default", "soc_g32", "nocont"])
def test_build_tables_jobs_match_frozen(variant):
    """Every table build_tables.py writes, per --variant: the same file name,
    band edges, g-points, SW band fluxes on SOCRATES's edges and edges source
    as the frozen script (which reads its edges from the old registry)."""
    bt = _new_build_tables()
    _socrates_files_or_skip(bt)
    assert bt.VARIANTS == p3.VARIANTS
    n = 0
    for planet in p3.PLANETS:
        for kind in ("lw", "sw"):
            new, want = bt.jobs_for(planet, kind, variant), p3.jobs_for(planet, kind, variant)
            where = f"{planet}_{kind} {variant}"
            assert len(new) == len(want), where
            for (np_, ne, nn, nf, ns), (op, oe, on, of, os_) in zip(new, want):
                if op.parent == p3.TABLE_DIR:
                    op = bt.TABLE_DIR / op.name      # the frozen copy's TABLE_DIR is in tests/
                assert np_ == op, where
                _same(np.asarray(ne), np.asarray(oe), f"{where} {op.name} edges")
                _same((nn, nf, ns), (on, of, os_), f"{where} {op.name}")
                n += 1
    assert n == {"default": 30, "soc_g32": 3, "nocont": 6}[variant]


def _line_variants():
    import importlib.util
    path = REPO / "scripts" / "experiments" / "socrates_phase3" / "line_variants.py"
    spec = importlib.util.spec_from_file_location("_p3_line_variants", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("variant, cutoff, iso", [
    ("cut25_iso1", 25.0, [1]), ("cut100", 100.0, [1]), ("alliso", 25.0, "all"),
    ("cut100_alliso", 100.0, "all")])
@pytest.mark.parametrize("planet, kind", [("trappist1e_hab2", "lw"), ("mars", "sw")])
def test_line_variants_match_old_driver(planet, kind, variant, cutoff, iso,
                                        monkeypatch, tmp_path):
    """line_variants.py samples recipe R in one float64 piece over the union
    range with the variant's CO2 cut-off and isotopologues (the other gases
    as the recipe), and, given the same kappa, writes the SOC-edged g8 table
    the old driver's ``sample_kappa(planet, lo, hi, **RECIPE)`` and
    ``write_table_from_kappa`` wrote (coarse dnu, faked samplers)."""
    lv = _line_variants()
    _socrates_files_or_skip(lv.bt)
    dnu = COARSE_DNU[kind]
    real_recipe = lv.bt.recipe
    monkeypatch.setattr(lv.bt, "recipe", lambda p, k, v="default": dataclasses.replace(
        real_recipe(p, k, v), dnu_cm1=dnu))
    monkeypatch.setattr(lv.bt, "TABLE_DIR", tmp_path / "new")
    new_calls, new_w = [], []
    monkeypatch.setattr(build_mod, "kappa_grid", _fake_kappa_grid(new_calls, _random))
    monkeypatch.setattr(build_mod, "write_lw_table", _recorder(new_w, "lw"))
    monkeypatch.setattr(build_mod, "write_sw_table", _recorder(new_w, "sw"))
    monkeypatch.chdir(tmp_path)
    seen = []
    monkeypatch.setattr(build_mod, "resolve_data", _fake_resolve(seen))
    lv.build(planet, kind, variant)
    assert len(seen) == 1

    old_calls, old_w = [], []
    monkeypatch.setattr(old, "sample_kappa_grid", _fake_sampler(old_calls, _random))
    monkeypatch.setattr(old, "write_lw_table", _recorder(old_w, "lw"))
    monkeypatch.setattr(old, "write_sw_table", _recorder(old_w, "sw"))
    monkeypatch.chdir(REPO)
    lo, hi = p3.RANGES[kind]
    kappa, nu = old.sample_kappa(planet, lo, hi, **dict(p3.RECIPE, dnu=dnu))
    edges, flux, src = p3.soc_edges(planet, kind)
    old.write_table_from_kappa(planet, kind, kappa, nu, edges, 8, "unused.nc",
                               solar_band_flux=flux, attrs={})

    _same_calls(_without_lines(new_calls), _as_kappa_grid_calls(old_calls),
                f"{planet}_{kind} kappa")
    r = real_recipe(planet, kind)
    want = {g: s._replace(subtract_cutoff=(g == "H2O"))
            for g, s in r.lines.items()}
    want["CO2"] = want["CO2"]._replace(cutoff_cm1=cutoff, isotopologues=iso)
    want = {g: s._replace(sha256="f" * 64) for g, s in want.items()}
    assert new_calls[0]["lines"] == want
    assert len(new_w) == len(old_w) == 1
    (nk, npath, nkw), (ok, _, okw) = new_w[0], old_w[0]
    assert nk == ok == kind
    assert Path(npath) == tmp_path / "new" / f"{planet}_{kind}_soc_g8_{variant}.nc"
    nkw, okw = dict(nkw), dict(okw)
    nattrs = nkw.pop("attrs")
    assert f"CO2 cutoff {cutoff:g} cm^-1" in nattrs["recipe"]
    assert nattrs["lines_CO2_sha256"] == "f" * 64 and nattrs["citation"] == "C"
    okw.pop("attrs")
    assert nkw.pop("source") == f"spectral:{Path(r.path).stem}"
    okw.pop("source")
    _same(nkw, okw, f"{planet}_{kind} writer")
