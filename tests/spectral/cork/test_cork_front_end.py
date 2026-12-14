"""Stage 1 identity check for CORK: the recipes plus the new back end make the
same calls as the code that built each shipped linepyline table.

Two old code paths built the shipped tables (frozen copies, tests only):

- ``_old_driver.build_table`` (``scripts/generate_cork_tables_linepyline.py``):
  ``earth_low_res_lw`` (MANIFEST: verified command) and ``titan_{lw,sw}``
  (MANIFEST: inferred command);
- ``_old_phase3_build_tables`` (``scripts/experiments/socrates_phase3/build_tables.py``):
  the 18 Mars and TRAPPIST-1e tables, ``_g2``/``_g8`` and the default copy of
  ``_g8``. It samples kappa once over a union range (SW 500-50000 cm-1), stores
  it as float32, samples in two halves above 6 GB (Hab1 SW), then writes each
  table through the old driver's ``write_table_from_kappa``.

linepyline's kernels never run here: ``sample_kappa_grid`` is replaced by a
fake in both the old and the new code.

- ``test_recipe_matches_old_scenario``: the ``sample_kappa_grid`` keyword
  arguments at the recipes' real settings. The fake returns zero-stride zeros
  and the table writing is skipped, so the large grids cost no memory.
- ``test_writer_args_match_old``: the ``write_lw_table``/``write_sw_table``
  arguments, the fake returning seeded random kappa of the right shape. To keep
  the arrays small, every case but Titan runs at a coarser dnu, set the same
  way in the old and the new code; the real dnu is covered by the first test.

Phase 3's own scripts, kept for its experiment tables, are checked against the
frozen build_tables.py (f6784629) the same way: get_kappa for recipe R and the
``nocont`` variant, the job list of each ``--variant``, and line_variants.py
against the old driver's ``sample_kappa``/``write_table_from_kappa``.
"""
from __future__ import annotations

import dataclasses
import hashlib
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.io import netcdf_file

from scripts.spectral import recipe as unified
from scripts.spectral.cork import build as build_mod
from tests.spectral.cork import _old_driver as old
from tests.spectral.cork import _old_phase3_build_tables as p3

REPO = Path(__file__).resolve().parents[3]
RECIPES = REPO / "scripts" / "spectral" / "recipes" / "cork"
SHIPPED = REPO / "climt" / "_data" / "cork" / "correlated_k"

# shipped table -> (recipe stem, (old code path, its arguments))
CASES = {
    "earth_low_res_lw": ("earth_hifi_lw", ("driver", dict(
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

COARSE_DNU = {"lw": 5.0, "sw": 25.0}


@pytest.fixture(autouse=True)
def _no_real_kernel(monkeypatch):
    """Belt and braces: the real sampler fails loudly if anything reaches it."""
    from scripts.spectral.cork import kappa_sampling

    def refuse(*a, **k):
        raise AssertionError("the real sample_kappa_grid ran (it calls linepyline's "
                             "rtm.get_kappa_hitran); every test here must fake it")
    monkeypatch.setattr(kappa_sampling, "sample_kappa_grid", refuse)
    monkeypatch.setattr(old, "sample_kappa_grid", refuse)
    monkeypatch.setattr(build_mod, "sample_kappa_grid", refuse)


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
    def fake(**kw):
        calls.append(kw)
        return fill(len(calls) - 1, _kappa_shape(kw))
    return fake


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
    stem = CASES[table][0]
    return unified.load(str(RECIPES / f"{stem}.toml"))


def _quiet_build(monkeypatch):
    """The new build without numba thread setting or a linepyline import."""
    monkeypatch.setattr(build_mod, "set_numba_threads", lambda requested=None: 1)
    monkeypatch.setattr(build_mod, "linepyline_provenance", lambda: {})


# ---------------------------------------------------------------------------
# coverage
# ---------------------------------------------------------------------------

def _source_attr(path):
    with netcdf_file(str(path), "r", mmap=False) as nc:
        v = nc._attributes.get("source", b"")
    return v.decode() if isinstance(v, bytes) else str(v)


def test_every_linepyline_table_has_a_recipe():
    """Every shipped table whose source is linepyline is a case, and every
    CORK recipe is one."""
    built = {p.stem for p in SHIPPED.glob("*.nc") if _source_attr(p).startswith("linepyline:")}
    assert built == set(CASES)
    assert {p.stem for p in RECIPES.glob("*.toml")} == {v[0] for v in CASES.values()}
    for table in CASES:
        r = _load(table)
        assert r.name == table
        assert r.source_attr == _source_attr(SHIPPED / f"{table}.nc")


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
def test_recipe_matches_old_scenario(table, monkeypatch):
    how, a = CASES[table][1]
    old_calls = _old_kappa_calls(how, a, monkeypatch)
    assert old_calls
    new_calls = build_mod.kappa_call_args(_load(table))
    _same_calls(new_calls, old_calls, table)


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
    monkeypatch.setattr(build_mod, "sample_kappa_grid", _fake_sampler(new_calls, _random))
    monkeypatch.setattr(build_mod, "write_lw_table", _recorder(new_w, "lw"))
    monkeypatch.setattr(build_mod, "write_sw_table", _recorder(new_w, "sw"))
    monkeypatch.chdir(tmp_path)      # the recipes' paths must not depend on the cwd
    coarse = dataclasses.replace(recipe, dnu_cm1=dnu)
    path = build_mod.build(coarse, str(tmp_path / "new"))

    assert Path(path).name == f"{table}.nc"
    _same_calls(new_calls, old_calls, f"{table} kappa")
    _same_calls(build_mod.kappa_call_args(coarse), new_calls, f"{table} kappa_call_args")
    assert len(new_w) == len(old_w) == 1
    (nk, npath, nkw), (ok, _, okw) = new_w[0], old_w[0]
    assert nk == ok == recipe.kind
    assert npath == path
    nkw, okw = dict(nkw), dict(okw)
    assert "build_command" in nkw.pop("attrs")     # provenance differs by design
    okw.pop("attrs")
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
[cork]
ngpt = 2
dnu_cm1 = 1.0
line_shape = "pseudovoigt"
binning = false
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
    np.testing.assert_array_equal(r.band_edges, [10.0, 40.0, 100.0])
    np.testing.assert_array_equal(r.p_grid, np.logspace(3.0, 5.0, 2))
    assert r.h2o_vmr_grid is None and r.co2_vmr_grid is None
    assert r.source_attr == "spectral:toy_lw"
    assert r.kappa_dtype == "float64" and r.kappa_range_cm1 is None
    assert r.include_mtckd_continuum is True and r.decouple_continuum is False


@pytest.mark.parametrize("edit, match", [
    (("ngpt = 2", "ngpt = 2\nnpgt = 2"), r"cork\.npgt"),
    (("[cork]", "[lines.H2O]\ncutoff_cm1 = 25.0\n[cork]"), r"\[lines\.H2O\]"),
    (("binning = false", "binning = false\ntoa_irradiance_W_m2 = 1361.0"),
     r"toa_irradiance_W_m2.*sw"),
    (('background_gas = "N2"', ""), r"background_gas"),
    (("T_grid_K = [200.0, 300.0]", "T_grid_K = {linspace = [200.0, 300.0]}"), r"T_grid_K"),
    (("binning = false", "binning = false\nco2_vmr_grid = [1e-4, 1e-3]"), r"co2_vmr_grid"),
    (("binning = false", "binning = false\ndecouple_continuum = true"), r"decouple_continuum"),
    (("edges_cm1 = [10.0, 40.0, 100.0]", 'from_reference = "x"'), r"bands\.from_reference"),
    (("edges_cm1 = [10.0, 40.0, 100.0]", "edges_cm1 = [10.0, 40.0, 100.0]\nexclude = {1 = [2]}"),
     r"bands\.exclude"),
    (("edges_cm1 = [10.0, 40.0, 100.0]", ""), r"bands\.edges_cm1"),
    (("[cork]", '[weighting]\nkind = "planck"\nenhance = true\n[cork]'), r"weighting\.enhance"),
    (("[cork]", '[socrates]\ngrid = "x"\n[cork]'), r"\[socrates\]"),
    (("[cork]", '[continua.N2-N2]\nsource = "hitran_cia"\nfile = "x.cia"\n'
                '[continua.N2-N2.socrates]\nfoo = 1\n[cork]'), r"continua\.N2-N2\.socrates"),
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
    monkeypatch.setattr(build_mod, "sample_kappa_grid", _fake_sampler([], _random))
    recipe_path = _write(tmp_path, TOY)
    path = build_mod.build(unified.load(recipe_path), str(tmp_path / "out"))
    assert path == os.path.join(str(tmp_path / "out"), "toy_lw.nc")
    with netcdf_file(path, "r", mmap=False) as nc:
        attrs = {k: (v.decode() if isinstance(v, bytes) else v)
                 for k, v in nc._attributes.items()}
        assert nc.variables["k_coefficients"].shape == (1, 2, 2, 2, 2)
    assert attrs["source"] == "spectral:toy_lw"
    assert attrs["build_command"].startswith("python -m scripts.spectral build ")
    assert attrs["recipe_sha256"] == hashlib.sha256(open(recipe_path, "rb").read()).hexdigest()
    assert attrs["numba_threads"] == 1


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
    frozen script did; without it, no memmap. Either way kappa, and the kappa
    cache file name, equal the frozen script's (coarse dnu, faked kernel), for
    recipe R and for the ``nocont`` variant (MT_CKD off)."""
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
    monkeypatch.setattr(build_mod, "sample_kappa_grid", _fake_sampler(new_calls, _random))
    kappa, nu = bt.get_kappa(planet, kind, variant)
    assert {kw["include_mtckd_continuum"] for kw in new_calls} == {variant == "default"}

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
    _same_calls(new_calls, old_calls, f"{planet}_{kind} {variant} kappa")
    assert sorted(os.listdir(tmp_path / "new")) == sorted(os.listdir(tmp_path / "old"))
    assert kappa.dtype == want.dtype == np.float32
    assert np.array_equal(np.asarray(kappa), np.asarray(want))
    assert np.array_equal(nu, want_nu)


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
    pytest.importorskip("linepyline")
    import importlib.util
    path = REPO / "scripts" / "experiments" / "socrates_phase3" / "line_variants.py"
    spec = importlib.util.spec_from_file_location("_p3_line_variants", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("planet, kind", [("trappist1e_hab2", "lw"), ("mars", "sw")])
def test_line_variants_match_old_driver(planet, kind, monkeypatch, tmp_path):
    """line_variants.py samples recipe R in one float64 piece over the union
    range and writes the SOC-edged g8 table as it did through the old driver's
    ``sample_kappa(planet, lo, hi, **RECIPE)`` and ``write_table_from_kappa``
    (coarse dnu, faked kernel; linepyline's rtm is not wrapped here)."""
    lv = _line_variants()
    _socrates_files_or_skip(lv.bt)
    dnu = COARSE_DNU[kind]
    real_recipe = lv.bt.recipe
    monkeypatch.setattr(lv.bt, "recipe", lambda p, k, v="default": dataclasses.replace(
        real_recipe(p, k, v), dnu_cm1=dnu))
    monkeypatch.setattr(lv.bt, "TABLE_DIR", tmp_path / "new")
    monkeypatch.setattr(lv, "patch", lambda cutoff, pars: None)
    new_calls, new_w = [], []
    monkeypatch.setattr(build_mod, "sample_kappa_grid", _fake_sampler(new_calls, _random))
    monkeypatch.setattr(build_mod, "write_lw_table", _recorder(new_w, "lw"))
    monkeypatch.setattr(build_mod, "write_sw_table", _recorder(new_w, "sw"))
    monkeypatch.chdir(tmp_path)
    lv.build(planet, kind, "cut100", [])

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

    _same_calls(new_calls, old_calls, f"{planet}_{kind} kappa")
    assert len(new_w) == len(old_w) == 1
    (nk, npath, nkw), (ok, _, okw) = new_w[0], old_w[0]
    assert nk == ok == kind
    assert Path(npath) == tmp_path / "new" / f"{planet}_{kind}_soc_g8_cut100.nc"
    nkw, okw = dict(nkw), dict(okw)
    assert "CO2 cutoff 100 cm^-1" in nkw.pop("attrs")["recipe"]
    okw.pop("attrs")
    _same(nkw, okw, f"{planet}_{kind} writer")
