"""HITRAN fetch and cache (climt/lbl/hitran.py). hapi.fetch_by_ids
is faked throughout: no test touches the network."""
import socket
import hashlib
from pathlib import Path
import json
import os

import numpy as np
import pytest

hapi = pytest.importorskip("hapi")

from climt.lbl import hitran, lines  # noqa: E402


def _record(mol, iso, nu, width=160):
    rec = f"{mol:2d}{iso}{nu:12.6f}{1e-20:10.3E}{1e-1:10.3E}.0700{0.35:5.3f}{100.0:10.4f}{0.75:4.2f}"
    return rec.ljust(width)[:width]


class FakeFetch:
    """Writes the lines in [numin, numax] of a 3-line spectrum to hapi's table."""

    def __init__(self, width=160, fail=False, empty=False):
        self.calls, self.width, self.fail, self.empty = [], width, fail, empty

    def __call__(self, table, ids, numin, numax, ParameterGroups=[], Parameters=[]):
        self.calls.append((table, list(ids), numin, numax))
        path = os.path.join(hapi.VARIABLES["BACKEND_DATABASE_NAME"], table + ".data")
        with open(path, "w") as f:
            if self.empty:
                return
            if self.fail:
                f.write(_record(2, 1, 600.0) + "\n")
                raise ConnectionError("dropped midway")
            nus = [numin + (numax - numin) * x for x in (0.1, 0.5, 0.9)]
            for nu in nus:
                f.write(_record(2, 1, nu, self.width) + "\n")


@pytest.fixture(autouse=True)
def _online(monkeypatch):
    """Every fetch here is faked, so the caller's offline setting must not stop it."""
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)


@pytest.fixture
def fake(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "cache"))
    f = FakeFetch()
    monkeypatch.setattr(hapi, "fetch_by_ids", f)
    return f


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_fetch_writes_par_and_sidecar(fake, tmp_path):
    path = hitran.fetch_lines("CO2", 500.0, 800.0)
    assert path.suffix == ".par" and path.parent == tmp_path / "cache"
    side = json.loads(Path(str(path) + ".json").read_text())
    for k in ("gas", "nu_min", "nu_max", "isotopologues", "fetched_utc", "hapi_version",
              "sha256", "source", "hitran_edition"):
        assert k in side
    assert side["sha256"] == _sha(path)
    assert side["source"] == "HITRANonline"
    assert side["gas"] == "CO2" and side["isotopologues"] == "all"
    assert isinstance(side["hitran_edition"], str)
    assert hitran.provenance(path) == side
    assert all(len(r.rstrip("\n")) == 160 for r in Path(path).read_text().splitlines(True))


def test_cache_hit_no_network(fake):
    p1 = hitran.fetch_lines("CO2", 500.0, 800.0)
    p2 = hitran.fetch_lines("CO2", 550.0, 700.0)
    assert p1 == p2 and len(fake.calls) == 1


def test_cache_narrower_than_request_refetches(fake):
    hitran.fetch_lines("CO2", 500.0, 800.0)
    p = hitran.fetch_lines("CO2", 400.0, 900.0)
    assert len(fake.calls) == 2
    side = hitran.provenance(p)
    assert side["nu_min"] <= 400.0 and side["nu_max"] >= 900.0


def test_offline_narrower_cache_errors(fake, tmp_path):
    hitran.fetch_lines("CO2", 500.0, 800.0)
    with pytest.raises(FileNotFoundError) as e:
        hitran.fetch_lines("CO2", 400.0, 900.0, offline=True)
    msg = str(e.value)
    assert "400" in msg and "900" in msg and str(tmp_path / "cache") in msg
    assert len(fake.calls) == 1


@pytest.mark.parametrize("kind", ["raise", "short"])
def test_failed_fetch_leaves_no_cache_file(tmp_path, monkeypatch, kind):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "cache"))
    f = FakeFetch(fail=True) if kind == "raise" else FakeFetch(width=120)
    monkeypatch.setattr(hapi, "fetch_by_ids", f)
    with pytest.raises(Exception):
        hitran.fetch_lines("CO2", 500.0, 800.0)
    cache = tmp_path / "cache"
    assert not cache.exists() or not list(cache.glob("*.par"))


def test_pinned_sha_mismatch_refuses(fake):
    path = hitran.fetch_lines("CO2", 500.0, 800.0)
    bad = "0" * 64
    with pytest.raises(ValueError) as e:
        hitran.fetch_lines("CO2", 550.0, 700.0, sha256=bad)
    msg = str(e.value)
    assert bad in msg and _sha(path) in msg and str(path) in msg
    assert len(fake.calls) == 1
    # The right sum is accepted from the cache.
    assert hitran.fetch_lines("CO2", 550.0, 700.0, sha256=_sha(path)) == path


def test_empty_range_ok_unknown_gas_errors(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(hapi, "fetch_by_ids", FakeFetch(empty=True))
    ll = lines.load_lines("CO2", 500.0, 800.0, "hitran")
    assert isinstance(ll, lines.LineList) and ll.nu.size == 0
    with pytest.raises(ValueError) as e:
        hitran.fetch_lines("XYZ", 500.0, 800.0)
    for name in lines.HITRAN_MOLECULE_ID:
        assert name in str(e.value)


def test_isotopologue_ids(fake):
    hitran.fetch_lines("CO2", 500.0, 800.0)
    want = sorted(v[0] for k, v in hapi.ISO.items() if k[0] == 2)
    assert sorted(fake.calls[-1][1]) == want
    p = hitran.fetch_lines("CO2", 500.0, 800.0, isotopologues=[1])
    assert fake.calls[-1][1] == [hapi.ISO[(2, 1)][0]]
    assert hitran.provenance(p)["isotopologues"] == [1]
    # An "all" cache does not serve an isotopologue-1 request and vice versa.
    assert len(fake.calls) == 2


def test_load_lines_hitran_reads_fetched_file(fake):
    ll = lines.load_lines("CO2", 500.0, 800.0, "hitran")
    assert ll.nu.size == 3 and (ll.mol_id == 2).all()


def test_recipe_default_source_is_hitran(tmp_path):
    import textwrap
    import tomllib

    from scripts.spectral.socrates.recipe import Recipe
    text = textwrap.dedent("""
        format = "socrates"
        kind = "lw"
        name = "toy"
        [bands]
        edges_cm1 = [[600.0, 700.0]]
        [weighting]
        kind = "planck"
        [socrates.grid]
        pressures_pa = [1.0e5]
        temperatures_k = [280.0]
        [lines.CO2]
        cutoff_cm1 = 25.0
        [lines.CO2.socrates]
        max_path_kg_m2 = 1.0e5
        """)
    r = Recipe.from_dict(tomllib.loads(text), str(tmp_path / "r.toml"))
    assert r.lines["CO2"].source == "hitran" and r.lines["CO2"].isotopologues == "all"
    r1 = Recipe.from_dict(tomllib.loads(text.replace(
        "cutoff_cm1 = 25.0", 'cutoff_cm1 = 25.0\nisotopologues = [1]\nsha256 = "ab"')),
        str(tmp_path / "r.toml"))
    assert r1.lines["CO2"].isotopologues == [1] and r1.lines["CO2"].sha256 == "ab"


def _cache_entry(d, name, lo, hi, fetched, nu):
    d.mkdir(parents=True, exist_ok=True)
    par = d / name
    par.write_text(_record(2, 1, nu) + "\n")
    meta = {"gas": "CO2", "nu_min": lo, "nu_max": hi, "isotopologues": "all",
            "fetched_utc": fetched, "hapi_version": "1.3.0.0", "hitran_edition": "unreported",
            "sha256": _sha(par), "source": "HITRANonline"}
    (d / (name + ".json")).write_text(json.dumps(meta))
    return par


def test_build_resolves_line_file_once(tmp_path, monkeypatch):
    """With two covering cache files of different content, every band load
    and the logged provenance name the same file and sha256."""
    import tomllib

    from scripts.spectral.socrates import build as B
    from scripts.spectral.socrates.recipe import Recipe
    cache = tmp_path / "cache"
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(cache))
    fake = FakeFetch()
    monkeypatch.setattr(hapi, "fetch_by_ids", fake)
    # A newer file covering band 1 only and an older one covering both bands:
    # resolving per band would read the newer file in band 1 and log the older.
    _cache_entry(cache, "a.par", 570.0, 730.0, "2026-06-01T00:00:00+00:00", 650.0)
    wide = _cache_entry(cache, "b.par", 400.0, 1000.0, "2026-01-01T00:00:00+00:00", 750.0)
    text = """
        format = "socrates"
        kind = "lw"
        name = "toy"
        [bands]
        edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]
        [weighting]
        kind = "planck"
        [socrates.grid]
        pressures_pa = [1.0e5]
        temperatures_k = [280.0]
        [socrates.planck_table]
        t_min = 1.0
        t_max = 500.0
        n = 500
        [lines.CO2]
        cutoff_cm1 = 25.0
        [lines.CO2.socrates]
        max_path_kg_m2 = 1.0e5
        """
    import textwrap
    r = Recipe.from_dict(tomllib.loads(textwrap.dedent(text)), str(tmp_path / "r.toml"))
    seen = []

    def fake_load(gas, lo, hi, source, **kw):
        seen.append(source)
        return lines.LineList(*(np.zeros(0, dtype=np.int64 if k in ("mol_id", "iso_id")
                                         else float) for k in lines.LineList._fields))

    monkeypatch.setattr(B.lines, "load_lines", fake_load)
    B.build(r, str(tmp_path / "out"))
    log = json.loads((tmp_path / "out" / "toy.build.json").read_text())
    logged = log["line_data"]["CO2"]
    assert len(seen) == 2 and len(set(seen)) == 1
    assert logged["file"] == seen[0] == str(wide)
    assert logged["sha256"] == _sha(seen[0])
    assert fake.calls == []
    assert "citations" in log


def test_fetch_error_names_range_and_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(hapi, "fetch_by_ids", FakeFetch(fail=True))
    with pytest.raises(RuntimeError) as e:
        hitran.fetch_lines("CO2", 512.5, 812.5)
    msg = str(e.value)
    assert "512.5" in msg and "812.5" in msg and str(tmp_path / "cache") in msg
    assert isinstance(e.value.__cause__, ConnectionError)


def test_offline_env_var(fake, tmp_path, monkeypatch):
    hitran.fetch_lines("CO2", 500.0, 800.0)
    monkeypatch.setenv("CLIMT_HITRAN_OFFLINE", "1")
    assert hitran.fetch_lines("CO2", 550.0, 700.0) is not None
    with pytest.raises(FileNotFoundError) as e:
        hitran.fetch_lines("CO2", 400.0, 900.0)
    assert "400" in str(e.value) and str(tmp_path / "cache") in str(e.value)
    assert len(fake.calls) == 1


def test_cache_names_never_overwrite(fake, tmp_path):
    # Ranges equal to 6 significant digits get distinct files.
    p1 = hitran.fetch_lines("CO2", 500.0000001, 800.0)
    sha1 = _sha(p1)
    # A request the first file does not cover; with {:g} names it would land
    # on the same file name and replace the first entry.
    p3 = hitran.fetch_lines("CO2", 499.9999999, 800.0)
    assert p3 != p1 and _sha(p1) == sha1 and hitran.provenance(p1)["sha256"] == sha1


def test_incomplete_sidecar_ignored(fake, tmp_path):
    d = tmp_path / "cache"
    d.mkdir()
    (d / "bad.par").write_text("")
    (d / "bad.par.json").write_text(json.dumps({"gas": "CO2", "isotopologues": "all"}))
    hitran.fetch_lines("CO2", 500.0, 800.0)
    assert len(fake.calls) == 1


def test_a_fetch_prints_one_line(fake, monkeypatch, capsys):
    def noisy(*args, **kwargs):
        print("65536 bytes written\n" * 100)
        return fake(*args, **kwargs)
    monkeypatch.setattr(hapi, "fetch_by_ids", noisy)
    hitran.fetch_lines("CO2", 500.0, 800.0)
    out = capsys.readouterr().out
    assert out.count("\n") == 1 and "CO2" in out and "500-800 cm-1" in out
    hitran.fetch_lines("CO2", 500.0, 800.0)          # cached: nothing to say
    assert capsys.readouterr().out == ""


def test_a_stalled_download_ends_in_an_error(fake, monkeypatch, tmp_path):
    # hapi opens its connection without a timeout, so a server that goes quiet
    # would be waited for without end
    server = socket.create_server(("127.0.0.1", 0))         # accepts, never answers
    monkeypatch.setattr(hitran, "STALLED_AFTER", 0.2)

    def stalls(*args, **kwargs):
        with socket.create_connection(server.getsockname()) as s:
            if s.gettimeout() is None:
                pytest.fail("no timeout on the connection")
            s.recv(1)
    monkeypatch.setattr(hapi, "fetch_by_ids", stalls)
    before = socket.getdefaulttimeout()
    with server, pytest.raises(RuntimeError, match="(?i)timed out.*nothing cached"):
        hitran.fetch_lines("CO2", 500.0, 800.0)
    assert socket.getdefaulttimeout() == before
    assert not list(tmp_path.rglob("*.par"))
