"""MT_CKD download and cache (scripts/spectral/data/mtckd.py). The download is
faked: no test touches the network."""
import pytest

from scripts.spectral.data import mtckd


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)
    return tmp_path


def test_mtckd_bad_checksum_refuses(cache, monkeypatch):
    calls = []

    def fake(url, dest):
        calls.append(url)
        dest.write_bytes(b"not the MT_CKD file")

    monkeypatch.setattr(mtckd, "_download", fake)
    with pytest.raises(ValueError, match="sha256"):
        mtckd.mtckd_path()
    assert calls == [mtckd.MTCKD_URL]
    assert [p for p in cache.rglob("*") if p.is_file()] == []


def test_mtckd_good_checksum_cached(cache, monkeypatch):
    import hashlib
    payload = b"pretend netcdf"
    monkeypatch.setattr(mtckd, "MTCKD_SHA256", hashlib.sha256(payload).hexdigest())
    calls = []

    def fake(url, dest):
        calls.append(url)
        dest.write_bytes(payload)

    monkeypatch.setattr(mtckd, "_download", fake)
    p = mtckd.mtckd_path()
    assert p.read_bytes() == payload and p.parent == cache / "mtckd"
    assert mtckd.mtckd_path(offline=True) == p and len(calls) == 1
    assert [q for q in cache.rglob("*") if q.is_file()] == [p]


def test_mtckd_download_failure_leaves_nothing(cache, monkeypatch):
    def fake(url, dest):
        dest.write_bytes(b"partial")
        raise ConnectionError("dropped")

    monkeypatch.setattr(mtckd, "_download", fake)
    with pytest.raises(RuntimeError, match="raw.githubusercontent"):
        mtckd.mtckd_path()
    assert [p for p in cache.rglob("*") if p.is_file()] == []


def test_mtckd_offline_missing_errors(cache, monkeypatch):
    monkeypatch.setattr(mtckd, "_download", lambda *a: pytest.fail("downloaded"))
    with pytest.raises(FileNotFoundError, match=mtckd.MTCKD_URL):
        mtckd.mtckd_path(offline=True)
    monkeypatch.setenv("CLIMT_HITRAN_OFFLINE", "1")
    with pytest.raises(FileNotFoundError):
        mtckd.mtckd_path()
