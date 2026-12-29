"""HITRAN's CIA files: downloaded once, checked, cached. The download is faked."""
import hashlib

import pytest

pytest.importorskip("hapi")

from climt.lbl import cia_files, download  # noqa: E402


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)
    return tmp_path


def test_downloaded_once(cache, monkeypatch):
    payload, urls = b"pretend cia", []
    monkeypatch.setitem(cia_files.CIA_FILES, "N2-N2",
                        ("N2-N2_x.cia", hashlib.sha256(payload).hexdigest()))

    def fake(url, dest):
        urls.append(url)
        dest.write_bytes(payload)
    monkeypatch.setattr(download, "_download", fake)
    path = cia_files.cia_path("N2-N2")
    assert path == cache / "cia" / "N2-N2_x.cia" and path.read_bytes() == payload
    assert cia_files.cia_path("N2-N2", offline=True) == path
    assert urls == ["https://hitran.org/data/CIA/main/N2-N2_x.cia"]


def test_offline_and_missing(cache, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_OFFLINE", "1")
    with pytest.raises(FileNotFoundError, match="CLIMT_HITRAN_DIR"):
        cia_files.cia_path("CO2-CO2")


def test_unknown_pair():
    with pytest.raises(ValueError, match="CO2-CO2, N2-N2"):
        cia_files.cia_path("H2-He")
