"""CORK tables downloaded on first use. A local directory stands for the server."""
import hashlib
import lzma
import urllib.request

import numpy as np
import pytest

from climt._components.cork.optics import correlated_k as ck


@pytest.fixture
def server(tmp_path, monkeypatch):
    """One table, "far_lw", on a local server, and an empty cache."""
    (tmp_path / "server").mkdir()
    np.savez(tmp_path / "far_lw.npz", k_coefficients=np.arange(16.0).reshape(1, 2, 2, 2, 2))
    payload = (tmp_path / "far_lw.npz").read_bytes()
    (tmp_path / "server" / "far_lw.npz.xz").write_bytes(lzma.compress(payload))
    monkeypatch.setenv("CLIMT_CORK_DATA_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(ck, "RELEASE_URL", (tmp_path / "server").as_uri() + "/{name}.xz")
    monkeypatch.setattr(ck, "RELEASE_TABLES", {"far_lw": hashlib.sha256(payload).hexdigest()})
    return tmp_path


def test_table_is_downloaded_once(server, monkeypatch):
    table = ck.load_k_table("far_lw")
    assert isinstance(table, dict)
    np.testing.assert_array_equal(table["k_coefficients"].ravel(), np.arange(16.0))
    # the tag is in the path, so a new release never finds an old file
    assert ck.release_table_path("far_lw") == \
        server / "cache" / ck.RELEASE_TAG / "far_lw.npz"

    def refuse(*args, **kwargs):
        raise AssertionError("a cached table must not touch the network")
    monkeypatch.setattr(urllib.request, "urlopen", refuse)
    np.testing.assert_array_equal(ck.load_k_table("far_lw")["k_coefficients"],
                                  table["k_coefficients"])


def test_wrong_checksum_is_refused_and_not_kept(server, monkeypatch):
    monkeypatch.setattr(ck, "RELEASE_TABLES", {"far_lw": "0" * 64})
    with pytest.raises(ValueError, match="checksum mismatch"):
        ck.load_k_table("far_lw")
    assert not list((server / "cache").rglob("*.npz*"))


def test_failed_download_says_what_to_do(server):
    (server / "server" / "far_lw.npz.xz").unlink()
    with pytest.raises(FileNotFoundError, match="CORK k-table.*CLIMT_CORK_DATA_DIR"):
        ck.load_k_table("far_lw")


def test_packaged_tables_do_not_use_the_network(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("packaged tables are read from the package")
    monkeypatch.setattr(urllib.request, "urlopen", refuse)
    ck.load_k_table("earth_lw")
    with pytest.raises(FileNotFoundError, match="No k-table named"):
        ck.load_k_table("no_such_table")
