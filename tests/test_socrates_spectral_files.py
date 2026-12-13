import hashlib
import lzma
import urllib.error
import urllib.request
from pathlib import Path

import pytest


def test_resolve_packaged_name():
    from climt._components.socrates._spectral_files import resolve

    resolved = resolve("sp_lw_ga9")
    assert resolved.is_file()
    assert resolved.name == "sp_lw_ga9"
    assert resolved.parent.name == "socrates"

    assert resolve("sp_sw_ga9").is_file()
    assert resolve("mcica_data").is_file()

    # Absolute path is returned as given when it exists.
    assert resolve(str(resolved)) == resolved


def test_fetch_verifies_and_caches(tmp_path, monkeypatch):
    from climt._components.socrates import _manifest
    from climt._components.socrates._spectral_files import fetch, resolve

    server = tmp_path / "server"
    server.mkdir()
    cache = tmp_path / "cache"

    payload_spec = b"fake spectral file content\n"
    payload_k = b"fake k-table content\n"

    (server / "sp_test.xz").write_bytes(lzma.compress(payload_spec))
    (server / "sp_test_k.xz").write_bytes(lzma.compress(payload_k))

    sha_spec = hashlib.sha256(payload_spec).hexdigest()
    sha_k = hashlib.sha256(payload_k).hexdigest()

    monkeypatch.setenv("CLIMT_SOCRATES_DATA_DIR", str(cache))
    monkeypatch.setattr(_manifest, "RELEASE_URL", f"{server.as_uri()}/{{name}}.xz")
    monkeypatch.setattr(
        _manifest,
        "RELEASE_FILES",
        {"sp_test": sha_spec, "sp_test_k": sha_k},
    )
    monkeypatch.setattr(
        _manifest,
        "SETS",
        {"sp_test": ("sp_test", "sp_test_k")},
    )

    seen_timeouts = []
    real_urlopen = urllib.request.urlopen

    def recording_urlopen(*args, **kwargs):
        seen_timeouts.append(kwargs.get("timeout"))
        return real_urlopen(*args, **kwargs)

    # First call downloads both files of the set into cache with a finite timeout.
    with monkeypatch.context() as ctx:
        ctx.setattr(urllib.request, "urlopen", recording_urlopen)
        path = resolve("sp_test")
    assert seen_timeouts and all(isinstance(t, (int, float)) and t > 0 for t in seen_timeouts)
    assert path == cache / "sp_test"
    assert path.read_bytes() == payload_spec
    assert (cache / "sp_test_k").read_bytes() == payload_k

    # Second call must use the cache and not touch the network.
    def fail_urlopen(*args, **kwargs):
        raise AssertionError("urlopen must not be called when cached")

    monkeypatch.setattr(urllib.request, "urlopen", fail_urlopen)
    assert resolve("sp_test") == path
    assert fetch("sp_test") == path


def test_bad_checksum_rejected_and_not_cached(tmp_path, monkeypatch):
    from climt._components.socrates import _manifest
    from climt._components.socrates._spectral_files import fetch

    server = tmp_path / "server"
    server.mkdir()
    cache = tmp_path / "cache"

    payload = b"corrupted payload"
    (server / "sp_bad.xz").write_bytes(lzma.compress(payload))

    monkeypatch.setenv("CLIMT_SOCRATES_DATA_DIR", str(cache))
    monkeypatch.setattr(_manifest, "RELEASE_URL", f"{server.as_uri()}/{{name}}.xz")
    monkeypatch.setattr(_manifest, "RELEASE_FILES", {"sp_bad": "0" * 64})
    monkeypatch.setattr(_manifest, "SETS", {})

    with pytest.raises(ValueError, match="checksum|sha256|SHA-256"):
        fetch("sp_bad")

    assert not (cache / "sp_bad").exists()
    # No stray temp files left in cache dir.
    assert not cache.exists() or list(cache.iterdir()) == []


def test_offline_error_names_cache_dir(tmp_path, monkeypatch):
    from climt._components.socrates import _manifest
    from climt._components.socrates._spectral_files import resolve

    cache = tmp_path / "offline_cache"
    monkeypatch.setenv("CLIMT_SOCRATES_DATA_DIR", str(cache))
    monkeypatch.setattr(
        _manifest,
        "RELEASE_FILES",
        {"sp_offline": "a" * 64},
    )
    monkeypatch.setattr(_manifest, "SETS", {})

    def offline(*args, **kwargs):
        raise urllib.error.URLError("no network")

    monkeypatch.setattr(urllib.request, "urlopen", offline)

    with pytest.raises(FileNotFoundError) as exc_info:
        resolve("sp_offline")

    msg = str(exc_info.value)
    assert "sp_offline" in msg
    assert str(cache) in msg
    assert "CLIMT_SOCRATES_DATA_DIR" in msg


def test_cache_dir_precedence(tmp_path, monkeypatch):
    from climt._components.socrates._spectral_files import cache_dir

    monkeypatch.delenv("CLIMT_SOCRATES_DATA_DIR", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    assert cache_dir() == Path.home() / ".cache" / "climt" / "socrates"

    xdg = tmp_path / "xdg"
    monkeypatch.setenv("XDG_CACHE_HOME", str(xdg))
    assert cache_dir() == xdg / "climt" / "socrates"

    override = tmp_path / "custom"
    monkeypatch.setenv("CLIMT_SOCRATES_DATA_DIR", str(override))
    assert cache_dir() == override


def test_long_path_rejected(tmp_path):
    from climt._components.socrates._spectral_files import resolve

    too_long = "/" + "a" * 260
    with pytest.raises(ValueError, match="254"):
        resolve(too_long)


def test_planet_manifest_sets_and_mcica_mapping():
    from climt._components.socrates._manifest import (
        RELEASE_FILES,
        SETS,
        default_mcica_file,
    )

    expected_sets = {
        "sp_lw_17_trappist1e",
        "sp_sw_42_trappist1e",
        "sp_lw_17_dsa_mars",
        "sp_sw_42_dsa_mars_trappist1",
        "sp_lw_17_dsa_mars_so2",
        "sp_sw_42_dsa_mars_sun_so2",
    }
    assert expected_sets.issubset(SETS.keys())

    for name in expected_sets:
        members = SETS[name]
        assert members[0] == name
        assert members[1] == f"{name}_k"
        for member in members:
            sha = RELEASE_FILES[member]
            assert len(sha) == 64
            assert all(ch in "0123456789abcdef" for ch in sha)

    assert default_mcica_file("sp_lw_17_dsa_mars_so2") == "mcica_data_mars_dsa"
    assert default_mcica_file("sp_sw_42_dsa_mars_sun_so2") == "mcica_data_mars_dsa"
    assert default_mcica_file("sp_lw_17_trappist1e") is None
    assert default_mcica_file("sp_sw_42_dsa_mars_trappist1") is None


def test_package_release_assets_roundtrips_with_fetch(tmp_path, monkeypatch):
    import sys

    from climt._components.socrates import _manifest
    from climt._components.socrates._spectral_files import fetch

    repo_root = Path(__file__).resolve().parent.parent
    script_dir = repo_root / "scripts" / "socrates_spectral_files"
    monkeypatch.syspath_prepend(str(script_dir))
    import package_release_assets as packager  # noqa: E402

    src_dir = tmp_path / "src"
    src_dir.mkdir()
    dist_dir = tmp_path / "dist"
    cache_dir = tmp_path / "cache"

    (src_dir / "sp_pkg").write_bytes(b"spectral payload\n")
    (src_dir / "sp_pkg_k").write_bytes(b"k-table payload\n")
    (src_dir / "mcica_data").write_bytes(b"mcica payload\n")

    checksums, sizes = packager.package_assets(
        [
            str(src_dir / "sp_pkg"),
            str(src_dir / "sp_pkg_k"),
            f"{src_dir / 'mcica_data'}=mcica_data_pkg",
        ],
        dist_dir,
    )
    assert len(sizes) == 3
    assert set(checksums) == {"sp_pkg", "sp_pkg_k", "mcica_data_pkg"}
    assert (dist_dir / "mcica_data_pkg.xz").is_file()

    monkeypatch.setenv("CLIMT_SOCRATES_DATA_DIR", str(cache_dir))
    monkeypatch.setattr(_manifest, "RELEASE_URL", f"{dist_dir.as_uri()}/{{name}}.xz")
    monkeypatch.setattr(_manifest, "RELEASE_FILES", checksums)
    monkeypatch.setattr(
        _manifest,
        "SETS",
        {"sp_pkg": ("sp_pkg", "sp_pkg_k", "mcica_data_pkg")},
    )
    sys.modules.pop("package_release_assets", None)

    path = fetch("sp_pkg")
    assert path == cache_dir / "sp_pkg"
    assert path.read_bytes() == b"spectral payload\n"
    assert (cache_dir / "sp_pkg_k").read_bytes() == b"k-table payload\n"
    assert (cache_dir / "mcica_data_pkg").read_bytes() == b"mcica payload\n"
