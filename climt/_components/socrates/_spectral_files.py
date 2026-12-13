"""Resolution, caching, and checksum-verified download of SOCRATES spectral files."""
from __future__ import annotations

import hashlib
import importlib.resources
import lzma
import os
from pathlib import Path
import tempfile
import urllib.error
import urllib.request

from . import _manifest

MAX_PATH_BYTES = 254
_CHUNK_BYTES = 65536
_FETCH_TIMEOUT_SECONDS = 60


def _check_path_length(path: Path) -> Path:
    encoded = os.fspath(path).encode("utf-8")
    if len(encoded) > MAX_PATH_BYTES:
        raise ValueError(
            f"SOCRATES file path must be at most {MAX_PATH_BYTES} bytes, "
            f"got {len(encoded)} bytes: {os.fspath(path)!r}"
        )
    return path


def cache_dir() -> Path:
    """Return the cache directory for downloaded SOCRATES spectral files."""
    override = os.environ.get("CLIMT_SOCRATES_DATA_DIR")
    if override:
        return Path(override).expanduser()
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg:
        return Path(xdg).expanduser() / "climt" / "socrates"
    return Path.home() / ".cache" / "climt" / "socrates"


def _fetch_one(filename: str, cache: Path) -> Path:
    dest = _check_path_length(cache / filename)
    expected_sha = _manifest.RELEASE_FILES.get(filename)
    if expected_sha is None:
        raise FileNotFoundError(
            f"SOCRATES spectral file {filename!r} is not packaged and is not in "
            f"the release manifest. Cache directory: {cache} "
            f"(override with CLIMT_SOCRATES_DATA_DIR)."
        )
    if dest.is_file():
        return dest

    cache.mkdir(parents=True, exist_ok=True)
    url = _manifest.RELEASE_URL.format(
        tag=_manifest.RELEASE_TAG, name=filename, filename=filename
    )

    tmp_path: Path | None = None
    try:
        try:
            with urllib.request.urlopen(url, timeout=_FETCH_TIMEOUT_SECONDS) as resp:
                decompressor = lzma.LZMADecompressor()
                hasher = hashlib.sha256()
                with tempfile.NamedTemporaryFile(
                    dir=cache, prefix=f".{filename}.", delete=False
                ) as tmp:
                    tmp_path = Path(tmp.name)
                    while True:
                        compressed = resp.read(_CHUNK_BYTES)
                        if not compressed:
                            break
                        chunk = decompressor.decompress(compressed)
                        if chunk:
                            hasher.update(chunk)
                            tmp.write(chunk)
                if not decompressor.eof:
                    raise ValueError(
                        f"Truncated xz stream while downloading {filename!r} from {url}"
                    )
        except (OSError, urllib.error.URLError) as exc:
            raise FileNotFoundError(
                f"Could not download SOCRATES spectral file {filename!r} from {url} "
                f"into cache directory {cache} (override with CLIMT_SOCRATES_DATA_DIR): {exc}"
            ) from exc

        actual_sha = hasher.hexdigest().lower()
        if actual_sha != expected_sha.lower():
            raise ValueError(
                f"SHA-256 checksum mismatch for {filename!r}: "
                f"expected {expected_sha.lower()}, got {actual_sha}"
            )

        assert tmp_path is not None
        os.replace(tmp_path, dest)
        tmp_path = None
        return dest
    finally:
        if tmp_path is not None and tmp_path.exists():
            tmp_path.unlink(missing_ok=True)


def fetch(name: str) -> Path:
    """Fetch ``name`` (and every companion file in its set) into ``cache_dir()``."""
    cache = cache_dir()
    if name in _manifest.SETS:
        for member in _manifest.SETS[name]:
            _fetch_one(member, cache)
        return _check_path_length(cache / name)
    return _fetch_one(name, cache)


def resolve(name_or_path: str | os.PathLike[str]) -> Path:
    """Resolve a SOCRATES spectral or McICA file name or path to a local ``Path``.

    Resolution order:
    1. Explicit filesystem paths (absolute or containing a directory separator).
    2. Packaged files in ``climt/_data/socrates/``.
    3. Named sets/files in ``_manifest``, fetched into ``cache_dir()`` on demand.
    """
    raw = os.fspath(name_or_path)
    if not isinstance(raw, str) or not raw:
        raise ValueError("Spectral file name or path must be a non-empty string")

    candidate = Path(raw)
    has_dir = candidate.is_absolute() or os.sep in raw or (
        os.altsep is not None and os.altsep in raw
    )
    if has_dir:
        _check_path_length(candidate)
        if not candidate.is_file():
            raise FileNotFoundError(f"SOCRATES spectral file not found: {candidate}")
        return candidate

    pkg_file = importlib.resources.files("climt._data").joinpath("socrates", raw)
    if pkg_file.is_file():
        return _check_path_length(Path(os.fspath(pkg_file)))

    if raw in _manifest.SETS or raw in _manifest.RELEASE_FILES:
        return fetch(raw)

    raise FileNotFoundError(
        f"SOCRATES spectral file {raw!r} not found in packaged data or release "
        f"manifest. Cache directory: {cache_dir()} "
        f"(override with CLIMT_SOCRATES_DATA_DIR)."
    )
