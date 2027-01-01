"""Data files too large to package: downloaded from GitHub release assets on first use.

An asset is the file compressed with ``xz``. The SHA-256 of the decompressed
bytes is checked before the file enters the cache, so a cached file is always
a complete, verified one.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import tempfile
import urllib.error
import urllib.request

RELEASE_URL = "https://github.com/CliMT/climt/releases/download/{tag}/{name}.xz"

_CHUNK_BYTES = 65536
_FETCH_TIMEOUT_SECONDS = 60


def user_cache_dir(subdirectory: str, env_var: str) -> Path:
    """``$env_var`` if set, else ``climt/<subdirectory>`` in the user's cache."""
    override = os.environ.get(env_var)
    if override:
        return Path(override).expanduser()
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg).expanduser() if xdg else Path.home() / ".cache"
    return base / "climt" / subdirectory


def fetch_release_file(filename: str, url: str, sha256: str, cache: Path,
                       kind: str, env_var: str) -> Path:
    """Return ``cache/filename``, downloading it from ``url`` if it is not there.

    Args:
        filename: name of the decompressed file in the cache.
        url: address of the ``.xz`` asset.
        sha256: hex digest of the decompressed bytes.
        cache: directory the file is kept in; made if missing.
        kind: what the file is, for the error messages.
        env_var: environment variable that overrides ``cache``, for the same.

    Raises:
        FileNotFoundError: the download failed.
        ValueError: the download is truncated or has another checksum. Nothing
            is left in the cache.
    """
    dest = cache / filename
    if dest.is_file():
        return dest

    import lzma  # not at the top: Pyodide's standard library lacks it

    cache.mkdir(parents=True, exist_ok=True)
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
                f"Could not download {kind} {filename!r} from {url} "
                f"into cache directory {cache} (override with {env_var}): {exc}"
            ) from exc

        actual_sha = hasher.hexdigest().lower()
        if actual_sha != sha256.lower():
            raise ValueError(
                f"SHA-256 checksum mismatch for {filename!r}: "
                f"expected {sha256.lower()}, got {actual_sha}"
            )

        assert tmp_path is not None
        os.replace(tmp_path, dest)
        tmp_path = None
        return dest
    finally:
        if tmp_path is not None and tmp_path.exists():
            tmp_path.unlink(missing_ok=True)
