"""Data files downloaded once, checked against a pinned sha256 and cached."""
import os
import tempfile
import urllib.request
from pathlib import Path

from . import hitran


def _download(url: str, dest: Path) -> None:
    with urllib.request.urlopen(url, timeout=60) as r, open(dest, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)


def pinned_file(url: str, sha256: str, directory: str, what: str,
                offline: bool | None = None) -> Path:
    """Path of ``url``'s file in ``hitran.cache_dir()/directory``, downloaded if
    absent and accepted only with the pinned ``sha256``. With ``offline``
    (default: ``CLIMT_HITRAN_OFFLINE=1``), a missing file is an error, not a
    download. ``what`` names the file in messages."""
    if offline is None:
        offline = os.environ.get("CLIMT_HITRAN_OFFLINE", "") not in ("", "0")
    d = hitran.cache_dir() / directory
    dest = d / url.rsplit("/", 1)[1]
    if dest.exists():
        got = hitran._sha256(dest)
        if got != sha256:
            raise ValueError(f"{dest}: sha256 {got} does not match the pinned sha256 "
                             f"{sha256}; delete it to download again from {url}")
        return dest
    if offline:
        raise FileNotFoundError(f"no {what} file at {dest} (offline); download {url} into "
                                "that directory or set CLIMT_HITRAN_DIR")
    d.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        staged = Path(tmp) / dest.name
        try:
            _download(url, staged)
        except Exception as e:
            raise RuntimeError(f"downloading {what} from {url} failed "
                               f"({type(e).__name__}: {e}); nothing cached in {d}") from e
        got = hitran._sha256(staged)
        if got != sha256:
            raise ValueError(f"{url}: sha256 {got} does not match the pinned sha256 "
                             f"{sha256}; not cached in {d}")
        os.replace(staged, dest)
    return dest
