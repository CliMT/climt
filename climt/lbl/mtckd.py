"""The AER MT_CKD H2O 4.3 continuum coefficients, downloaded once and cached.

``mtckd_path()`` returns ``hitran.cache_dir()/mtckd/absco-ref_wv-mt-ckd.nc``,
downloading it from AER's MT_CKD_H2O repository (tag 4.3) if absent. The file
is accepted only with the pinned sha256, the same file linepyline ships, so
continuum outputs do not change.

Cite: E.J. Mlawer et al., The inclusion of the MT_CKD water vapor continuum
model in the HITRAN molecular spectroscopic database, JQSRT 306, 108645 (2023).
"""
from __future__ import annotations

import os
import tempfile
import urllib.request
from pathlib import Path

from . import hitran

CITATIONS = [
    "E.J. Mlawer et al., The inclusion of the MT_CKD water vapor continuum "
    "model in the HITRAN molecular spectroscopic database, J. Quant. "
    "Spectrosc. Radiat. Transfer 306, 108645 (2023)",
]
MTCKD_URL = ("https://raw.githubusercontent.com/AER-RC/MT_CKD_H2O/4.3/"
             "data/absco-ref_wv-mt-ckd.nc")
MTCKD_SHA256 = "69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3"
MTCKD_NAME = "absco-ref_wv-mt-ckd.nc"


def _download(url: str, dest: Path) -> None:
    with urllib.request.urlopen(url, timeout=60) as r, open(dest, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)


def mtckd_path(offline: bool | None = None) -> Path:
    """Path of the cached MT_CKD 4.3 file, downloaded and checksum-verified if
    absent. With ``offline`` (default: ``CLIMT_HITRAN_OFFLINE=1``), a missing
    file is an error, not a download."""
    if offline is None:
        offline = os.environ.get("CLIMT_HITRAN_OFFLINE", "") not in ("", "0")
    d = hitran.cache_dir() / "mtckd"
    dest = d / MTCKD_NAME
    if dest.exists():
        got = hitran._sha256(dest)
        if got != MTCKD_SHA256:
            raise ValueError(f"{dest}: sha256 {got} does not match the pinned sha256 "
                             f"{MTCKD_SHA256}; delete it to download again from "
                             f"{MTCKD_URL}")
        return dest
    if offline:
        raise FileNotFoundError(f"no MT_CKD file at {dest} (offline); download "
                                f"{MTCKD_URL} into that directory or set "
                                "CLIMT_HITRAN_DIR")
    d.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        staged = Path(tmp) / MTCKD_NAME
        try:
            _download(MTCKD_URL, staged)
        except Exception as e:
            raise RuntimeError(f"downloading MT_CKD from {MTCKD_URL} failed "
                               f"({type(e).__name__}: {e}); nothing cached in {d}") from e
        got = hitran._sha256(staged)
        if got != MTCKD_SHA256:
            raise ValueError(f"{MTCKD_URL}: sha256 {got} does not match the pinned "
                             f"sha256 {MTCKD_SHA256}; not cached in {d}")
        os.replace(staged, dest)
    return dest
