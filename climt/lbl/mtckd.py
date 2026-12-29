"""The AER MT_CKD H2O 4.3 continuum coefficients, downloaded once and cached.

``mtckd_path()`` returns ``hitran.cache_dir()/mtckd/absco-ref_wv-mt-ckd.nc``,
downloading it from AER's MT_CKD_H2O repository (tag 4.3) if absent. The file
is accepted only with the pinned sha256, the same file linepyline ships, so
continuum outputs do not change.

Cite: E.J. Mlawer et al., The inclusion of the MT_CKD water vapor continuum
model in the HITRAN molecular spectroscopic database, JQSRT 306, 108645 (2023).
"""
from __future__ import annotations

from pathlib import Path

from .download import pinned_file

CITATIONS = [
    "E.J. Mlawer et al., The inclusion of the MT_CKD water vapor continuum "
    "model in the HITRAN molecular spectroscopic database, J. Quant. "
    "Spectrosc. Radiat. Transfer 306, 108645 (2023)",
]
MTCKD_URL = ("https://raw.githubusercontent.com/AER-RC/MT_CKD_H2O/4.3/"
             "data/absco-ref_wv-mt-ckd.nc")
MTCKD_SHA256 = "69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3"
MTCKD_NAME = "absco-ref_wv-mt-ckd.nc"


def mtckd_path(offline: bool | None = None) -> Path:
    """Path of the cached MT_CKD 4.3 file, downloaded and checksum-verified if
    absent. With ``offline`` (default: ``CLIMT_HITRAN_OFFLINE=1``), a missing
    file is an error, not a download."""
    return pinned_file(MTCKD_URL, MTCKD_SHA256, "mtckd", "MT_CKD", offline)
