"""Manifest of downloadable SOCRATES spectral-file sets.

Packaged defaults (``sp_lw_ga9``, ``sp_sw_ga9``, their ``_k`` tables, and
``mcica_data``) live inside ``climt/_data/socrates/``. Larger planet sets are
fetched on demand from GitHub release assets into the local cache directory.
"""
from __future__ import annotations

from pathlib import Path

RELEASE_TAG = "socrates-spectra-v1"
RELEASE_URL = (
    "https://github.com/CliMT/climt/releases/download/{tag}/{name}.xz"
)

# Populated with planet release-asset SHA-256 checksums (decompressed bytes).
RELEASE_FILES: dict[str, str] = {}

# Maps a spectral file name to every file in its set (spectral file, _k file,
# and optional McICA data file) so SOCRATES finds ``<path>_k`` alongside it.
SETS: dict[str, tuple[str, ...]] = {
    "sp_lw_ga9": ("sp_lw_ga9", "sp_lw_ga9_k", "mcica_data"),
    "sp_sw_ga9": ("sp_sw_ga9", "sp_sw_ga9_k", "mcica_data"),
}


def default_mcica_file(spectral_file: str) -> str | None:
    """Return the default McICA file name for ``spectral_file``, or ``None``."""
    entry = SETS.get(Path(spectral_file).name)
    if entry is not None and len(entry) >= 3:
        return entry[2]
    return None
