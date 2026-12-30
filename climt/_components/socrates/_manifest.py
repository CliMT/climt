"""Manifest of downloadable SOCRATES spectral-file sets.

Packaged defaults (``sp_lw_ga9``, ``sp_sw_ga9``, their ``_k`` tables, and
``mcica_data``) live inside ``climt/_data/socrates/``. Larger planet sets are
fetched on demand from GitHub release assets into the local cache directory.
"""
from __future__ import annotations

from pathlib import Path

from climt._core.release_files import RELEASE_URL  # noqa: F401  (read by _spectral_files)

RELEASE_TAG = "socrates-spectra-v1"

# Populated with planet release-asset SHA-256 checksums (decompressed bytes).
RELEASE_FILES: dict[str, str] = {
    "mcica_data_mars_dsa": "2756b9c738f360b39b9759deeda39fccc686de9f28a9ca400868b0589cc06761",
    "sp_lw_17_dsa_mars": "e1197e49351953c3c71f5d01a674f8a617778557c4559750adb5b742a6bc75f5",
    "sp_lw_17_dsa_mars_k": "57e679a713d2ffb1921540d6a23ae4fcbda2abe7ec1a6d451192141191dd2785",
    "sp_lw_17_dsa_mars_so2": "44afcc84b94c2fa300803c45a1b92b27b901caa3501c33f892562936e6724435",
    "sp_lw_17_dsa_mars_so2_k": "fbde954314a4a5d878c7936d2609344e5daf7ce0692682c7034f65709dc9c094",
    "sp_lw_17_trappist1e": "b87dca40dff02d6208b508962b86e33d13b648a7be86ecd0d66e1bb3bd0132cd",
    "sp_lw_17_trappist1e_k": "eb9176e83ff32822efe8f6a9675c09e4d03a417f14fec4565aa1c04444903c77",
    "sp_sw_42_dsa_mars_sun_so2": "fb2bbeb78c9e4da3a28c19f40cf4b617135f545138f1c678cc7bbf1b74a6e6d5",
    "sp_sw_42_dsa_mars_sun_so2_k": "f1150dbac4894f83b5e425d4c7871bf6e1f16dd169701ccba8da09843600d3bf",
    "sp_sw_42_dsa_mars_trappist1": "f2730774ae08ad722524cf18c65e5ab4eb1f1bdd35b3c08b6af76c22567099fe",
    "sp_sw_42_dsa_mars_trappist1_k": "222801f3faf244ed561a00c51f6ba29f7d7b5b09ca248c6fa8e4293af6bef4ed",
    "sp_sw_42_trappist1e": "6e8a3fa0949670d2fb3575b7bee25b06e70b7ced5413bf7a41f05c52f6cbef09",
    "sp_sw_42_trappist1e_k": "f41b37ac95c97b50444b2352e937a8ac5319ef09045f2070ab4f3761a09f3824",
}

# Maps a spectral file name to every file in its set (spectral file, _k file,
# and optional McICA data file) so SOCRATES finds ``<path>_k`` alongside it.
SETS: dict[str, tuple[str, ...]] = {
    "sp_lw_ga9": ("sp_lw_ga9", "sp_lw_ga9_k", "mcica_data"),
    "sp_sw_ga9": ("sp_sw_ga9", "sp_sw_ga9_k", "mcica_data"),
    "sp_lw_17_trappist1e": ("sp_lw_17_trappist1e", "sp_lw_17_trappist1e_k"),
    "sp_sw_42_trappist1e": ("sp_sw_42_trappist1e", "sp_sw_42_trappist1e_k"),
    "sp_lw_17_dsa_mars": ("sp_lw_17_dsa_mars", "sp_lw_17_dsa_mars_k"),
    "sp_sw_42_dsa_mars_trappist1": (
        "sp_sw_42_dsa_mars_trappist1",
        "sp_sw_42_dsa_mars_trappist1_k",
    ),
    "sp_lw_17_dsa_mars_so2": (
        "sp_lw_17_dsa_mars_so2",
        "sp_lw_17_dsa_mars_so2_k",
        "mcica_data_mars_dsa",
    ),
    "sp_sw_42_dsa_mars_sun_so2": (
        "sp_sw_42_dsa_mars_sun_so2",
        "sp_sw_42_dsa_mars_sun_so2_k",
        "mcica_data_mars_dsa",
    ),
}


def default_mcica_file(spectral_file: str) -> str | None:
    """Return the default McICA file name for ``spectral_file``, or ``None``."""
    entry = SETS.get(Path(spectral_file).name)
    if entry is not None and len(entry) >= 3:
        return entry[2]
    return None
