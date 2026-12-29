"""HITRAN's files of collision-induced absorption (CIA), downloaded once and cached.

Cite: T. Karman et al., Update of the HITRAN collision-induced absorption
section, Icarus 328, 160-175 (2019).
"""
from pathlib import Path

from .download import pinned_file

CITATIONS = [
    "T. Karman et al., Update of the HITRAN collision-induced absorption section, "
    "Icarus 328, 160-175 (2019)",
]
CIA_URL = "https://hitran.org/data/CIA/main/"

#: {pair: (file, sha256)}
CIA_FILES = {
    "CO2-CO2": ("CO2-CO2_2024.cia",
                "9db0856cb008cb147728e3a945f818c60a02370442d492c38d7f8884c9cfadca"),
    "N2-N2": ("N2-N2_2021.cia",
              "f0525f75c667802e8dbbfd7054a0a7e07863d8a4ffdb449fe80666bc658c849d"),
}


def cia_path(pair: str, offline: bool | None = None) -> Path:
    """Path of the cached CIA file of ``pair``, downloaded if absent."""
    if pair not in CIA_FILES:
        raise ValueError(f"no CIA file for {pair!r}; known pairs: {', '.join(CIA_FILES)}")
    name, sha256 = CIA_FILES[pair]
    return pinned_file(CIA_URL + name, sha256, "cia", f"{pair} CIA", offline)
