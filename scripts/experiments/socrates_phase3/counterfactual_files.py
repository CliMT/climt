"""Counterfactual SOCRATES spectral-file copies (SOCRATES Phase 3, D4).

``no_continuum``: blocks 18 and 19 (generalised continua and their k-terms)
removed and the block-0 continuum count set to zero, LW and SW.
``no_rayleigh``: block-3 Rayleigh coefficients zeroed, SW only.
Copies go under debug_data/socrates_phase3/spectral_cf/<planet>/ by default.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import spectral_text as st  # noqa: E402

REPO = HERE.parents[2]
DEFAULT_OUT = REPO / "debug_data" / "socrates_phase3" / "spectral_cf"
NO_CONTINUUM_HEADER = {"Total number of generalised continua": 0}


def socrates_path(name) -> Path:
    try:
        from climt._components.socrates._spectral_files import resolve
        return Path(resolve(name))
    except ImportError:
        return Path.home() / ".cache" / "climt" / "socrates" / name


def continuum_counts(path) -> np.ndarray:
    """Number of generalised continua active per band (block 18), SOCRATES order."""
    lines = [l for t, ls in st._segments(path) if t == 18 for l in ls]
    counts = []
    for line in lines:
        parts = line.split()
        # band rows: "<band> <n> <T|F>"
        if len(parts) == 3 and parts[0].isdigit() and parts[2] in ("T", "F"):
            counts.append(int(parts[1]))
    return np.array(counts, dtype=int)


def make_counterfactuals(planet: str, out_dir: Path = DEFAULT_OUT) -> dict[str, dict[str, Path]]:
    out_dir = Path(out_dir) / planet
    out_dir.mkdir(parents=True, exist_ok=True)
    files = st.PLANET_FILES[planet]
    res = {"no_continuum": {}, "no_rayleigh": {}}
    for kind in ("lw", "sw"):
        src = socrates_path(files[kind])
        res["no_continuum"][kind] = st.copy_without_blocks(
            src, out_dir / f"{files[kind]}_no_continuum", {18, 19}, NO_CONTINUUM_HEADER)
    src = socrates_path(files["sw"])
    res["no_rayleigh"]["sw"] = st.copy_with_zero_rayleigh(
        src, out_dir / f"{files['sw']}_no_rayleigh")
    return res


if __name__ == "__main__":
    for planet in (sys.argv[1:] or list(st.PLANET_FILES)):
        for cf, d in make_counterfactuals(planet).items():
            for kind, p in d.items():
                print(planet, cf, kind, os.path.relpath(p, REPO))
