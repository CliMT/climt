"""Read and copy SOCRATES spectral files as text (pure Python, numpy only).

Importable from both the climt-dev and linepyline environments. A spectral
file is a sequence of blocks, each opened by a line ``*BLOCK: TYPE = t: ...``
and closed by ``*END``; this module reads the band limits (block 1) and solar
fractions (block 2), and writes copies with whole blocks removed or the
Rayleigh coefficients (block 3) zeroed, for counterfactual runs. The ``_k``
companion file is copied alongside every copy.

SOCRATES SW files list bands from short to long wavelength, i.e. high to low
wavenumber; ``cork_edges`` returns ascending CORK edges and the permutation
between the two orders.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

import numpy as np

PLANET_FILES: dict[str, dict[str, str]] = {
    "trappist1e_hab1": {"lw": "sp_lw_17_trappist1e", "sw": "sp_sw_42_trappist1e"},
    "trappist1e_hab2": {"lw": "sp_lw_17_dsa_mars", "sw": "sp_sw_42_dsa_mars_trappist1"},
    "mars": {"lw": "sp_lw_17_dsa_mars_so2", "sw": "sp_sw_42_dsa_mars_sun_so2"},
}

_BLOCK_RE = re.compile(r"^\*BLOCK:\s*TYPE\s*=\s*(\d+)", re.IGNORECASE)
_FLOAT_RE = re.compile(r"[-+]?\d+\.\d+[EeDd][-+]?\d+")


def _segments(path):
    """Split a file into [(block_type or None, [lines])], lines keep newlines."""
    segs, cur, cur_type = [], [], None
    with open(path, "r") as fh:
        for line in fh:
            m = _BLOCK_RE.match(line)
            if m:
                if cur:
                    segs.append((cur_type, cur))
                cur, cur_type = [line], int(m.group(1))
            elif line.startswith("*END") and cur_type is not None:
                cur.append(line)
                segs.append((cur_type, cur))
                cur, cur_type = [], None
            else:
                cur.append(line)
    if cur:
        segs.append((cur_type, cur))
    return segs


def _block(path, btype):
    blocks = [lines for t, lines in _segments(path) if t == btype]
    if not blocks:
        raise ValueError(f"{path}: no block of type {btype}")
    return blocks[0]


def block_types(path) -> list[int]:
    """Block types in file order."""
    return [t for t, _ in _segments(path) if t is not None]


def _band_rows(lines):
    """Rows of a block that start with an integer band index."""
    rows = []
    for line in lines[1:-1]:
        parts = line.split()
        if parts and parts[0].isdigit():
            rows.append(parts)
    return rows


def _f(s):
    return float(s.replace("D", "E").replace("d", "e"))


def read_band_edges(path) -> tuple[np.ndarray, np.ndarray]:
    """(nu_lo, nu_hi) in cm^-1, SOCRATES band order (block 1, wavelengths in m)."""
    rows = _band_rows(_block(path, 1))
    lam_short = np.array([_f(r[1]) for r in rows])
    lam_long = np.array([_f(r[2]) for r in rows])
    return 1.0 / (100.0 * lam_long), 1.0 / (100.0 * lam_short)


def cork_edges(path, lw_floor: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Ascending CORK edges (nband+1,) and perm with cork_band[perm[i]] = SOCRATES band i.

    The lowest edge is raised to ``lw_floor`` if below it. Raises ValueError if
    the SOCRATES bands are not contiguous.
    """
    nu_lo, nu_hi = read_band_edges(path)
    order = np.argsort(nu_lo)               # cork band j is SOCRATES band order[j]
    lo, hi = nu_lo[order], nu_hi[order]
    if not np.allclose(lo[1:], hi[:-1], rtol=1e-6):
        raise ValueError(f"{path}: SOCRATES bands are not contiguous")
    edges = np.concatenate([lo, hi[-1:]])
    edges[1:-1] = lo[1:]
    if edges[0] < lw_floor:
        edges[0] = lw_floor
    perm = np.empty_like(order)
    perm[order] = np.arange(len(order))
    return edges, perm


def read_solar_fractions(path) -> np.ndarray:
    """Normalised solar flux per band (block 2), SOCRATES order."""
    rows = _band_rows(_block(path, 2))
    return np.array([_f(r[1]) for r in rows])


def read_header_count(path, name: str) -> int:
    for line in _block(path, 0):
        if line.strip().startswith(name):
            return int(line.split("=")[1].split()[0])
    raise KeyError(name)


def read_rayleigh(path) -> np.ndarray:
    """All Rayleigh coefficients in block 3, flattened in file order."""
    vals = []
    for line in _block(path, 3)[1:-1]:
        vals += [_f(x) for x in _FLOAT_RE.findall(line)]
    return np.array(vals)


def _copy_k(src, dst):
    k = Path(str(src) + "_k")
    if k.exists():
        shutil.copyfile(k, str(dst) + "_k")


def _edit_header(lines, header_updates):
    out = []
    for line in lines:
        key = line.split("=")[0].strip() if "=" in line else None
        if key in header_updates:
            head, tail = line.split("=", 1)
            old = tail.rstrip("\n")
            width = len(old)
            line = f"{head}={str(header_updates[key]).rjust(width)}\n"
        out.append(line)
    return out


def copy_without_blocks(src, dst, block_types: set[int],
                        header_updates: dict[str, int]) -> Path:
    """Copy ``src`` to ``dst`` without the given block types; edit block-0 counts."""
    dst = Path(dst)
    found = set()
    out = []
    for t, lines in _segments(src):
        if t in block_types:
            continue
        if t == 0 and header_updates:
            lines = _edit_header(lines, header_updates)
            found |= {k for k in header_updates
                      if any(l.split("=")[0].strip() == k for l in lines if "=" in l)}
        out.extend(lines)
    missing = set(header_updates) - found
    if missing:
        raise KeyError(f"header lines not found: {sorted(missing)}")
    dst.write_text("".join(out))
    _copy_k(src, dst)
    return dst


def copy_with_zero_rayleigh(src, dst) -> Path:
    """Copy with every Rayleigh coefficient in block 3 set to zero."""
    dst = Path(dst)
    zero = lambda m: "0.000000000E+00".rjust(len(m.group(0)))  # noqa: E731
    out = []
    for t, lines in _segments(src):
        if t == 3:
            lines = [lines[0]] + [_FLOAT_RE.sub(zero, l) for l in lines[1:-1]] + [lines[-1]]
        out.extend(lines)
    dst.write_text("".join(out))
    _copy_k(src, dst)
    return dst
