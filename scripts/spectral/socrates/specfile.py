"""SOCRATES spectral files: an in-memory model, a reader and a writer.

A spectral file is a text file of ``*BLOCK`` ... ``*END`` blocks plus an
"extended" file ``<path>_k`` that holds the large tables (k-term lookup tables,
the Planck table, continuum k-tables, sub-band mappings).

The layouts are copied from SOCRATES 25.11:
``radiance_core/read_spectrum.F90`` (reader) and ``general/out_spectrum.f90``
(writer). Every number is written with the Fortran edit descriptor SOCRATES
itself uses (``1PE16.9`` in the main file, ``1PE13.6`` in the k-tables,
``1PE16.8E3`` in the Planck table), so a file that SOCRATES wrote reads and
writes back to the same digits.

Parsed blocks: 0, 1, 2, 3 (subtypes 0 and 1), 4 (versions 0 and 1),
5 (version 1: lookup and analytic scaling, optional ``i_scat``), 6 (table and
polynomial), 8, 9, 14, 18, 19. Every other block type (10, 11, 12, 15, 17, ...)
is kept verbatim and written back in file order.
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

# rad_pcf.F90: number of parameters of each scaling function, indexed by i_scale_fnc.
N_SCALE_VARIABLE = (0, 2, 3, 4, 0, 0, 6, 8, 10, 0, 0)
IP_SCALE_FNC_NULL = 0
IP_SCALE_NULL = 0
IP_SCALE_LOOKUP = 9
IP_SCALE_T_LOOKUP = 10

# gas_list_pcf.F90 name_absorb (index = SOCRATES gas type id - 1).
GAS_NAMES = (
    "Water Vapour", "Carbon Dioxide", "Ozone", "Dinitrogen Oxide", "Carbon monoxide",
    "Methane", "Oxygen", "Nitrogen monoxide", "Sulphur dioxide", "Nitrogen dioxide",
    "Ammonia", "Nitric acid", "Nitrogen", "CFC11", "CFC12", "CFC113", "HCFC22",
    "HFC125", "HFC134A", "CFC114", "Titanium oxide", "Vanadium oxide", "Hydrogen",
    "Helium", "Carbonyl sulphide", "Sodium", "Potassium", "Iron hydride",
    "Chromium hydride", "Lithium", "Rubidium", "Cesium", "Phosphine", "Acetylene",
    "Hydrogen cyanide", "Hydrogen sulphide", "Argon", "Dry air", "Atomic oxygen",
    "Atomic nitrogen", "Nitrate radical", "Dinitrogen pentoxide", "Nitrous acid",
    "Peroxynitric acid", "Hydrogen peroxide", "Ethane", "Methyl radical",
    "Formaldehyde", "Hydroperoxy radical", "Semiheavy water", "Hydrogen chloride",
    "Hydrogen fluoride", "cis-OSSO", "trans-OSSO", "OSO-S", "Acetaldehyde",
    "Methylhydroperoxide", "Acetone", "Methylglyoxal", "Glyoxal", "Propanal",
    "Glycolaldehyde", "Methyl ethyl ketone", "Methyl vinyl ketone", "Methacrolein",
    "Peroxyacetyl nitrate", "Methylnitrate", "Vinyl radical", "Ethylene",
    "Hydroxyl radical", "Formyl radical", "Dinitrogen tetroxide", "Cyanogen",
    "Hydrazine", "Dinitrogen trioxide",
)

# rad_pcf.F90 name_aerosol_component (index = aerosol type number - 1).
AEROSOL_NAMES = (
    "Water soluble", "Dust-like", "Oceanic", "Soot", "Volcanic Ash", "Sulphuric Acid",
    "Ammonium Sulphate", "Uncharacterized", "Saharan Dust", "Accum. Sulphate",
    "Aitken Sulphate", "Fresh Soot", "Aged Soot", "Generic NaCl", "NaCl film mode",
    "NaCl jet mode", "Dust Division 1", "Dust Division 2", "Dust Division 3",
    "Dust Division 4", "Dust Division 5", "Dust Division 6", "Biomass Division 1",
    "Biomass Division 2", "Biogenic", "Fresh fossil-fuel OC", "Aged fossil-fuel OC",
    "Delta aerosol", "Murk", "Ammonium nitrate", "Two-bin Dust Div 1",
    "Two-bin Dust Div 2",
)


# --------------------------------------------------------------------------
# Data model
# --------------------------------------------------------------------------

@dataclass
class GasKTerms:
    """k-terms of one gas in one band (one entry of block 5).

    ``scale_fn == 9`` (``ip_scale_lookup``): ``lookup`` holds k in m2/kg on the
    file's (p, T) grid, shape ``(nk, n_p, n_t)``, or ``(nk, n_p, n_t, n_gf)`` for a
    self-broadened gas; ``p_ref``/``t_ref`` are not used (NaN on read).
    Otherwise ``p_ref``/``t_ref`` and ``scale_params`` (``(nk, n_param)``, None when
    the scaling function has no parameters) give the analytic scaling.
    ``i_scat`` is the optional third column of the k-term rows (None if absent).
    """
    band: int
    gas_index: int
    k: np.ndarray
    w: np.ndarray
    scale_type: int = 2
    scale_fn: int = IP_SCALE_LOOKUP
    p_ref: float = math.nan
    t_ref: float = math.nan
    scale_params: np.ndarray | None = None
    i_scat: np.ndarray | None = None
    lookup: np.ndarray | None = None


@dataclass
class ContKTerms:
    """k-terms of one generalised continuum in one band (block 19).

    ``lookup`` is k in m5/kg2 on ``SpectralFile.cont_lookup_t``, shape ``(nk, n_t)``.
    ``overlap`` is ``i_cont_overlap_band`` (0, or the index of the gas the
    continuum is combined with). ``i_scat`` is the optional third column of the
    k-term rows (None if absent; no reference file has one).
    """
    band: int
    cont_index: int
    k: np.ndarray
    w: np.ndarray
    overlap: int = 0
    lookup: np.ndarray | None = None
    i_scat: np.ndarray | None = None


@dataclass
class Rayleigh:
    """Block 3. Subtype 0: ``coeff[n_band]`` for the whole gas; subtype 1:
    ``coeff[n_band, n_gas]`` for the gas indices in ``gases``. Units m2/kg."""
    subtype: int
    gases: list[int] | None
    coeff: np.ndarray


@dataclass
class PlanckTable:
    """Block 6 table: ``values[n_band, n]`` at ``theta = T / t_ref`` (as stored
    in the ``_k`` file, read_spectrum.F90:1838)."""
    t_ref: float
    theta: np.ndarray
    values: np.ndarray


@dataclass
class PlanckPoly:
    """Block 6 polynomial in T / t_ref: ``coeffs[n_band, degree + 1]``, constant term first."""
    t_ref: float
    coeffs: np.ndarray


@dataclass
class LegacyContTerm:
    """One block 9 entry: the old (non-generalised) continuum in one band."""
    band: int
    cont_index: int
    scale_fn: int
    p_ref: float
    t_ref: float
    k: float
    scale_params: np.ndarray


@dataclass
class LegacyContinuum:
    """Blocks 8 and 9. ``band_continua[i]`` lists the continuum types active in
    band i + 1; ``terms`` is None when the file has block 8 but no block 9."""
    index_water: int
    band_continua: list[list[int]]
    terms: list[LegacyContTerm] | None = None


@dataclass(kw_only=True)
class SpectralFile:
    """One SOCRATES spectral file (main file plus ``_k`` file).

    ``bands_m[i] = (long, short)`` wavelength limits of band i + 1 in m.
    Note the order: the file itself lists the short (lower) limit first.
    Indices into ``gases``/``continua`` (``band_gases``, ``gas_index``, ...) are
    1-based, as in the file.
    """
    bands_m: np.ndarray
    gases: list[int]
    band_gases: list[list[int]]
    gas_k: list[GasKTerms]
    continua: list[tuple[int, int]] = field(default_factory=list)
    band_overlap: list[int] | None = None
    block4_version: int = 1
    band_continua: list[list[int]] = field(default_factory=list)
    cont_major: list[bool] | None = None
    exclusions: list[list[int]] = field(default_factory=list)
    cont_k: list[ContKTerms] = field(default_factory=list)
    self_broadened: list[int] = field(default_factory=list)
    lookup_p: np.ndarray | None = None
    lookup_t: np.ndarray | None = None
    gas_fractions: np.ndarray | None = None
    cont_lookup_t: np.ndarray | None = None
    solar_fraction: np.ndarray | None = None
    rayleigh: Rayleigh | None = None
    planck: PlanckTable | PlanckPoly | None = None
    aerosols: list[int] = field(default_factory=list)
    nd_sub_band_gas: int | None = None
    legacy_continuum: LegacyContinuum | None = None
    verbatim_blocks: list[str] = field(default_factory=list)
    sub_band_k_text: str | None = None

    @property
    def n_band(self) -> int:
        return int(np.asarray(self.bands_m).shape[0])


# --------------------------------------------------------------------------
# Fortran number formatting and parsing
# --------------------------------------------------------------------------

_E3 = re.compile(r"E[+-]\d{3}")
_NO_E = re.compile(r"^([-+]?[0-9.]+)([-+]\d+)$")


def fortran_e(x: float, w: int, d: int, e: int | None = None) -> str:
    """One value in Fortran ``1PEw.d`` (or ``1PEw.dEe``) form, as gfortran writes it.

    Without ``Ee`` an exponent of 100..999 drops the letter (``1.234567-120``).
    """
    x = float(x)
    if not math.isfinite(x):
        raise ValueError(f"cannot write non-finite value {x!r} to a spectral file")
    mant, exp = f"{x:.{d}E}".split("E")
    ex = int(exp)
    if e is None:
        if abs(ex) <= 99:
            es = f"E{ex:+03d}"
        elif abs(ex) <= 999:
            es = f"{ex:+04d}"
        else:
            raise ValueError(f"exponent of {x!r} does not fit Fortran E{w}.{d}")
    else:
        es = f"E{ex:+0{e + 1}d}"
        if len(es) != e + 2:
            raise ValueError(f"exponent of {x!r} does not fit Fortran E{w}.{d}E{e}")
    s = mant + es
    if len(s) > w:
        raise ValueError(f"{x!r} does not fit Fortran E{w}.{d}")
    return s.rjust(w)


def parse_fortran_float(s: str) -> float:
    """Read one Fortran real field; blank reads as 0, ``1.0-120`` and ``D`` exponents allowed."""
    s = s.strip().replace("D", "E").replace("d", "E")
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        m = _NO_E.match(s)
        if m is None:
            raise
        return float(m.group(1) + "E" + m.group(2))


def parse_fixed_width(lines: list[str], width: int) -> np.ndarray:
    """All values in lines of back-to-back fields of ``width`` characters."""
    buf = "".join(lines)
    if len(buf) % width == 0:
        try:
            return np.frombuffer(buf.encode("ascii"), dtype=f"S{width}").astype(float)
        except ValueError:
            pass
        return np.array([parse_fortran_float(buf[i:i + width])
                         for i in range(0, len(buf), width)])
    # Not pure fixed width (e.g. hand-edited): fall back to fields per line.
    out = []
    for line in lines:
        line = line.rstrip()
        n = len(line) // width + (len(line) % width > 0)
        start = len(line) - n * width
        out.extend(parse_fortran_float(line[max(0, start + i * width):start + (i + 1) * width])
                   for i in range(n))
    return np.array(out, dtype=float)


def _e_records(values, n_per_record: int, per_line: int, w: int, d: int,
               e: int | None = None) -> list[str]:
    """Write records of ``n_per_record`` values with ``(per_line(1PEw.d))``: each
    record starts a new line and fills lines of ``per_line`` fields."""
    vals = np.asarray(values, dtype=float).ravel()
    if vals.size == 0:
        return []
    if not np.all(np.isfinite(vals)):
        raise ValueError("cannot write non-finite values to a spectral file")
    if e is None:
        fmt = f"%{w}.{d}E"
        s = "".join([fmt % v for v in vals.tolist()])
        if _E3.search(s):
            s = "".join([fortran_e(v, w, d) for v in vals.tolist()])
    else:
        s = "".join([fortran_e(v, w, d, e) for v in vals.tolist()])
    rec = n_per_record * w
    step = per_line * w
    lines = []
    for r in range(0, len(s), rec):
        r_s = s[r:r + rec]
        lines.extend(r_s[j:j + step] for j in range(0, rec, step))
    return lines


def _lines_per_record(n: int, per_line: int) -> int:
    return max(1, -(-n // per_line))


def _e16(x) -> str:
    return fortran_e(x, 16, 9)


def _int(line: str, a: int, b: int) -> int:
    s = line[a:b].strip()
    return int(s) if s else 0


def _flt(line: str, a: int, b: int) -> float:
    return parse_fortran_float(line[a:b])


def _read_group(lines, pos, n, lead, pre, w, post, per_line, lead_rest, conv):
    """Read n items laid out as ``(lead, per_line(pre, field w, post))`` with
    Fortran format reversion: later lines start at ``lead_rest``."""
    out = []
    col = lead
    on_line = 0
    while len(out) < n:
        if on_line == per_line:
            pos += 1
            col = lead_rest
            on_line = 0
        line = lines[pos]
        out.append(conv(line, col + pre, col + pre + w))
        col += pre + w + post
        on_line += 1
    return out, pos + 1


def _write_group(items, first_prefix, pre, post, per_line, rest_prefix):
    """Write already formatted items as ``(prefix, per_line(pre, item, post))``.

    Trailing blanks (from ``post``) are not written, as gfortran does."""
    lines = []
    for i in range(0, len(items), per_line):
        prefix = first_prefix if i == 0 else rest_prefix
        chunk = [" " * pre + it for it in items[i:i + per_line]]
        lines.append(prefix + (" " * post).join(chunk))
    return lines


def _ints3(values, lead, per_line):
    """``(lead x, per_line(2x, i3))``, the index lists of blocks 4, 8, 18."""
    return _write_group([f"{v:3d}" for v in values], " " * lead, 2, 0, per_line, "")


# --------------------------------------------------------------------------
# Reader
# --------------------------------------------------------------------------

_HEADER = re.compile(r"\*BLOCK:\s*TYPE\s*=\s*(\d+)\s*:\s*SUBTYPE\s*=\s*(\d+)"
                     r"\s*:\s*VERSION\s*=\s*(\d+)", re.I)
_BLOCK5_TITLE = "Band        Gas, Number of k-terms, Scaling type and scaling function,"


def _split_blocks(text: str):
    """[(type, subtype, version, lines incl. header and *END)] in file order."""
    lines = text.split("\n")
    blocks = []
    i = 0
    while i < len(lines):
        if lines[i].startswith("*BLOCK"):
            m = _HEADER.match(lines[i])
            if m is None:
                raise ValueError(f"bad block header: {lines[i]!r}")
            j = i + 1
            while j < len(lines) and not lines[j].startswith("*END"):
                j += 1
            if j == len(lines):
                raise ValueError(f"block not terminated: {lines[i]!r}")
            blocks.append((int(m.group(1)), int(m.group(2)), int(m.group(3)), lines[i:j + 1]))
            i = j + 1
        else:
            i += 1
    return blocks


def _read_k_sections(path: str):
    """``{name: lines between '*BLOCK: name' and '*END'}`` of the ``_k`` file,
    plus the raw text of each section."""
    try:
        with open(path) as f:
            lines = f.read().split("\n")
    except FileNotFoundError:
        return {}, {}
    body, raw = {}, {}
    i = 0
    while i < len(lines):
        if lines[i].startswith("*BLOCK"):
            name = lines[i][8:].strip()
            j = i + 1
            while j < len(lines) and not lines[j].startswith("*END"):
                j += 1
            body[name] = lines[i + 1:j]
            raw[name] = "\n".join(lines[i:j + 1]) + "\n"
            i = j + 1
        else:
            i += 1
    return body, raw


def _unsupported(t, s, v):
    raise NotImplementedError(
        f"spectral file block type {t} subtype {s} version {v} is not supported")


def read_spectral_file(path: str) -> SpectralFile:
    """Read ``path`` and, if present, ``path + "_k"``."""
    with open(path) as f:
        blocks = _split_blocks(f.read())
    ksec, kraw = _read_k_sections(path + "_k")

    st = dict(gases=[], aerosols=[], continua=[], verbatim_blocks=[], gas_k=[],
              cont_k=[], band_gases=[], band_continua=[], self_broadened=[])
    n_band = None
    nd_sub_band_gas = None
    for t, s, v, lines in blocks:
        body = lines[1:-1]
        key = (t, s, v)
        if t == 0:
            if key != (0, 0, 2):
                _unsupported(t, s, v)
            n_band, nd_sub_band_gas = _read_block0(body, st)
        elif t == 1:
            if key != (1, 0, 0):
                _unsupported(t, s, v)
            st["bands_m"] = np.array([(_flt(ln, 32, 48), _flt(ln, 12, 28))
                                      for ln in body[3:3 + n_band]])
        elif t == 2:
            if key != (2, 0, 0):
                _unsupported(t, s, v)
            st["solar_fraction"] = np.array([_flt(ln, 12, 28) for ln in body[2:2 + n_band]])
        elif t == 3:
            st["rayleigh"] = _read_block3(s, v, body, n_band)
        elif t == 4:
            if s != 0 or v not in (0, 1):
                _unsupported(t, s, v)
            _read_block4(v, body, n_band, st)
        elif t == 5:
            if key != (5, 0, 1):
                _unsupported(t, s, v)
            _read_block5(body, n_band, st, ksec)
        elif t == 6:
            if key != (6, 0, 1):
                _unsupported(t, s, v)
            st["planck"] = _read_block6(body, n_band, ksec)
        elif t == 8:
            if key != (8, 0, 0):
                _unsupported(t, s, v)
            st["legacy_continuum"] = _read_block8(body, n_band)
        elif t == 9:
            if key != (9, 0, 0):
                _unsupported(t, s, v)
            st["legacy_continuum"].terms = _read_block9(body, st["legacy_continuum"])
        elif t == 14:
            if key != (14, 0, 0):
                _unsupported(t, s, v)
            st["exclusions"] = _read_block14(body, n_band)
        elif t == 18:
            if key != (18, 0, 0):
                _unsupported(t, s, v)
            _read_block18(body, n_band, st)
        elif t == 19:
            if key != (19, 0, 0):
                _unsupported(t, s, v)
            _read_block19(body, n_band, st, ksec)
        else:
            st["verbatim_blocks"].append("\n".join(lines) + "\n")

    if "sub-band mapping" in kraw:
        st["sub_band_k_text"] = kraw["sub-band mapping"]
        st["nd_sub_band_gas"] = nd_sub_band_gas
    return SpectralFile(**st)


def _read_block0(body, st):
    n_band = n_gas = n_aer = n_cont = 0
    nd_sub_band_gas = None
    i = 0
    while i < len(body):
        line = body[i]
        stripped = line.strip()
        if stripped == "List of indexing numbers and absorbers.":
            st["gases"] = [_int(ln, 12, 17) for ln in body[i + 2:i + 2 + n_gas]]
            i += 2 + n_gas
            continue
        if stripped == "List of indexing numbers of aerosols.":
            st["aerosols"] = [_int(ln, 12, 17) for ln in body[i + 2:i + 2 + n_aer]]
            i += 2 + n_aer
            continue
        if stripped == "Listing of continuum indexing numbers and gases.":
            st["continua"] = [(_int(ln, 10, 15), _int(ln, 45, 50))
                              for ln in body[i + 2:i + 2 + n_cont]]
            i += 2 + n_cont
            continue
        if stripped == "List of photolysis pathways.":
            raise NotImplementedError("photolysis pathways in block 0 are not supported")
        if "=" in line:
            k = line.rfind("=")
            desc, val = line[:k].strip(), line[k + 1:]
            if desc in ("Number of spectral bands", "nd_band"):
                n_band = int(val)
            elif desc in ("Total number of gaseous absorbers", "nd_species"):
                n_gas = int(val)
            elif desc in ("Total number of aerosols", "nd_aerosol_species"):
                n_aer = int(val)
            elif desc in ("Total number of generalised continua", "nd_cont"):
                n_cont = int(val)
            elif desc in ("Maximum number of spectral sub-bands in a band", "nd_sub_band_gas"):
                nd_sub_band_gas = int(val)
            elif desc in ("Total number of photolysis pathways", "nd_pathway"):
                if int(val) > 0:
                    raise NotImplementedError("photolysis pathways are not supported")
        i += 1
    return n_band, nd_sub_band_gas


def _read_block3(s, v, body, n_band):
    if (s, v) == (0, 0):
        return Rayleigh(0, None, np.array([_flt(ln, 12, 28) for ln in body[3:3 + n_band]]))
    if (s, v) == (1, 0):
        n_gas = _int(body[1], 38, 43)
        gases, pos = _read_group(body, 3, n_gas, 0, 2, 3, 0, 15, 0, _int)
        coeff = np.zeros((n_band, n_gas))
        for i in range(n_band):
            vals, pos = _read_group(body, pos + 1, n_gas, 0, 3, 16, 0, 4, 0, _flt)
            coeff[i] = vals
        return Rayleigh(1, gases, coeff)
    _unsupported(3, s, v)


def _read_block4(v, body, n_band, st):
    pos = 5
    per_line = 12 if v == 1 else 4
    overlap = []
    for _ in range(n_band):
        row = body[pos]
        n = _int(row, 12, 17)
        overlap.append(_int(row, 24, 29))
        pos += 1
        idx = []
        if n > 0:
            idx, pos = _read_group(body, pos, n, 5, 2, 3, 0, per_line, 0, _int)
        st["band_gases"].append(idx)
    st["block4_version"] = v
    st["band_overlap"] = overlap if v == 1 else None


def _read_block5(body, n_band, st, ksec):
    n_gas = len(st["gases"])
    sb = [0] * n_gas
    pos = 0
    while True:
        if pos >= len(body):
            raise ValueError("block 5 has no k-term table header")
        line = body[pos].rstrip()
        if line == "Self-broadened indexing numbers of all absorbers.":
            sb, pos = _read_group(body, pos + 2, n_gas, 0, 2, 3, 0, 6, 0, _int)
            continue
        if line == _BLOCK5_TITLE:
            pos += 3
            break
        pos += 1
    st["self_broadened"] = [1 if x > 0 else 0 for x in sb]

    terms = []
    n_pt = None
    for i in range(n_band):
        for _ in st["band_gases"][i]:
            row = body[pos]
            band, gas, nk = _int(row, 0, 5), _int(row, 12, 17), _int(row, 24, 29)
            scale_type, fn = _int(row, 36, 41), _int(row, 48, 53)
            pos += 1
            p_ref = t_ref = math.nan
            if fn == IP_SCALE_LOOKUP:
                this = (_int(body[pos], 7, 12), _int(body[pos], 19, 24))
                if n_pt is not None and this != n_pt:
                    raise ValueError("P/T lookup table size is not consistent")
                n_pt = this
            elif fn == IP_SCALE_T_LOOKUP:
                raise NotImplementedError("temperature-only k lookup (scale_fn 10)")
            else:
                p_ref, t_ref = _flt(body[pos], 6, 22), _flt(body[pos], 28, 44)
            pos += 1
            n_par = N_SCALE_VARIABLE[fn]
            k = np.empty(nk)
            w = np.empty(nk)
            i_scat = np.zeros(nk, dtype=int)
            has_scat = False
            params = np.empty((nk, n_par))
            for m in range(nk):
                row = body[pos]
                k[m], w[m] = _flt(row, 3, 19), _flt(row, 22, 38)
                if row[38:41].strip():
                    has_scat = True
                    i_scat[m] = _int(row, 38, 41)
                if n_par:
                    params[m], pos = _read_group(body, pos, n_par, 41, 0, 16, 3, 2, 41, _flt)
                else:
                    pos += 1
            terms.append(GasKTerms(
                band=band, gas_index=gas, k=k, w=w, scale_type=scale_type, scale_fn=fn,
                p_ref=p_ref, t_ref=t_ref, scale_params=params if n_par else None,
                i_scat=i_scat if has_scat else None))
    st["gas_k"] = terms

    if n_pt is None:
        return
    if "k-table" not in ksec:
        raise ValueError("block 5 uses k lookup tables but the _k file has no k-table")
    kt = ksec["k-table"]
    n_p, n_t = n_pt
    pos = 2
    lpr = _lines_per_record(1 + n_t, 6)
    pt = parse_fixed_width(kt[pos:pos + n_p * lpr], 13).reshape(n_p, 1 + n_t)
    pos += n_p * lpr
    st["lookup_p"] = pt[:, 0].copy()
    st["lookup_t"] = pt[:, 1:].copy()
    n_gf = 0
    if any(st["self_broadened"]):
        n_gf = _int(kt[pos + 1], 14, 18)
        lpr = _lines_per_record(n_gf, 6)
        st["gas_fractions"] = parse_fixed_width(kt[pos + 2:pos + 2 + lpr], 13)
        pos += 2 + lpr
    lpr = _lines_per_record(n_t, 6)
    for g in terms:
        if g.scale_fn != IP_SCALE_LOOKUP:
            continue
        head = kt[pos + 1]
        m = re.match(r"Band:\s*(\d+), gas:\s*(\d+), k-terms:\s*(\d+)", head)
        if m is None or (int(m.group(1)), int(m.group(2)), int(m.group(3))) != (
                g.band, g.gas_index, len(g.k)):
            raise ValueError(f"_k k-table out of step with block 5 at {head!r}")
        pos += 2
        nk = len(g.k)
        if st["self_broadened"][g.gas_index - 1]:
            n_lines = nk * n_gf * n_p * lpr
            arr = parse_fixed_width(kt[pos:pos + n_lines], 13).reshape(nk, n_gf, n_p, n_t)
            g.lookup = np.ascontiguousarray(arr.transpose(0, 2, 3, 1))
        else:
            n_lines = nk * n_p * lpr
            g.lookup = parse_fixed_width(kt[pos:pos + n_lines], 13).reshape(nk, n_p, n_t)
        pos += n_lines


def _read_block6(body, n_band, ksec):
    kind = body[1][14:24].strip()
    n = _int(body[2], 24, 29)
    t_ref = _flt(body[2], 55, 71)
    if kind.startswith("table"):
        pl = ksec["Planck table"]
        lpr = _lines_per_record(n, 5)
        theta = parse_fixed_width(pl[1:1 + lpr], 16)
        pos = 1 + lpr
        values = np.empty((n_band, n))
        for i in range(n_band):
            values[i] = parse_fixed_width(pl[pos + 2:pos + 2 + lpr], 16)
            pos += 2 + lpr
        return PlanckTable(t_ref=t_ref, theta=theta, values=values)
    coeffs = np.empty((n_band, n + 1))
    pos = 5
    for i in range(n_band):
        coeffs[i], pos = _read_group(body, pos, n + 1, 12, 0, 16, 4, 3, 12, _flt)
    return PlanckPoly(t_ref=t_ref, coeffs=coeffs)


def _read_block8(body, n_band):
    pos = 5
    band_continua = []
    for _ in range(n_band):
        n = _int(body[pos], 12, 17)
        pos += 1
        idx = []
        if n > 0:
            idx, pos = _read_group(body, pos, n, 5, 2, 3, 0, 4, 0, _int)
        band_continua.append(idx)
    index_water = _int(body[pos + 1], 22, 27)
    return LegacyContinuum(index_water=index_water, band_continua=band_continua)


def _read_block9(body, lc):
    pos = 3
    terms = []
    for i, conts in enumerate(lc.band_continua):
        for _ in conts:
            row = body[pos]
            band, cont, fn = _int(row, 0, 5), _int(row, 12, 17), _int(row, 24, 29)
            p_ref, t_ref = _flt(body[pos + 1], 6, 22), _flt(body[pos + 1], 28, 44)
            k = _flt(body[pos + 2], 6, 22)
            n_par = N_SCALE_VARIABLE[fn]
            params = []
            pos += 2
            if n_par:
                params, pos = _read_group(body, pos, n_par, 22, 6, 16, 0, 2, 22, _flt)
            else:
                pos += 1
            terms.append(LegacyContTerm(band=band, cont_index=cont, scale_fn=fn, p_ref=p_ref,
                                        t_ref=t_ref, k=k, scale_params=np.array(params)))
    return terms


def _read_block14(body, n_band):
    pos = 3
    out = []
    for _ in range(n_band):
        n = _int(body[pos], 12, 17)
        pos += 1
        idx = []
        if n > 0:
            idx, pos = _read_group(body, pos, n, 14, 3, 5, 0, 8, 0, _int)
        out.append(idx)
    return out


def _read_block18(body, n_band, st):
    pos = 6
    major = []
    for _ in range(n_band):
        row = body[pos]
        n = _int(row, 12, 17)
        major.append("T" in row[24:29].upper())
        pos += 1
        idx = []
        if n > 0:
            idx, pos = _read_group(body, pos, n, 5, 2, 3, 0, 4, 0, _int)
        st["band_continua"].append(idx)
    st["cont_major"] = major


def _read_block19(body, n_band, st, ksec):
    n_t = _int(body[1], 42, 47)
    pos = 4
    terms = []
    for i in range(n_band):
        for _ in st["band_continua"][i]:
            row = body[pos]
            band, idx = _int(row, 0, 5), _int(row, 12, 17)
            nk, overlap = _int(row, 24, 29), _int(row, 36, 41)
            pos += 1
            k = np.array([_flt(ln, 3, 19) for ln in body[pos:pos + nk]])
            w = np.array([_flt(ln, 22, 38) for ln in body[pos:pos + nk]])
            scat = [ln[38:41] for ln in body[pos:pos + nk]]
            i_scat = None
            if any(x.strip() for x in scat):
                i_scat = np.array([int(x) if x.strip() else 0 for x in scat])
            pos += nk
            terms.append(ContKTerms(band=band, cont_index=idx, k=k, w=w, overlap=overlap,
                                    i_scat=i_scat))
    st["cont_k"] = terms
    if "continuum k-table" not in ksec:
        raise ValueError("block 19 needs the continuum k-table in the _k file")
    ct = ksec["continuum k-table"]
    lpr = _lines_per_record(n_t, 6)
    st["cont_lookup_t"] = parse_fixed_width(ct[2:2 + lpr], 13)
    pos = 2 + lpr
    for c in terms:
        head = ct[pos + 1]
        m = re.match(r"Band:\s*(\d+), continuum:\s*(\d+), k-terms:\s*(\d+)", head)
        if m is None or (int(m.group(1)), int(m.group(2)), int(m.group(3))) != (
                c.band, c.cont_index, len(c.k)):
            raise ValueError(f"_k continuum k-table out of step with block 19 at {head!r}")
        pos += 2
        n_lines = len(c.k) * lpr
        c.lookup = parse_fixed_width(ct[pos:pos + n_lines], 13).reshape(len(c.k), n_t)
        pos += n_lines


# --------------------------------------------------------------------------
# Writer
# --------------------------------------------------------------------------

def _header(t, s, v, lower=False):
    word = "version" if lower else "VERSION"
    return f"*BLOCK: TYPE ={t:5d}: SUBTYPE ={s:5d}: {word} ={v:5d}"


def _name(table, i):
    name = table[i - 1] if 1 <= i <= len(table) else f"Type {i}"
    return f"{name:<20s}"


def _find_gas(spec, band, gas):
    found = [g for g in spec.gas_k if g.band == band and g.gas_index == gas]
    if len(found) != 1:
        raise ValueError(f"expected one GasKTerms for band {band}, gas {gas}; got {len(found)}")
    return found[0]


def _find_cont(spec, band, cont):
    found = [c for c in spec.cont_k if c.band == band and c.cont_index == cont]
    if len(found) != 1:
        raise ValueError(
            f"expected one ContKTerms for band {band}, continuum {cont}; got {len(found)}")
    return found[0]


def _ordered_gas_k(spec):
    """gas_k in block 4 order (as out_spectrum.f90 writes block 5)."""
    out = [_find_gas(spec, i + 1, g) for i, gl in enumerate(spec.band_gases) for g in gl]
    if len(out) != len(spec.gas_k):
        raise ValueError("gas_k has entries for (band, gas) pairs not listed in band_gases")
    return out


def _ordered_cont_k(spec):
    """cont_k in block 18 order (as out_spectrum.f90 writes block 19)."""
    out = [_find_cont(spec, i + 1, c) for i, cl in enumerate(spec.band_continua) for c in cl]
    if len(out) != len(spec.cont_k):
        raise ValueError("cont_k has entries for (band, continuum) pairs not in band_continua")
    return out


def _block0(spec, gas_k, cont_k):
    out = [_header(0, 0, 2), "Summary of spectral data.",
           f"Number of spectral bands = {spec.n_band:5d}",
           f"Total number of gaseous absorbers = {len(spec.gases):5d}"]
    nd_k = max((len(g.k) for g in gas_k), default=0)
    if nd_k > 0:
        out.append(f"Maximum number of k-terms in a band = {nd_k:5d}")
    if spec.sub_band_k_text is not None and spec.nd_sub_band_gas:
        out.append(f"Maximum number of spectral sub-bands in a band ={spec.nd_sub_band_gas:6d}")
    if spec.continua:
        out.append(f"Total number of generalised continua = {len(spec.continua):5d}")
        nd_kc = max((len(c.k) for c in cont_k), default=0)
        if nd_kc > 0:
            out.append(f"Maximum number of continuum k-terms in a band = {nd_kc:5d}")
    if spec.aerosols:
        out.append(f"Total number of aerosols = {len(spec.aerosols):5d}")
    out += ["List of indexing numbers and absorbers.",
            "Index       Absorber(identifier and name)"]
    out += [f"{i:5d}       {t:5d}       {_name(GAS_NAMES, t)}"
            for i, t in enumerate(spec.gases, 1)]
    if spec.continua:
        out += ["Listing of continuum indexing numbers and gases.",
                "Index     Gas 1(index and name)              Gas 2(index and name)"]
        for j, (g1, g2) in enumerate(spec.continua, 1):
            out.append(f"{j:5d}     {g1:5d}     {_name(GAS_NAMES, spec.gases[g1 - 1])}"
                       f"     {g2:5d}     {_name(GAS_NAMES, spec.gases[g2 - 1])}")
    if spec.aerosols:
        out += ["List of indexing numbers of aerosols.",
                "Index       Aerosol(type number and name)"]
        out += [f"{i:5d}       {t:5d}       {_name(AEROSOL_NAMES, t)}"
                for i, t in enumerate(spec.aerosols, 1)]
    return out + ["*END"]


def _block1(spec):
    out = [_header(1, 0, 0), "Specification of spectral intervals",
           "Limits of spectral intervals (wavelengths in m.)",
           "Band        Lower limit         Upper limit"]
    for i, (long_, short) in enumerate(np.asarray(spec.bands_m, float), 1):
        out.append(f"{i:5d}   " + f"    {_e16(short)}    {_e16(long_)}")
    return out + ["*END"]


def _block2(spec):
    out = [_header(2, 0, 0), "Normalized solar flux in each spectral interval.",
           "Band        Normalized flux"]
    out += [f"{i:5d}       {_e16(x)}" for i, x in enumerate(spec.solar_fraction, 1)]
    return out + ["*END"]


def _block3(spec):
    r = spec.rayleigh
    title = "Rayleigh mass scattering coefficients at STP: unit m**2/kg"
    if r.subtype == 0:
        out = [_header(3, 0, 0), title, "Band        Rayleigh coefficient", " " * 17 + "m2/kg"]
        out += [f"{i:5d}       {_e16(x)}" for i, x in enumerate(np.ravel(r.coeff), 1)]
    elif r.subtype == 1:
        out = [_header(3, 1, 0), title,
               f"Number of Rayleigh scattering gases = {len(r.gases):5d}",
               "Indexing numbers of gases"]
        out += _write_group([f"{g:3d}" for g in r.gases], "", 2, 0, 15, "")
        coeff = np.asarray(r.coeff, float).reshape(spec.n_band, len(r.gases))
        for i in range(spec.n_band):
            out.append(f"Band = {i + 1:5d}     Rayleigh scattering coefficient for each gas:")
            out += _write_group([_e16(x) for x in coeff[i]], "", 3, 0, 4, "")
    else:
        raise ValueError(f"Rayleigh subtype {r.subtype} not supported")
    return out + ["*END"]


def _block4(spec):
    v = spec.block4_version
    out = [_header(4, 0, v), "Gaseous absorbers in each interval",
           "(The number is the indexing number of the species as set out",
           " in the summary block 0.)",
           "A zero indicates that there is no gaseous absorption in the interval."]
    if v == 1:
        out.append("Band, number of absorbers and overlap method, followed by indexing numbers")
        overlap = spec.band_overlap or [0] * spec.n_band
    elif v == 0:
        out.append("Band        Number of active absorbers followed by indexing numbers")
    else:
        raise ValueError(f"block 4 version {v} not supported")
    for i, gl in enumerate(spec.band_gases, 1):
        if v == 1:
            out.append(f"{i:5d}       {len(gl):5d}       {overlap[i - 1]:5d}")
            out += _ints3(gl, 5, 12)
        else:
            out.append(f"{i:5d}       {len(gl):5d}")
            out += _ints3(gl, 5, 4)
    return out + ["*END"]


def _block5(spec, gas_k):
    out = [_header(5, 0, 1, lower=True),
           "Exponential sum fiting coefficients: (exponents: m2/kg)"]
    sb = list(spec.self_broadened) or [0] * len(spec.gases)
    if any(sb):
        index_sb = np.cumsum([1 if x else 0 for x in sb]) * np.array([1 if x else 0 for x in sb])
        out += ["Self-broadened indexing numbers of all absorbers.",
                "(Zero means no self-broadening.)"]
        out += _write_group([f"{x:3d}" for x in index_sb], "", 2, 0, 6, "")
    out += [_BLOCK5_TITLE,
            "             followed by reference pressure and temperature,",
            "                   k-terms, weights and scaling parameters."]
    for g in gas_k:
        fn = g.scale_fn
        scale_type = IP_SCALE_NULL if fn == IP_SCALE_FNC_NULL else g.scale_type
        nk = len(g.k)
        out.append(f"{g.band:5d}       {g.gas_index:5d}       {nk:5d}       "
                   f"{scale_type:5d}       {fn:5d}")
        if fn == IP_SCALE_LOOKUP:
            if spec.lookup_p is None or spec.lookup_t is None:
                raise ValueError("scale_fn 9 (lookup) needs lookup_p and lookup_t")
            n_p, n_t = np.asarray(spec.lookup_t).shape
            out.append(f"       {n_p:5d}       {n_t:5d}")
        elif fn == IP_SCALE_T_LOOKUP:
            raise NotImplementedError("temperature-only k lookup (scale_fn 10)")
        else:
            out.append(f"      {_e16(g.p_ref)}      {_e16(g.t_ref)}")
        n_par = N_SCALE_VARIABLE[fn]
        params = None if not n_par else np.asarray(g.scale_params, float).reshape(nk, n_par)
        i_scat = np.zeros(nk, int) if g.i_scat is None else np.asarray(g.i_scat, int)
        for m in range(nk):
            line = f"   {_e16(g.k[m])}   {_e16(g.w[m])}"
            if i_scat[m] != 0:
                line += f"{i_scat[m]:3d}"
            if n_par:
                if i_scat[m] == 0:
                    line += "   "
                items = [_e16(x) for x in params[m]]
                rows = _write_group(items, "", 0, 3, 2, " " * 41)
                out.append(line + rows[0])
                out += rows[1:]
            else:
                out.append(line)
    return out + ["*END"]


def _k_table(spec, gas_k):
    lookup = [g for g in gas_k if g.scale_fn == IP_SCALE_LOOKUP]
    if not lookup:
        return []
    p = np.asarray(spec.lookup_p, float)
    t = np.asarray(spec.lookup_t, float)
    n_p, n_t = t.shape
    out = ["*BLOCK: k-table     ", "",
           f"Lookup table: {n_p:4d} pressures, {n_t:4d} temperatures."]
    out += _e_records(np.column_stack([p, t]), 1 + n_t, 6, 13, 6)
    sb = list(spec.self_broadened) or [0] * len(spec.gases)
    if any(sb):
        gf = np.asarray(spec.gas_fractions, float)
        out += ["", f"Lookup table: {len(gf):4d} gas fractions."]
        out += _e_records(gf, len(gf), 6, 13, 6)
    for g in lookup:
        nk = len(g.k)
        out += ["", f"Band: {g.band:4d}, gas: {g.gas_index:4d}, k-terms: {nk:4d}"]
        tab = np.asarray(g.lookup, float)
        if sb[g.gas_index - 1]:
            if tab.shape != (nk, n_p, n_t, len(spec.gas_fractions)):
                raise ValueError(f"lookup shape {tab.shape} for self-broadened gas "
                                 f"{g.gas_index} in band {g.band}")
            tab = tab.transpose(0, 3, 1, 2)
        elif tab.shape != (nk, n_p, n_t):
            raise ValueError(f"lookup shape {tab.shape} for gas {g.gas_index} in band {g.band}")
        out += _e_records(tab, n_t, 6, 13, 6)
    return out + ["*END"]


def _block6(spec):
    pl = spec.planck
    out = [_header(6, 0, 1, lower=True), "Thermal source function."]
    kout = []
    if isinstance(pl, PlanckTable):
        theta = np.asarray(pl.theta, float)
        values = np.asarray(pl.values, float).reshape(spec.n_band, len(theta))
        out += ["Type of data: table     ",
                f"Number of data points = {len(theta):5d}: Reference temperature = "
                f"{_e16(pl.t_ref)}"]
        kout = ["*BLOCK: Planck table", ""]
        kout += _e_records(theta, len(theta), 5, 16, 8, 3)
        for i in range(spec.n_band):
            kout += ["", f"Band: {i + 1:4d}"]
            kout += _e_records(values[i], len(theta), 5, 16, 8, 3)
        kout.append("*END")
    elif isinstance(pl, PlanckPoly):
        coeffs = np.asarray(pl.coeffs, float).reshape(spec.n_band, -1)
        out += ["Type of data: polynomial",
                f"Degree of polynomial =  {coeffs.shape[1] - 1:5d}: Reference temperature = "
                f"{_e16(pl.t_ref)}",
                "Coefficients in each band.", "Band" + " " * 10 + "w/m2"]
        for i in range(spec.n_band):
            out += _write_group([_e16(x) for x in coeffs[i]], f"{i + 1:5d}       ", 0, 4, 3,
                                " " * 12)
    else:
        raise ValueError(f"unknown Planck data {type(pl)}")
    return out + ["*END"], kout


def _block8(spec):
    lc = spec.legacy_continuum
    out = [_header(8, 0, 0), "Continuum absorbers in each interval",
           "(The number is the indexing number of each type as set out",
           " in the module rad_pcf.)",
           "A zero indicates that there is no continuum absorption in the interval.",
           "Band         Number of active continua followed by indexing numbers"]
    for i, cl in enumerate(lc.band_continua, 1):
        out.append(f"{i:5d}       {len(cl):5d}")
        out += _ints3(cl, 5, 4)
    out += ["Indexing numbers of gases for continua:",
            f"     Index of water = {lc.index_water:5d}"]
    return out + ["*END"]


def _block9(spec):
    lc = spec.legacy_continuum
    out = [_header(9, 0, 0), "Continuum absorption coefficients: (units: m5/(kg.mol))",
           "Band        Continuum   scaling function followed by reference pressure and",
           "             Temperature, Extinction, and Scaling parameters"]
    for i, cl in enumerate(lc.band_continua, 1):
        for c in cl:
            found = [x for x in lc.terms if x.band == i and x.cont_index == c]
            if len(found) != 1:
                raise ValueError(f"expected one block 9 term for band {i}, continuum {c}")
            x = found[0]
            out.append(f"{i:5d}       {c:5d}       {x.scale_fn:5d}")
            out.append(f"      {_e16(x.p_ref)}      {_e16(x.t_ref)}")
            items = [_e16(v) for v in np.ravel(x.scale_params)]
            items = items[:N_SCALE_VARIABLE[x.scale_fn]]
            if items:
                rows = _write_group(items, "", 6, 0, 2, " " * 22)
                out.append(f"      {_e16(x.k)}" + rows[0])
                out += rows[1:]
            else:
                out.append(f"      {_e16(x.k)}")
    return out + ["*END"]


def _block14(spec):
    out = [_header(14, 0, 0), "Regions excluded from specific bands",
           "A zero indicates that no bands have been excluded from the particular band.",
           "Band                  Number of excluded bands followed by indices."]
    for i, ex in enumerate(spec.exclusions, 1):
        out.append(f"{i:5d}       {len(ex):5d}")
        out += _write_group([f"{x:5d}" for x in ex], " " * 14, 3, 0, 8, "")
    return out + ["*END"]


def _block18(spec):
    major = spec.cont_major or [False] * spec.n_band
    out = [_header(18, 0, 0), "Generalised continua in each interval",
           "(The number is the indexing number of the continuum as set out",
           " in the summary block 0.)",
           "A zero indicates that there in no generalised continuum absorption in the interval.",
           "Band        Number of active continua, flag for continuum being major absorber,",
           "            followed by indexing numbers"]
    band_continua = spec.band_continua or [[] for _ in range(spec.n_band)]
    for i, cl in enumerate(band_continua, 1):
        out.append(f"{i:5d}       {len(cl):5d}       {'T' if major[i - 1] else 'F':>5s}")
        out += _ints3(cl, 5, 4)
    return out + ["*END"]


def _block19(spec, cont_k):
    t = np.asarray(spec.cont_lookup_t, float)
    n_t = len(t)
    out = [_header(19, 0, 0),
           "Exponential sum fiting continuum coefficients: (exponents: m5/kg2)",
           f"Number of temperatures in look-up table = {n_t:5d}",
           "Band        Continuum, number of k-terms, overlap treatment, ",
           "            followed by, k-terms and weights."]
    kout = ["", "*BLOCK: continuum k-table", "", f"Lookup table: {n_t:4d} temperatures."]
    kout += _e_records(t, n_t, 6, 13, 6)
    for c in cont_k:
        nk = len(c.k)
        out.append(f"{c.band:5d}       {c.cont_index:5d}       {nk:5d}       {c.overlap:5d}")
        i_scat = np.zeros(nk, int) if c.i_scat is None else np.asarray(c.i_scat, int)
        for m in range(nk):
            line = f"   {_e16(c.k[m])}   {_e16(c.w[m])}"
            out.append(line + (f"{i_scat[m]:3d}" if i_scat[m] else ""))
        tab = np.asarray(c.lookup, float)
        if tab.shape != (nk, n_t):
            raise ValueError(f"continuum lookup shape {tab.shape} for band {c.band}, "
                             f"continuum {c.cont_index}")
        kout += ["", f"Band: {c.band:4d}, continuum: {c.cont_index:4d}, k-terms: {nk:4d}"]
        kout += _e_records(tab, n_t, 6, 13, 6)
    return out + ["*END"], kout + ["*END"]


def _verbatim_type(text):
    m = _HEADER.match(text)
    if m is None:
        raise ValueError(f"verbatim block without a header: {text[:80]!r}")
    return int(m.group(1))


def write_spectral_file(spec: SpectralFile, path: str) -> None:
    """Write ``spec`` to ``path`` and, when any table needs it, ``path + "_k"``.

    Blocks are written in type order, as ``out_spectrum.f90`` does; verbatim
    blocks keep their file order among themselves.
    """
    if len(spec.band_gases) != spec.n_band:
        raise ValueError("band_gases must have one list per band")
    gas_k = _ordered_gas_k(spec)
    cont_k = _ordered_cont_k(spec) if spec.continua else []

    blocks = [(0, _block0(spec, gas_k, cont_k)), (1, _block1(spec))]
    if spec.solar_fraction is not None:
        blocks.append((2, _block2(spec)))
    if spec.rayleigh is not None:
        blocks.append((3, _block3(spec)))
    blocks.append((4, _block4(spec)))
    blocks.append((5, _block5(spec, gas_k)))
    k_parts = [_k_table(spec, gas_k)]
    if spec.sub_band_k_text is not None:
        k_parts.append(["", ""] + spec.sub_band_k_text.rstrip("\n").split("\n"))
    if spec.planck is not None:
        b6, k6 = _block6(spec)
        blocks.append((6, b6))
        k_parts.append(k6)
    if spec.legacy_continuum is not None:
        blocks.append((8, _block8(spec)))
        if spec.legacy_continuum.terms is not None:
            blocks.append((9, _block9(spec)))
    if spec.exclusions:
        blocks.append((14, _block14(spec)))
    if spec.continua:
        blocks.append((18, _block18(spec)))
        b19, k19 = _block19(spec, cont_k)
        blocks.append((19, b19))
        k_parts.append(k19)

    texts = [(t, "\n".join(lines) + "\n") for t, lines in blocks]
    texts += [(_verbatim_type(v), v if v.endswith("\n") else v + "\n")
              for v in spec.verbatim_blocks]
    texts.sort(key=lambda x: x[0])  # stable: verbatim blocks keep file order
    k_lines = [line for part in k_parts for line in part]
    # Each file is replaced atomically: both go to temp names in the same
    # directory, then os.replace puts the _k file first and the main file
    # last, so an interrupted write never leaves a half file in place. The
    # pair is not swapped atomically: if the second replace fails, a new _k
    # sits beside the old main file.
    outputs = []
    if k_lines:
        outputs.append((path + "_k", "\n".join(k_lines) + "\n"))
    outputs.append((path, "".join(t for _, t in texts)))
    tmps = []
    try:
        for dst, text in outputs:
            tmp = f"{dst}.tmp{os.getpid()}"
            tmps.append(tmp)
            with open(tmp, "w") as f:
                f.write(text)
        for tmp, (dst, _) in zip(tmps, outputs):
            os.replace(tmp, dst)
    finally:
        for tmp in tmps:
            if os.path.exists(tmp):
                os.remove(tmp)
