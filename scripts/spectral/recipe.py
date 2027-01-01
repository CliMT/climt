"""One recipe format for CORK tables and SOCRATES spectral files.

A recipe is a TOML file. ``format`` picks the back end, ``kind`` the
spectral range; the sections in ``SHARED_SECTIONS`` mean the same in both
formats; everything only one format needs lives in a table named after it::

    format = "socrates"            # or "cork"
    kind = "lw"                    # or "sw"
    name = "sp_lw_ga9"             # output file name
    description = "..."
    notes = ["..."]

    [bands]                        # shared
    edges_cm1 = [[lo, hi], ...]    # or N + 1 contiguous edges [e0, e1, ...]
    from_reference = "socrates:spectra/ga9/sp_lw_ga9"   # instead of edges_cm1
    exclude = {3 = [4]}            # band -> bands it excludes

    [weighting]                    # shared: kind = "planck" | "stellar", file, enhance
    [rayleigh]                     # shared: mode = "air" | "per_gas", gases

    [lines.H2O]                    # shared: what absorbs, from which lines
    source = "hitran"              # default; or a HITRAN .par path
    isotopologues = "all"          # for "hitran": "all" or [1, 2, ...]
    sha256 = "..."                 # for "hitran": optional pinned file sum
    source_by_band = {4 = "co2.par"}
    cutoff_cm1 = 25.0
    line_profile = "voigt"
    self_broadening_fractions = [0.0, 1.0]
    bands = [1, 2]                 # default: every band
    [lines.H2O.socrates]           # how SOCRATES fits it (max path, tolerance, ...)

    [continua.H2O-H2O]             # shared: source, file, bands
    [continua.H2O-H2O.socrates]    # SOCRATES fit options

    [socrates]                     # SOCRATES only: grid, gas_order, xsc, clouds,
                                   # planck_table
    [cork]                         # CORK only: ngpt, dnu_cm1, grids, composition, ...
                                   # (scripts.spectral.cork.recipe)
    [optimize]                     # CORK only: how to choose the bands and g-points;
                                   # ignored by build (scripts.spectral.optimize.settings)

This module checks what both formats share: ``format``, ``kind``, the key
names of the shared sections, and that no table of the other format appears.
Each format's parser checks its own tables and the values.

``load(path)`` returns a ``scripts.spectral.socrates.recipe.Recipe`` or a
``scripts.spectral.cork.recipe.CorkRecipe``.
"""
from __future__ import annotations

import tomllib

FORMATS = ("cork", "socrates")
KINDS = ("lw", "sw")
SHARED_SECTIONS = ("bands", "weighting", "lines", "continua", "rayleigh")

TOP_KEYS = frozenset({"format", "kind", "name", "description", "notes",
                      *SHARED_SECTIONS, *FORMATS, "optimize"})
BAND_KEYS = frozenset({"edges_cm1", "from_reference", "exclude"})
WEIGHTING_KEYS = frozenset({"kind", "file", "enhance"})
RAYLEIGH_KEYS = frozenset({"mode", "gases"})
LINE_KEYS = frozenset({"source", "source_by_band", "cutoff_cm1", "line_profile",
                       "self_broadening_fractions", "bands", "isotopologues", "sha256"})
CONTINUUM_KEYS = frozenset({"source", "file", "bands"})

# Keys of the pre-unified SOCRATES schema, refused with where they went.
_MOVED = {
    "source": 'replaced by kind = "lw" (thermal) or "sw" (solar)',
    "grid": "moved to [socrates.grid]",
    "xsc": "moved to [socrates.xsc]",
    "clouds": "moved to [socrates.clouds]",
    "planck_table": "moved to [socrates.planck_table]",
    "bands.gas_order": "moved to [socrates.gas_order]",
}


def _fmt_name(fmt: str) -> str:
    return "SOCRATES" if fmt == "socrates" else fmt.upper()


def check_keys(table, allowed, where: str) -> None:
    """Raise ``ValueError`` naming the first key of ``table`` not in ``allowed``."""
    if not isinstance(table, dict):
        raise ValueError(f"recipe key {where!r} must be a table")
    for k in table:
        if k not in allowed:
            name = f"{where}.{k}" if where else k
            hint = _MOVED.get(name)
            raise ValueError(f"unknown recipe key {name!r}"
                             + (f" ({hint})" if hint else f" (allowed: {sorted(allowed)})"))


def _check_entries(raw: dict, section: str, shared: frozenset, fmt: str, path: str) -> None:
    """[<section>.<NAME>] tables: shared keys, plus at most one sub-table named
    after this recipe's format."""
    entries = raw.get(section, {})
    if not isinstance(entries, dict):
        raise ValueError(f"recipe key {section!r} must be a table")
    for name, sec in entries.items():
        where = f"{section}.{name}"
        if not isinstance(sec, dict):
            raise ValueError(f"recipe key {where!r} must be a table")
        for k, v in sec.items():
            if k in FORMATS:
                if k != fmt:
                    raise ValueError(
                        f"recipe {path}: [{where}.{k}] is a {_fmt_name(k)} table, but this "
                        f'recipe has format = "{fmt}"')
                if not isinstance(v, dict):
                    raise ValueError(f"recipe key '{where}.{k}' must be a table")
            elif k not in shared:
                raise ValueError(
                    f"unknown recipe key '{where}.{k}' (shared keys of [{where}]: "
                    f"{sorted(shared)}; {_fmt_name(fmt)}-only keys go in [{where}.{fmt}])")


def check_shared(raw: dict, path: str) -> str:
    """Check what every recipe shares and return its format.

    Raises ``ValueError`` naming the key (and its section) for an unknown or
    misplaced key, a table belonging to the other format, or a bad ``format``
    or ``kind``.
    """
    fmt = raw.get("format")
    if fmt is None:
        old = [k for k in _MOVED if "." not in k and k in raw]
        if old:
            raise ValueError(
                f"recipe {path}: no 'format' key and old-schema key(s) "
                f"{', '.join(repr(k) for k in old)}: this recipe uses the pre-unified "
                'SOCRATES schema. Add format = "socrates" and move: '
                + "; ".join(f"{k} {_MOVED[k]}" for k in old)
                + " (see scripts/spectral/README.md)")
    if fmt not in FORMATS:
        raise ValueError(f"recipe {path}: format must be one of "
                         f"{', '.join(repr(f) for f in FORMATS)}, got {fmt!r}")
    for other in FORMATS:
        if other != fmt and other in raw:
            raise ValueError(f"recipe {path}: [{other}] is a {_fmt_name(other)} table, but "
                             f'this recipe has format = "{fmt}"')
    if "optimize" in raw:
        if fmt != "cork":
            raise ValueError(f"recipe {path}: [optimize] is for CORK tables, but this recipe "
                             f'has format = "{fmt}"')
        if not isinstance(raw["optimize"], dict):
            raise ValueError("recipe key 'optimize' must be a table")
    check_keys(raw, TOP_KEYS, "")
    for k in ("kind", "name", "bands", fmt):
        if k not in raw:
            raise ValueError(f"recipe {path}: missing required key {k!r}"
                             + (f' (format = "{fmt}" needs a [{fmt}] table)'
                                if k == fmt else ""))
    if raw["kind"] not in KINDS:
        raise ValueError(f"recipe {path}: kind must be 'lw' or 'sw', got {raw['kind']!r}")
    if not isinstance(raw[fmt], dict):
        raise ValueError(f"recipe key {fmt!r} must be a table")
    check_keys(raw["bands"], BAND_KEYS, "bands")
    for section, keys in (("weighting", WEIGHTING_KEYS), ("rayleigh", RAYLEIGH_KEYS)):
        if section in raw:
            check_keys(raw[section], keys, section)
    _check_entries(raw, "lines", LINE_KEYS, fmt, path)
    _check_entries(raw, "continua", CONTINUUM_KEYS, fmt, path)
    return fmt


def read(path: str) -> dict:
    with open(path, "rb") as f:
        return tomllib.load(f)


def load(path: str):
    """Parse a recipe: a SOCRATES ``Recipe`` or a CORK ``CorkRecipe``."""
    raw = read(path)
    fmt = check_shared(raw, path)
    if fmt == "socrates":
        from .socrates.recipe import Recipe
        return Recipe.from_dict(raw, path)
    from .cork.recipe import CorkRecipe
    return CorkRecipe.from_dict(raw, path)
