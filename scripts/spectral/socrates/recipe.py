"""Build recipes (TOML): what goes into one SOCRATES spectral file.

One recipe builds one file (LW or SW). ``Recipe.load`` reads the TOML,
rejects any key it does not know (``ValueError`` naming the key), fills in
defaults, resolves paths and checks that the sections agree with one another.
The schema, with units in the key names, is documented in ``README.md``.

Paths: ``socrates:<rel>`` resolves against ``SOCRATES_DATA`` (default
``$SOCRATES_SRC/data``, ``SOCRATES_SRC`` defaulting to the local SOCRATES 25.11
tree); ``ref:<rel>`` against ``SOCRATES_REF_DIR`` (default
``debug_data/socrates_spectral/reference/spectral_files_THAI``); any other
relative path against the recipe's directory.

Gas indices (block 0 order, 1-based): line gases in recipe order, then
cross-section-only gases, then gases that only appear in a continuum, then
gases that only scatter (Rayleigh ``per_gas``).
"""
from __future__ import annotations

import copy
import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]

# SOCRATES gas type ids (gas_list_pcf.F90 ip_*) and molar weights in g mol-1
# (gas_list_pcf.F90 molar_weight), for the gases a recipe may name.
SOCRATES_GAS_ID = {
    "H2O": 1, "CO2": 2, "O3": 3, "N2O": 4, "CO": 5, "CH4": 6, "O2": 7, "NO": 8,
    "SO2": 9, "NO2": 10, "NH3": 11, "HNO3": 12, "N2": 13, "H2": 23, "HE": 24,
    "OCS": 25, "AR": 37,
}
MOLAR_WEIGHT = {
    "H2O": 18.0153, "CO2": 44.0100, "O3": 47.9982, "N2O": 44.0128, "CO": 28.0106,
    "CH4": 16.0430, "O2": 31.9988, "NO": 30.0061, "SO2": 64.0628, "NO2": 46.0055,
    "NH3": 17.0306, "HNO3": 63.0129, "N2": 28.0134, "H2": 2.01588, "HE": 4.002602,
    "OCS": 60.0751, "AR": 39.948,
}

# Defaults from the reference scripts (global constraints).
DEFAULT_RESOLUTION = {"thermal": 0.001, "solar": 0.005}   # cm-1
DEFAULT_TOLERANCE = {"thermal": 1.0e-3, "solar": 5.0e-4}

LINE_PROFILES = {"voigt": None, "co2_perrin_hartmann_1989": "co2_perrin_hartmann_1989"}
FOREIGN_CONTINUA = (None, "mt_ckd", "mt_ckd_closure")
CONTINUUM_SOURCES = ("mt_ckd_self", "hitran_cia")

_TOP_KEYS = {"name", "source", "description", "notes", "bands", "grid", "weighting",
             "lines", "continua", "xsc", "rayleigh", "clouds", "planck_table"}
_BAND_KEYS = {"edges_cm1", "from_reference", "exclude", "gas_order"}
_GRID_KEYS = {"pt_file", "pressures_pa", "temperatures_k", "continuum_pt_file",
              "continuum_temperatures_k"}
_WEIGHT_KEYS = {"kind", "file", "enhance"}
_LINE_KEYS = {"max_path_kg_m2", "cutoff_cm1", "resolution_cm1", "tolerance",
              "self_broadening_fractions", "line_profile", "subtract_cutoff_value",
              "foreign_continuum", "continuum_bands", "source", "source_by_band",
              "bands"}
_CONT_KEYS = {"source", "file", "max_path_kg2_m5", "resolution_cm1", "tolerance",
              "use_line_weights_of", "overlap", "closure", "bands"}
_XSC_KEYS = {"file", "max_path_kg_m2", "resolution_cm1", "tolerance", "bands"}
_RAYLEIGH_KEYS = {"mode", "gases"}
_CLOUD_KEYS = {"copy_from"}
_PLANCK_KEYS = {"t_min", "t_max", "n"}


def _check_keys(table, allowed, where):
    if not isinstance(table, dict):
        raise ValueError(f"recipe key {where!r} must be a table")
    for k in table:
        if k not in allowed:
            name = f"{where}.{k}" if where else k
            raise ValueError(f"unknown recipe key {name!r} (allowed: {sorted(allowed)})")


def _gas(name, where):
    g = str(name).upper()
    if g not in SOCRATES_GAS_ID:
        raise ValueError(f"{where}: unknown gas {name!r} (known: {sorted(SOCRATES_GAS_ID)})")
    return g


def resolve_path(path: str, base_dir: str | None = None) -> str:
    """Resolve ``socrates:``/``ref:`` prefixes and paths relative to ``base_dir``."""
    if path.startswith("socrates:"):
        src = os.environ.get("SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511")
        root = os.environ.get("SOCRATES_DATA", os.path.join(src, "data"))
        return os.path.join(root, path[len("socrates:"):])
    if path.startswith("ref:"):
        root = os.environ.get(
            "SOCRATES_REF_DIR",
            str(REPO / "debug_data/socrates_spectral/reference/spectral_files_THAI"))
        return os.path.join(root, path[len("ref:"):])
    if not os.path.isabs(path) and base_dir is not None:
        return os.path.join(base_dir, path)
    return path


def read_pt_file(path: str):
    """A SOCRATES ``*PTVAL`` file: one row per pressure, ``p T_1 ... T_n``
    (Pa, K; ``D`` exponents allowed). Returns ``(p[n_p], t[n_p, n_t])``."""
    rows, inside = [], False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("*PTVAL"):
                inside = True
                continue
            if s.startswith("*END"):
                break
            if inside and s:
                rows.append([float(x.replace("D", "E").replace("d", "e")) for x in s.split()])
    if not rows:
        raise ValueError(f"{path}: no *PTVAL rows")
    n_t = {len(r) - 1 for r in rows}
    if len(n_t) != 1:
        raise ValueError(f"{path}: every pressure needs the same number of temperatures")
    a = np.array(rows)
    return a[:, 0].copy(), a[:, 1:].copy()


@dataclass
class LineGas:
    name: str
    max_path: float                 # kg m-2
    cutoff: float                   # cm-1
    resolution: float               # cm-1
    tolerance: float
    gas_fractions: list[float] | None   # self-broadening fractions, None = not self-broadened
    chi_factor: str | None          # sub-Lorentzian line-shape factor
    line_profile: str
    subtract_cutoff: bool           # as written in the recipe (build applies it to H2O only)
    foreign_continuum: str | None
    source: str                     # "linepyline" or a HITRAN .par path
    bands: list[int]
    # Bands where subtract_cutoff and foreign_continuum apply (None: all).
    continuum_bands: list[int] | None = None
    # Per-band line source overriding ``source`` (band -> "linepyline" or a
    # .par path), e.g. a HITRAN file with every isotopologue for one band.
    source_by_band: dict[int, str] = field(default_factory=dict)

    def source_for(self, band: int) -> str:
        """Line source used in ``band``."""
        return self.source_by_band.get(band, self.source)

    def options(self, band: int) -> tuple[bool, str | None]:
        """(subtract_cutoff, foreign_continuum) as the recipe asks for them in
        ``band``: both off outside ``continuum_bands``. The build applies the
        cut-off subtraction to H2O only."""
        if self.continuum_bands is not None and band not in self.continuum_bands:
            return False, None
        return self.subtract_cutoff, self.foreign_continuum


@dataclass
class XscGas:
    name: str
    file: str
    max_path: float | None
    resolution: float | None
    tolerance: float | None
    bands: list[int]


@dataclass
class Continuum:
    name: str                       # "<GAS1>-<GAS2>"
    gases: tuple[str, str]
    source: str
    file: str | None
    max_path: float                 # kg2 m-5
    resolution: float               # cm-1
    tolerance: float
    use_line_weights_of: str | None
    overlap: int                    # i_cont_overlap_band
    closure: bool
    bands: list[int]


@dataclass
class Recipe:
    name: str
    source: str                     # "thermal" | "solar"
    path: str
    raw: dict
    bands_m: np.ndarray             # [n_band, 2] (long, short) in m, as SpectralFile
    exclusions: list[list[int]]     # 1-based band indices excluded from each band
    lookup_p: np.ndarray            # [n_p] Pa, ascending
    lookup_t: np.ndarray            # [n_p, n_t] K
    cont_t: np.ndarray | None       # [n_t] K
    weighting: str                  # "planck" | "stellar"
    stellar_file: str | None
    enhance: bool
    lines: dict[str, LineGas]
    xsc: dict[str, XscGas]
    continua: dict[str, Continuum]
    gases: list[str]                # block 0 order
    gas_order: dict[int, list[str]]  # band -> block 4 order (every band)
    rayleigh_mode: str | None
    rayleigh_gases: list[str]
    clouds_from: str | None
    planck: dict | None
    notes: list[str] = field(default_factory=list)
    description: str = ""

    @property
    def n_band(self) -> int:
        return int(self.bands_m.shape[0])

    @property
    def stem(self) -> str:
        return Path(self.path).stem

    def gas_index(self, gas: str) -> int:
        """1-based index of ``gas`` in block 0."""
        return self.gases.index(_gas(gas, "gas_index")) + 1

    def band_gases(self, band: int) -> list[str]:
        """Gases with k-terms in ``band`` (1-based), in block 4 order."""
        return list(self.gas_order[band])

    def band_continua(self, band: int) -> list[str]:
        return [c for c, v in self.continua.items() if band in v.bands]

    def gas_fractions(self) -> np.ndarray | None:
        fr = [tuple(g.gas_fractions) for g in self.lines.values() if g.gas_fractions]
        return None if not fr else np.array(fr[0])

    @classmethod
    def load(cls, path: str) -> "Recipe":
        with open(path, "rb") as f:
            raw = tomllib.load(f)
        return cls.from_dict(raw, path)

    @classmethod
    def from_dict(cls, raw: dict, path: str) -> "Recipe":
        raw = copy.deepcopy(raw)
        base = os.path.dirname(os.path.abspath(path))
        _check_keys(raw, _TOP_KEYS, "")
        for k in ("name", "source", "bands", "grid", "weighting"):
            if k not in raw:
                raise ValueError(f"recipe {path}: missing required key {k!r}")
        source = raw["source"]
        if source not in ("thermal", "solar"):
            raise ValueError(f"source must be 'thermal' or 'solar', got {source!r}")

        # ---- bands
        b = raw["bands"]
        _check_keys(b, _BAND_KEYS, "bands")
        if ("edges_cm1" in b) == ("from_reference" in b):
            raise ValueError("bands: give exactly one of edges_cm1 and from_reference")
        exclusions = None
        if "edges_cm1" in b:
            e = np.asarray(b["edges_cm1"], dtype=float)
            if e.ndim != 2 or e.shape[1] != 2 or np.any(e[:, 1] <= e[:, 0]) or np.any(e <= 0):
                raise ValueError("bands.edges_cm1 must be [[lo, hi], ...] with 0 < lo < hi")
            bands_m = np.stack([1.0 / (100.0 * e[:, 0]), 1.0 / (100.0 * e[:, 1])], axis=1)
        else:
            from .specfile import read_spectral_file
            ref = read_spectral_file(resolve_path(b["from_reference"], base))
            bands_m = np.asarray(ref.bands_m, dtype=float)
            exclusions = [list(x) for x in ref.exclusions] if ref.exclusions else None
        n_band = bands_m.shape[0]
        all_bands = list(range(1, n_band + 1))

        def band_list(v, where):
            if v is None:
                return list(all_bands)
            out = sorted({int(x) for x in v})
            if any(x < 1 or x > n_band for x in out):
                raise ValueError(f"{where}: band indices must lie in 1..{n_band}")
            return out

        if "exclude" in b:
            exclusions = [[] for _ in all_bands]
            for k, v in b["exclude"].items():
                i = int(k)
                if not 1 <= i <= n_band:
                    raise ValueError(f"bands.exclude: band {k} out of range")
                exclusions[i - 1] = band_list(v, f"bands.exclude.{k}")
        if exclusions is not None and not any(exclusions):
            exclusions = []
        exclusions = exclusions or []

        # ---- grid
        g = raw["grid"]
        _check_keys(g, _GRID_KEYS, "grid")
        if "pt_file" in g:
            if "pressures_pa" in g or "temperatures_k" in g:
                raise ValueError("grid: give pt_file or pressures_pa/temperatures_k, not both")
            lookup_p, lookup_t = read_pt_file(resolve_path(g["pt_file"], base))
        elif "pressures_pa" in g and "temperatures_k" in g:
            lookup_p = np.asarray(g["pressures_pa"], dtype=float)
            t = np.asarray(g["temperatures_k"], dtype=float)
            lookup_t = np.tile(t, (lookup_p.size, 1)) if t.ndim == 1 else t
        else:
            raise ValueError("grid: needs pt_file, or pressures_pa and temperatures_k")
        if lookup_t.shape[0] != lookup_p.size:
            raise ValueError("grid: temperatures_k needs one row per pressure")
        if np.any(np.diff(lookup_p) <= 0.0):
            raise ValueError("grid: pressures must be strictly ascending (top to bottom)")
        cont_t = None
        if "continuum_pt_file" in g:
            cont_t = read_pt_file(resolve_path(g["continuum_pt_file"], base))[1]
            if cont_t.shape[0] != 1:
                raise ValueError("grid.continuum_pt_file: expected a single pressure row")
            cont_t = cont_t[0]
        elif "continuum_temperatures_k" in g:
            cont_t = np.asarray(g["continuum_temperatures_k"], dtype=float)

        # ---- weighting
        w = raw["weighting"]
        _check_keys(w, _WEIGHT_KEYS, "weighting")
        kind = w.get("kind", "planck" if source == "thermal" else "stellar")
        if kind not in ("planck", "stellar"):
            raise ValueError(f"weighting.kind must be 'planck' or 'stellar', got {kind!r}")
        stellar_file = resolve_path(w["file"], base) if "file" in w else None
        if kind == "stellar" and stellar_file is None:
            raise ValueError("weighting.kind = 'stellar' needs weighting.file")
        if source == "solar" and stellar_file is None:
            raise ValueError("a solar recipe needs weighting.file (stellar spectrum)")
        enhance = bool(w.get("enhance", True))

        res0, tol0 = DEFAULT_RESOLUTION[source], DEFAULT_TOLERANCE[source]

        # ---- lines
        lines = {}
        for gname, sec in raw.get("lines", {}).items():
            where = f"lines.{gname}"
            _check_keys(sec, _LINE_KEYS, where)
            gas = _gas(gname, where)
            for req in ("max_path_kg_m2", "cutoff_cm1"):
                if req not in sec:
                    raise ValueError(f"{where}: missing {req!r}")
            prof = sec.get("line_profile", "voigt")
            if prof not in LINE_PROFILES:
                raise ValueError(f"{where}.line_profile: {prof!r} not in {list(LINE_PROFILES)}")
            frn = sec.get("foreign_continuum")
            if frn not in FOREIGN_CONTINUA:
                raise ValueError(f"{where}.foreign_continuum: {frn!r} not in "
                                 f"{[x for x in FOREIGN_CONTINUA if x]}")
            if frn is not None and gas != "H2O":
                raise ValueError(f"{where}.foreign_continuum: only H2O has one")
            fr = sec.get("self_broadening_fractions")
            src = sec.get("source", "linepyline")
            gas_bands = band_list(sec.get("bands"), f"{where}.bands")
            cont_bands = band_list(sec.get("continuum_bands", gas_bands),
                                   f"{where}.continuum_bands")
            if not set(cont_bands) <= set(gas_bands):
                raise ValueError(f"{where}.continuum_bands must be a subset of the "
                                 f"gas's bands {gas_bands}")
            by_band = {}
            for k, v in sec.get("source_by_band", {}).items():
                if int(k) not in gas_bands:
                    raise ValueError(f"{where}.source_by_band: band {k} is not one of the "
                                     f"gas's bands {gas_bands}")
                by_band[int(k)] = v if v == "linepyline" else resolve_path(v, base)
            lines[gas] = LineGas(
                name=gas, max_path=float(sec["max_path_kg_m2"]),
                cutoff=float(sec["cutoff_cm1"]),
                resolution=float(sec.get("resolution_cm1", res0)),
                tolerance=float(sec.get("tolerance", tol0)),
                gas_fractions=None if fr is None else [float(x) for x in fr],
                chi_factor=LINE_PROFILES[prof], line_profile=prof,
                subtract_cutoff=bool(sec.get("subtract_cutoff_value", False)),
                foreign_continuum=frn,
                source=src if src == "linepyline" else resolve_path(src, base),
                bands=gas_bands, continuum_bands=cont_bands, source_by_band=by_band)
        fracs = {tuple(x.gas_fractions) for x in lines.values() if x.gas_fractions}
        if len(fracs) > 1:
            raise ValueError("every self-broadened gas must use the same "
                             "self_broadening_fractions (the file holds one list)")

        # ---- cross-sections
        xsc = {}
        for gname, sec in raw.get("xsc", {}).items():
            where = f"xsc.{gname}"
            _check_keys(sec, _XSC_KEYS, where)
            gas = _gas(gname, where)
            if "file" not in sec:
                raise ValueError(f"{where}: missing 'file'")
            fit_keys = [k for k in ("max_path_kg_m2", "resolution_cm1", "tolerance") if k in sec]
            if gas in lines and fit_keys:
                raise ValueError(f"{where}: {fit_keys} come from lines.{gas} when the gas "
                                 "also has lines")
            if gas not in lines and "max_path_kg_m2" not in sec:
                raise ValueError(f"{where}: missing 'max_path_kg_m2'")
            xsc[gas] = XscGas(
                name=gas, file=resolve_path(sec["file"], base),
                max_path=float(sec["max_path_kg_m2"]) if "max_path_kg_m2" in sec else None,
                resolution=float(sec.get("resolution_cm1", res0)) if gas not in lines else None,
                tolerance=float(sec.get("tolerance", tol0)) if gas not in lines else None,
                bands=band_list(sec.get("bands"), f"{where}.bands"))

        # ---- gas list (block 0 order)
        gases = list(lines) + [x for x in xsc if x not in lines]

        def add_gas(x):
            if x not in gases:
                gases.append(x)

        # ---- continua
        continua = {}
        for cname, sec in raw.get("continua", {}).items():
            where = f"continua.{cname}"
            _check_keys(sec, _CONT_KEYS, where)
            parts = cname.split("-")
            if len(parts) != 2:
                raise ValueError(f"{where}: name must be '<GAS1>-<GAS2>'")
            g1, g2 = _gas(parts[0], where), _gas(parts[1], where)
            csrc = sec.get("source")
            if csrc not in CONTINUUM_SOURCES:
                raise ValueError(f"{where}.source: {csrc!r} not in {list(CONTINUUM_SOURCES)}")
            if csrc == "hitran_cia" and "file" not in sec:
                raise ValueError(f"{where}: hitran_cia needs 'file'")
            if csrc == "mt_ckd_self" and (g1, g2) != ("H2O", "H2O"):
                raise ValueError(f"{where}: mt_ckd_self is the H2O-H2O continuum")
            if "max_path_kg2_m5" not in sec:
                raise ValueError(f"{where}: missing 'max_path_kg2_m5'")
            ref = sec.get("use_line_weights_of")
            res = sec.get("resolution_cm1")
            if ref is not None:
                ref = _gas(ref, f"{where}.use_line_weights_of")
                if ref not in lines:
                    raise ValueError(f"{where}.use_line_weights_of: no [lines.{ref}]")
                if res is not None and float(res) != lines[ref].resolution:
                    raise ValueError(f"{where}.resolution_cm1 must equal "
                                     f"lines.{ref}.resolution_cm1 to reuse its weights")
                res = lines[ref].resolution
            add_gas(g1)
            add_gas(g2)
            continua[f"{g1}-{g2}"] = Continuum(
                name=f"{g1}-{g2}", gases=(g1, g2), source=csrc,
                file=resolve_path(sec["file"], base) if "file" in sec else None,
                max_path=float(sec["max_path_kg2_m5"]),
                resolution=float(res0 if res is None else res),
                tolerance=float(sec.get("tolerance", tol0)),
                use_line_weights_of=ref, overlap=-1,
                closure=bool(sec.get("closure", False)),
                bands=band_list(sec.get("bands"), f"{where}.bands"))
            if "overlap" in sec:
                continua[f"{g1}-{g2}"].overlap = int(sec["overlap"])
        if continua and cont_t is None:
            raise ValueError("continua need grid.continuum_pt_file or "
                             "grid.continuum_temperatures_k")

        # ---- Rayleigh
        ray_mode, ray_gases = None, []
        if "rayleigh" in raw:
            r = raw["rayleigh"]
            _check_keys(r, _RAYLEIGH_KEYS, "rayleigh")
            ray_mode = r.get("mode", "air")
            if ray_mode not in ("air", "per_gas"):
                raise ValueError(f"rayleigh.mode must be 'air' or 'per_gas', got {ray_mode!r}")
            if source != "solar":
                raise ValueError("rayleigh is only for solar recipes")
            if ray_mode == "per_gas":
                if not r.get("gases"):
                    raise ValueError("rayleigh.mode = 'per_gas' needs rayleigh.gases")
                ray_gases = [_gas(x, "rayleigh.gases") for x in r["gases"]]
                for x in ray_gases:
                    add_gas(x)
            elif "gases" in r:
                raise ValueError("rayleigh.gases is only used with mode = 'per_gas'")

        for c in continua.values():
            if c.overlap < 0:
                c.overlap = (gases.index(c.use_line_weights_of) + 1
                             if c.use_line_weights_of else 0)
            if not 0 <= c.overlap <= len(gases):
                raise ValueError(f"continua.{c.name}.overlap: {c.overlap} is not a gas index")

        # ---- per-band gas order (block 4)
        active = {i: [x for x in gases
                      if (x in lines and i in lines[x].bands) or (x in xsc and i in xsc[x].bands)]
                  for i in all_bands}
        gas_order = dict(active)
        for k, v in b.get("gas_order", {}).items():
            i = int(k)
            if not 1 <= i <= n_band:
                raise ValueError(f"bands.gas_order: band {k} out of range")
            order = [_gas(x, f"bands.gas_order.{k}") for x in v]
            if sorted(order) != sorted(active[i]) or len(set(order)) != len(order):
                raise ValueError(f"bands.gas_order.{k}: {order} must list exactly the gases "
                                 f"with k-terms in band {i}: {active[i]}")
            gas_order[i] = order

        # ---- clouds, Planck table, notes
        clouds_from = None
        if "clouds" in raw:
            _check_keys(raw["clouds"], _CLOUD_KEYS, "clouds")
            if "copy_from" in raw["clouds"]:
                clouds_from = resolve_path(raw["clouds"]["copy_from"], base)
        planck = None
        if "planck_table" in raw:
            _check_keys(raw["planck_table"], _PLANCK_KEYS, "planck_table")
            if source != "thermal":
                raise ValueError("planck_table is only for thermal recipes")
        if source == "thermal":
            pt = raw.get("planck_table", {})
            planck = dict(t_min=float(pt.get("t_min", 1.0)), t_max=float(pt.get("t_max", 500.0)),
                          n=int(pt.get("n", 500)))
        notes = raw.get("notes", [])
        if isinstance(notes, str):
            notes = [notes]

        return cls(name=str(raw["name"]), source=source, path=os.path.abspath(path), raw=raw,
                   bands_m=bands_m, exclusions=exclusions, lookup_p=lookup_p,
                   lookup_t=lookup_t, cont_t=cont_t, weighting=kind,
                   stellar_file=stellar_file, enhance=enhance, lines=lines, xsc=xsc,
                   continua=continua, gases=gases, gas_order=gas_order,
                   rayleigh_mode=ray_mode, rayleigh_gases=ray_gases,
                   clouds_from=clouds_from, planck=planck, notes=list(notes),
                   description=str(raw.get("description", "")))
