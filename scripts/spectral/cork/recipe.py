"""CORK recipes: what goes into one CORK correlated-k table (``.nc``).

One recipe builds one table (LW or SW). Recipes use the unified format of
``scripts/spectral/recipe.py`` with ``format = "cork"``::

    format = "cork"
    kind = "lw"                     # or "sw"
    name = "mars_lw"                # output: <out>/<name>.nc
    description = "..."
    notes = ["..."]

    [bands]
    edges_cm1 = [10.0, 500.0, 800.0, 1800.0, 3250.0]   # N + 1 edges (or contiguous pairs)

    [weighting]                     # sw: required; lw: optional, kind = "planck"
    kind = "stellar"
    file = "../../../../climt/_data/cork/stellar_spectra/sun.npz"

    [continua.N2-N2]                # collision-induced absorption, added to kappa
    source = "hitran_cia"
    file = "../../../../climt/_data/cork/cia/N2-N2_2021.cia"
    [continua.N2-N2.cork]
    vmr = [0.95, 0.95]              # VMRs of the two colliders

    [cork]
    ngpt = 8                        # g-points per band
    dnu_cm1 = 0.1                   # line-by-line resolution
    line_shape = "pseudovoigt"      # linepyline: "lorentz" | "voigt" | "pseudovoigt"
    binning = false                 # linepyline's line-width binning
    background_gas = "N2"           # "air" | "N2" | "none"
    composition = {CO2 = 0.9532}    # absorbers at fixed VMR
    T_grid_K = {linspace = [100.0, 320.0, 10]}
    p_grid_Pa = {logspace = [-2.0, 3.5, 15]}
    h2o_vmr_grid = {logspace = [-7.0, -3.0, 9]}   # runtime H2O axis (optional)
    co2_vmr_grid = {logspace = [-5.0, -2.0, 10]}  # runtime CO2 axis (optional, needs H2O)
    include_mtckd_continuum = true
    decouple_continuum = false      # H2O MT_CKD stored band-grey, apart from the lines
    toa_irradiance_W_m2 = 1361.0    # sw only
    mean_molar_mass_g = 43.34       # sw only (Rayleigh)
    rayleigh_refractivity = 4.50e-4 # sw only (Rayleigh)
    source_attr = "linepyline:mars" # netCDF ``source`` (default "spectral:<recipe stem>")
    kappa_range_cm1 = [500.0, 50000.0]  # sample kappa over this range (default: the bands)
    kappa_dtype = "float32"         # hold kappa as float32 before the k-fit (default float64)
    kappa_split_cm1 = 14000.0       # sample kappa in two pieces, split here

A grid is a list of values, or ``{linspace = [a, b, n]}``,
``{logspace = [a, b, n]}`` (``np.logspace``) or ``{log10 = [x, ...]}``
(``10.0 ** x``); each gives exactly the array numpy gives.

Stage 1 of the unified builder (docs/superpowers/plans/2026-12-14-unified-
spectral-builder.md) still samples kappa with linepyline, so ``[lines]`` is not
used by CORK recipes yet and is refused; ``line_shape`` and ``binning`` are
linepyline's options.

Relative paths resolve against the recipe's directory (``socrates:`` and
``ref:`` prefixes as in SOCRATES recipes).
"""
from __future__ import annotations

import copy
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..recipe import check_keys, check_shared, read
from ..socrates.recipe import resolve_path

CORK_KEYS = frozenset({
    "ngpt", "dnu_cm1", "line_shape", "binning", "background_gas", "composition",
    "T_grid_K", "p_grid_Pa", "h2o_vmr_grid", "co2_vmr_grid", "include_mtckd_continuum",
    "decouple_continuum", "toa_irradiance_W_m2", "mean_molar_mass_g",
    "rayleigh_refractivity", "source_attr", "kappa_range_cm1", "kappa_dtype",
    "kappa_split_cm1",
})
REQUIRED = ("ngpt", "dnu_cm1", "line_shape", "binning", "background_gas", "composition",
            "T_grid_K", "p_grid_Pa")
SW_ONLY = ("toa_irradiance_W_m2", "mean_molar_mass_g", "rayleigh_refractivity")
CIA_KEYS = frozenset({"vmr"})
LINE_SHAPES = ("lorentz", "voigt", "pseudovoigt")
BACKGROUNDS = {"air": "air", "N2": "N2", "none": None}
KAPPA_DTYPES = ("float64", "float32")
GRID_FORMS = ("linspace", "logspace", "log10")


def _grid(v, where: str) -> np.ndarray:
    """A 1-D grid: a list, or {linspace|logspace = [a, b, n]} or {log10 = [...]}."""
    if isinstance(v, dict):
        if len(v) != 1 or next(iter(v)) not in GRID_FORMS:
            raise ValueError(f"{where}: a grid is a list or one of "
                             f"{{{' | '.join(GRID_FORMS)} = [...]}}, got {v!r}")
        form, args = next(iter(v.items()))
        if form == "log10":
            out = 10.0 ** np.asarray(args, dtype=float)
        else:
            if not isinstance(args, list) or len(args) != 3:
                raise ValueError(f"{where}.{form} must be [start, stop, n]")
            a, b, n = args
            if int(n) != n or n < 1:
                raise ValueError(f"{where}.{form}: n must be a positive integer")
            fn = np.linspace if form == "linspace" else np.logspace
            out = fn(float(a), float(b), int(n))
    else:
        out = np.asarray(v, dtype=float)
    if out.ndim != 1 or out.size == 0 or not np.all(np.isfinite(out)):
        raise ValueError(f"{where}: must be a non-empty list of finite numbers")
    if out.size > 1 and np.any(np.diff(out) <= 0):
        raise ValueError(f"{where}: must be strictly ascending")
    return out


@dataclass
class CiaPair:
    name: str                       # "<GAS1>-<GAS2>"
    pair: tuple[str, str]
    file: str
    vmr: tuple[float, float]


@dataclass
class CorkRecipe:
    name: str
    kind: str                       # "lw" | "sw"
    path: str
    raw: dict
    band_edges: np.ndarray          # (nband + 1,) cm-1
    ngpt: int
    dnu_cm1: float
    line_shape: str
    binning: bool
    background_gas: str | None
    composition: dict[str, float]
    T_grid: np.ndarray              # K
    p_grid: np.ndarray              # Pa
    h2o_vmr_grid: np.ndarray | None
    co2_vmr_grid: np.ndarray | None
    include_mtckd_continuum: bool
    decouple_continuum: bool
    cia: list[CiaPair]
    stellar_file: str | None
    toa_irradiance_W_m2: float | None
    mean_molar_mass_g: float | None
    rayleigh_refractivity: float | None
    source_attr: str
    kappa_range_cm1: tuple[float, float] | None
    kappa_dtype: str
    kappa_split_cm1: float | None
    notes: list[str] = field(default_factory=list)
    description: str = ""

    @property
    def stem(self) -> str:
        return Path(self.path).stem

    @property
    def n_band(self) -> int:
        return len(self.band_edges) - 1

    def scenario(self) -> dict:
        """The recipe as an entry of the old driver's ``SCENARIOS`` registry
        (``scripts/generate_cork_tables_linepyline.py``), for scripts written
        against it. Band edges are under ``"<kind>_band_edges"``."""
        cfg = dict(
            background_gas=self.background_gas, absorbers=dict(self.composition),
            h2o_vmr_grid=self.h2o_vmr_grid, T_grid=self.T_grid, p_grid=self.p_grid,
            toa_irradiance_W_m2=self.toa_irradiance_W_m2,
            mean_molar_mass_g=self.mean_molar_mass_g,
            rayleigh_refractivity=self.rayleigh_refractivity,
            cia_files=[dict(path=c.file, pair=c.pair, vmr_a=c.vmr[0], vmr_b=c.vmr[1])
                       for c in self.cia],
        )
        if self.co2_vmr_grid is not None:
            cfg["co2_vmr_grid"] = self.co2_vmr_grid
        cfg[f"{self.kind}_band_edges"] = self.band_edges
        return cfg

    @classmethod
    def load(cls, path: str) -> "CorkRecipe":
        return cls.from_dict(read(path), path)

    @classmethod
    def from_dict(cls, raw: dict, path: str) -> "CorkRecipe":
        raw = copy.deepcopy(raw)
        base = os.path.dirname(os.path.abspath(path))
        fmt = check_shared(raw, path)
        if fmt != "cork":
            raise ValueError(f'recipe {path}: format = "{fmt}"; CorkRecipe reads '
                             'format = "cork" recipes (scripts.spectral.recipe.load '
                             "dispatches on format)")
        kind = raw["kind"]
        c = raw["cork"]
        check_keys(c, CORK_KEYS, "cork")
        for k in REQUIRED:
            if k not in c:
                raise ValueError(f"recipe {path}: missing required key 'cork.{k}'")
        for k in SW_ONLY:
            if kind == "sw" and k not in c:
                raise ValueError(f"recipe {path}: a sw recipe needs 'cork.{k}'")
            if kind == "lw" and k in c:
                raise ValueError(f"cork.{k} is only used by sw recipes")

        # ---- sections CORK does not read in stage 1
        for name in raw.get("lines", {}):
            raise ValueError(
                f"recipe {path}: [lines.{name}]: CORK recipes take their absorbers from "
                "[cork] composition, h2o_vmr_grid and co2_vmr_grid, with linepyline's "
                "line data, until CORK moves to the shared line-by-line engine (plan "
                "Task 8)")
        if "rayleigh" in raw:
            raise ValueError("[rayleigh]: CORK takes Rayleigh scattering from "
                             "cork.mean_molar_mass_g and cork.rayleigh_refractivity")

        # ---- bands
        b = raw["bands"]
        extra = sorted(set(b) - {"edges_cm1"})
        if extra:
            raise ValueError(f"recipe {path}: {', '.join('bands.' + k for k in extra)}: "
                             "CORK recipes give bands.edges_cm1 only (no from_reference "
                             "or exclude)")
        if "edges_cm1" not in b:
            raise ValueError(f"recipe {path}: missing required key 'bands.edges_cm1'")
        e = np.asarray(b["edges_cm1"], dtype=float)
        if e.ndim == 2 and e.shape[1] == 2 and e.shape[0] >= 1:
            if np.any(e[1:, 0] != e[:-1, 1]):
                raise ValueError("bands.edges_cm1: CORK bands must be contiguous")
            e = np.concatenate([e[:, 0], e[-1:, 1]])
        if e.ndim != 1 or e.size < 2 or np.any(np.diff(e) <= 0) or np.any(e <= 0):
            raise ValueError("bands.edges_cm1 must be N + 1 strictly ascending positive "
                             "edges")

        # ---- weighting
        stellar_file = None
        w = raw.get("weighting")
        if w is not None:
            extra = sorted(set(w) - {"kind", "file"})
            if extra:
                raise ValueError(f"recipe {path}: {', '.join('weighting.' + k for k in extra)}: "
                                 "CORK recipes take only weighting.kind and weighting.file")
            wk = w.get("kind", "planck" if kind == "lw" else "stellar")
            if (kind, wk) not in (("lw", "planck"), ("sw", "stellar")):
                raise ValueError(f"weighting.kind = {wk!r} does not fit kind = {kind!r} "
                                 "(lw: planck, sw: stellar)")
            if wk == "stellar":
                if "file" not in w:
                    raise ValueError("weighting.kind = 'stellar' needs weighting.file "
                                     "(a .npz with wavenumber and irradiance)")
                stellar_file = resolve_path(w["file"], base)
            elif "file" in w:
                raise ValueError("weighting.file is for stellar weighting (sw)")
        if kind == "sw" and stellar_file is None:
            raise ValueError("a sw recipe needs [weighting] kind = 'stellar' and file")

        # ---- continua: CIA only
        cia = []
        for cname, sec in raw.get("continua", {}).items():
            where = f"continua.{cname}"
            parts = cname.split("-")
            if len(parts) != 2:
                raise ValueError(f"{where}: name must be '<GAS1>-<GAS2>'")
            if sec.get("source") != "hitran_cia" or "file" not in sec:
                raise ValueError(f"{where}: CORK recipes take only source = 'hitran_cia' "
                                 "with a file (H2O MT_CKD is cork.include_mtckd_continuum)")
            if "bands" in sec:
                raise ValueError(f"{where}.bands: CORK adds CIA at every wavenumber")
            sub = sec.get("cork", {})
            check_keys(sub, CIA_KEYS, f"{where}.cork")
            vmr = sub.get("vmr")
            if not isinstance(vmr, list) or len(vmr) != 2:
                raise ValueError(f"{where}.cork.vmr: give the two colliders' VMRs, "
                                 "[vmr_a, vmr_b]")
            cia.append(CiaPair(name=cname, pair=(parts[0], parts[1]),
                               file=resolve_path(sec["file"], base),
                               vmr=(float(vmr[0]), float(vmr[1]))))

        # ---- [cork]
        ngpt = c["ngpt"]
        if not isinstance(ngpt, int) or isinstance(ngpt, bool) or ngpt < 1:
            raise ValueError(f"cork.ngpt must be a positive integer, got {ngpt!r}")
        dnu = float(c["dnu_cm1"])
        if not dnu > 0:
            raise ValueError("cork.dnu_cm1 must be > 0")
        if c["line_shape"] not in LINE_SHAPES:
            raise ValueError(f"cork.line_shape: {c['line_shape']!r} not in {list(LINE_SHAPES)}")
        for k in ("binning", "include_mtckd_continuum", "decouple_continuum"):
            if k in c and not isinstance(c[k], bool):
                raise ValueError(f"cork.{k} must be true or false")
        if c["background_gas"] not in BACKGROUNDS:
            raise ValueError(f"cork.background_gas: {c['background_gas']!r} not in "
                             f"{list(BACKGROUNDS)}")
        background = BACKGROUNDS[c["background_gas"]]
        comp = c["composition"]
        if not isinstance(comp, dict):
            raise ValueError("cork.composition must be a table {GAS = vmr}")
        composition = {}
        for g, v in comp.items():
            if isinstance(v, bool) or not isinstance(v, (int, float)) or not 0 <= v <= 1:
                raise ValueError(f"cork.composition.{g}: a VMR in [0, 1], got {v!r}")
            composition[str(g)] = float(v)
        if sum(composition.values()) > 1.0:
            raise ValueError("cork.composition: VMRs sum to more than 1")
        T_grid = _grid(c["T_grid_K"], "cork.T_grid_K")
        p_grid = _grid(c["p_grid_Pa"], "cork.p_grid_Pa")
        h2o = _grid(c["h2o_vmr_grid"], "cork.h2o_vmr_grid") if "h2o_vmr_grid" in c else None
        co2 = _grid(c["co2_vmr_grid"], "cork.co2_vmr_grid") if "co2_vmr_grid" in c else None
        if co2 is not None and h2o is None:
            raise ValueError("cork.co2_vmr_grid needs cork.h2o_vmr_grid (the CO2 axis "
                             "follows the H2O axis)")
        mtckd = bool(c.get("include_mtckd_continuum", True))
        decouple = bool(c.get("decouple_continuum", False))
        if decouple and (h2o is None or not mtckd):
            raise ValueError("cork.decouple_continuum needs cork.h2o_vmr_grid and "
                             "include_mtckd_continuum = true")

        rng = None
        if "kappa_range_cm1" in c:
            rng = tuple(float(x) for x in c["kappa_range_cm1"])
            if len(rng) != 2 or not rng[0] < rng[1]:
                raise ValueError("cork.kappa_range_cm1 must be [lo, hi], lo < hi")
            if rng[0] > e[0] or rng[1] < e[-1]:
                raise ValueError(f"cork.kappa_range_cm1 {list(rng)} must contain the "
                                 f"bands {e[0]:g}-{e[-1]:g} cm-1")
        dtype = c.get("kappa_dtype", "float64")
        if dtype not in KAPPA_DTYPES:
            raise ValueError(f"cork.kappa_dtype: {dtype!r} not in {list(KAPPA_DTYPES)}")
        split = c.get("kappa_split_cm1")
        if split is not None:
            split = float(split)
            lo, hi = rng if rng is not None else (e[0], e[-1])
            if not lo < split < hi:
                raise ValueError(f"cork.kappa_split_cm1 must lie inside {lo:g}-{hi:g}")
        if decouple and (rng is not None or split is not None or dtype != "float64"):
            raise ValueError("cork.decouple_continuum does not take kappa_range_cm1, "
                             "kappa_split_cm1 or kappa_dtype")

        sw = {k: (float(c[k]) if k in c else None) for k in SW_ONLY}
        stem = Path(path).stem
        notes = raw.get("notes", [])
        if isinstance(notes, str):
            notes = [notes]
        return cls(
            name=str(raw["name"]), kind=kind, path=os.path.abspath(path), raw=raw,
            band_edges=e, ngpt=ngpt, dnu_cm1=dnu, line_shape=c["line_shape"],
            binning=bool(c["binning"]), background_gas=background, composition=composition,
            T_grid=T_grid, p_grid=p_grid, h2o_vmr_grid=h2o, co2_vmr_grid=co2,
            include_mtckd_continuum=mtckd, decouple_continuum=decouple, cia=cia,
            stellar_file=stellar_file, toa_irradiance_W_m2=sw["toa_irradiance_W_m2"],
            mean_molar_mass_g=sw["mean_molar_mass_g"],
            rayleigh_refractivity=sw["rayleigh_refractivity"],
            source_attr=str(c.get("source_attr", f"spectral:{stem}")),
            kappa_range_cm1=rng, kappa_dtype=dtype, kappa_split_cm1=split,
            notes=list(notes), description=str(raw.get("description", "")))
