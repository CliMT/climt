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

    [lines.CO2]                     # one table per absorber: composition, H2O, CO2 axes
    cutoff_cm1 = 100.0              # lines cut this far from their centre
    line_profile = "voigt"          # or "co2_perrin_hartmann_1989" (CO2 only)
    isotopologues = "all"           # default; or [1, 2, ...] (HITRAN local numbers)
    sha256 = "..."                  # optional: pin the fetched line file
    [lines.H2O]
    cutoff_cm1 = 25.0

    [continua.N2-N2]                # collision-induced absorption, added to kappa
    source = "hitran_cia"
    file = "../../../../climt/_data/cork/cia/N2-N2_2021.cia"
    [continua.N2-N2.cork]
    vmr = [0.95, 0.95]              # VMRs of the two colliders

    [cork]
    ngpt = 8                        # g-points per band
    dnu_cm1 = 0.1                   # line-by-line resolution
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
    source_attr = "spectral:mars_lw"  # netCDF ``source`` (default "spectral:<recipe stem>")
    kappa_range_cm1 = [500.0, 50000.0]  # sample kappa over this range (default: the bands)
    kappa_dtype = "float32"         # hold kappa as float32 before the k-fit (default float64)
    kappa_split_cm1 = 14000.0       # sample kappa in two pieces, split here
    k_interpolation = "log"         # runtime rule, written as the table's attribute:
                                    # "log" = ln k linear on every axis; "linear" or
                                    # absent (no attribute) = k linear in (T, ln p)
    g_split = [0.9, 2]              # optional: n_low GL nodes on [0, g_s], the rest
                                    # on [g_s, 1] (default: plain GL on [0, 1]);
                                    # or one such pair per band
    planck_T_grid_K = {linspace = [100.0, 400.0, 31]}  # lw only: the Planck fraction's
                                    # own T axis (default: T_grid_K); it is linear in T
                                    # at runtime, so it wants finer steps than ln-k does
    minor_gases = {O3 = [[980.0, 1250.0]], CH4 = [[1080.0, 1400.0]]}
                                    # gases stored apart from the main k (sw: needs
                                    # h2o_vmr_grid),
                                    # k(band, g, T, p) per kg of the gas in every band
                                    # inside each [lo, hi] (lo, hi band edges); their
                                    # amounts come from the state at runtime. Each needs
                                    # a [lines.GAS] table or a cross-section. lw
                                    # tables take O3, CH4, N2O; sw CO2, O3, O2, CH4.
                                    # An lw table with no VMR axis and composition = {}
                                    # has the main k of the background gas: its CIA, or zero.
    stellar_weighted_k = true       # sw only: g counts sunlight, not wavenumbers, so
                                    # each band's flux is spread evenly over g. Such
                                    # a table is sampled and fitted band by band.
    lines_to_cm1 = 25900.0          # with stellar_weighted_k: no lines or continuum
                                    # above this (only cross-sections)
    cross_sections = {O3 = "socrates:gases/O3_110nm-1100nm.xsc"}
                                    # with stellar_weighted_k: a minor gas's HITRAN-
                                    # format .xsc file, added to its lines, if any
    rayleigh = "air"                # sw only: dry air, averaged over the band with the
                                    # stellar spectrum as weight; replaces
                                    # mean_molar_mass_g and rayleigh_refractivity
    stellar_tails = "edge_bands"    # sw only: sunlight outside the bands goes into the
                                    # first and last; default "rescale": into all

A grid is a list of values, or ``{linspace = [a, b, n]}``,
``{logspace = [a, b, n]}`` (``np.logspace``) or ``{log10 = [x, ...]}``
(``10.0 ** x``); each gives exactly the array numpy gives.

Kappa comes from the shared line-by-line engine (``scripts.spectral.data.
kappa.kappa_grid``): lines fetched from HITRANonline (``source = "hitran"``,
the only source CORK takes), Voigt profile, cut at ``cutoff_cm1``. Every
absorber (each ``composition`` gas, H2O with ``h2o_vmr_grid``, CO2 with
``co2_vmr_grid``) has exactly one ``[lines.GAS]`` table. Each gas's lines are
self-broadened by its own VMR. When MT_CKD is added, each H2O line's value at
its cut-off is removed (``LineSettings.subtract_cutoff``), as MT_CKD counts
it as continuum; the build sets that from ``include_mtckd_continuum``.
SOCRATES-only line keys (``source_by_band``, ``self_broadening_fractions``,
``bands``, ``[lines.GAS.socrates]``) are refused.

A recipe with an ``[optimize]`` section (``scripts.spectral.optimize.settings``)
may also have ``[lines.GAS]`` tables for gases with no place in the table yet
(``CorkRecipe.unplaced_gases``); ``build`` refuses the recipe until they have one.

Relative paths resolve against the recipe's directory (``socrates:`` and
``ref:`` prefixes as in SOCRATES recipes).
"""
from __future__ import annotations

import copy
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..data.kappa import LineSettings
from ..data.lines import HITRAN_MOLECULE_ID
from ..recipe import check_keys, check_shared, read
from ..socrates.recipe import resolve_path

CORK_KEYS = frozenset({
    "ngpt", "dnu_cm1", "background_gas", "composition",
    "T_grid_K", "p_grid_Pa", "h2o_vmr_grid", "co2_vmr_grid", "include_mtckd_continuum",
    "decouple_continuum", "toa_irradiance_W_m2", "mean_molar_mass_g",
    "rayleigh_refractivity", "source_attr", "kappa_range_cm1", "kappa_dtype",
    "kappa_split_cm1", "k_interpolation", "planck_T_grid_K", "g_split", "minor_gases",
    "stellar_weighted_k", "lines_to_cm1", "cross_sections", "rayleigh", "stellar_tails",
})
# Minor gases the runtime takes (climt/_components/cork/optics/minor_gases.py).
MINOR_GASES = {"lw": ("O3", "CH4", "N2O"), "sw": ("CO2", "O3", "O2", "CH4")}
# How the runtime interpolates k (the table's ``k_interpolation`` attribute;
# climt/_components/cork/optics/correlated_k.py ``k_log_tp``).
K_INTERPOLATIONS = ("linear", "log")
REQUIRED = ("ngpt", "dnu_cm1", "background_gas", "composition", "T_grid_K", "p_grid_Pa")
SW_ONLY = ("toa_irradiance_W_m2", "mean_molar_mass_g", "rayleigh_refractivity")
SW_OPTIONS = ("stellar_weighted_k", "lines_to_cm1", "cross_sections", "rayleigh", "stellar_tails")
STELLAR_TAILS = ("rescale", "edge_bands")
CIA_KEYS = frozenset({"vmr"})
# [lines.GAS] keys CORK reads; the other shared line keys are SOCRATES's.
CORK_LINE_KEYS = frozenset({"source", "cutoff_cm1", "line_profile", "isotopologues", "sha256"})
LINE_PROFILES = {"voigt": None, "co2_perrin_hartmann_1989": "co2_perrin_hartmann_1989"}
# Keys of the stage-1 schema (linepyline's sampler options), refused with where they went.
_GONE = {
    "line_shape": "the line profile is [lines.GAS] line_profile",
    "binning": "the shared engine samples every line on the dnu_cm1 grid",
}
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
    lines: dict[str, LineSettings]  # one per absorber (see module docstring)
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
    k_interpolation: str | None = None
    planck_T_grid: np.ndarray | None = None    # K, lw only; None = T_grid
    g_split: tuple | list | None = None        # (g_s, n_low), or one per band; None = plain GL
    minor_gases: dict[str, list[int]] = field(default_factory=dict)   # gas -> band indices
    minor_lines: dict[str, LineSettings] = field(default_factory=dict)
    stellar_weighted_k: bool = False
    lines_to_cm1: float | None = None
    cross_sections: dict[str, str] = field(default_factory=dict)   # gas -> .xsc file
    rayleigh: str | None = None                # "air", or None: molar mass and refractivity
    stellar_tails: str = "rescale"
    notes: list[str] = field(default_factory=list)
    description: str = ""

    @property
    def stem(self) -> str:
        return Path(self.path).stem

    @property
    def n_band(self) -> int:
        return len(self.band_edges) - 1

    @property
    def unplaced_gases(self) -> tuple[str, ...]:
        """Gases with a [lines.GAS] table that are neither in ``composition``
        nor on an axis."""
        return tuple(g for g in self.lines if g not in _absorbers(
            self.composition, self.h2o_vmr_grid, self.co2_vmr_grid))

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
        for k, hint in _GONE.items():
            if k in c:
                raise ValueError(
                    f"recipe {path}: cork.{k} was an option of the old kappa sampler, which "
                    f"CORK no longer uses ({hint}). Kappa comes from the shared line-by-line "
                    "engine: give each absorber a [lines.GAS] table with cutoff_cm1 (and "
                    "line_profile).")
        check_keys(c, CORK_KEYS, "cork")
        for k in REQUIRED:
            if k not in c:
                raise ValueError(f"recipe {path}: missing required key 'cork.{k}'")
        air = "rayleigh" in c
        if air and c["rayleigh"] != "air":
            raise ValueError(f"cork.rayleigh: {c['rayleigh']!r}; the only value is 'air'")
        for k in SW_OPTIONS:
            if kind == "lw" and k in c:
                raise ValueError(f"cork.{k} is only used by sw recipes")
        for k in SW_ONLY:
            if air and k != "toa_irradiance_W_m2":
                if k in c:
                    raise ValueError(f"cork.{k}: cork.rayleigh = 'air' replaces it")
                continue
            if kind == "sw" and k not in c:
                raise ValueError(f"recipe {path}: a sw recipe needs 'cork.{k}'")
            if kind == "lw" and k in c:
                raise ValueError(f"cork.{k} is only used by sw recipes")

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
        for k in ("include_mtckd_continuum", "decouple_continuum"):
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
        for gas, grid in (("H2O", h2o), ("CO2", co2)):
            if grid is not None and gas in composition:
                raise ValueError(f"{gas} is in cork.composition and has a VMR axis "
                                 f"(cork.{gas.lower()}_vmr_grid); give it in one place")
        absorbers = _absorbers(composition, h2o, co2)
        minor = _minor_gases(c.get("minor_gases"), e, kind, h2o, background, absorbers, path)
        stellar_k, lines_to, xsc, tails = _stellar_options(c, e, minor, base)
        all_lines = _line_settings(raw.get("lines", {}), absorbers + list(minor), mtckd, path,
                                   optional=xsc, allow_others="optimize" in raw)
        lines = {g: s for g, s in all_lines.items() if g not in minor}
        minor_lines = {g: s for g, s in all_lines.items() if g in minor}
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
        if decouple and (rng is not None or split is not None):
            raise ValueError("cork.decouple_continuum does not take kappa_range_cm1 "
                             "or kappa_split_cm1")

        k_interp = c.get("k_interpolation")
        if k_interp is not None and k_interp not in K_INTERPOLATIONS:
            raise ValueError(f"cork.k_interpolation: {k_interp!r} not in {list(K_INTERPOLATIONS)}")

        planck_T = None
        if "planck_T_grid_K" in c:
            if kind != "lw":
                raise ValueError("cork.planck_T_grid_K is for lw recipes only")
            planck_T = _grid(c["planck_T_grid_K"], "cork.planck_T_grid_K")

        g_split = None
        if "g_split" in c:
            v = c["g_split"]
            per_band = isinstance(v, list) and all(isinstance(x, list) for x in v)
            if per_band and len(v) != e.size - 1:
                raise ValueError(f"cork.g_split: {len(v)} pairs for {e.size - 1} bands")
            pairs = [_g_split(x, ngpt) for x in (v if per_band else [v])]
            g_split = pairs if per_band else pairs[0]

        sw = {k: (float(c[k]) if k in c else None) for k in SW_ONLY}
        stem = Path(path).stem
        notes = raw.get("notes", [])
        if isinstance(notes, str):
            notes = [notes]
        return cls(
            name=str(raw["name"]), kind=kind, path=os.path.abspath(path), raw=raw,
            band_edges=e, ngpt=ngpt, dnu_cm1=dnu, lines=lines,
            background_gas=background, composition=composition,
            T_grid=T_grid, p_grid=p_grid, h2o_vmr_grid=h2o, co2_vmr_grid=co2,
            include_mtckd_continuum=mtckd, decouple_continuum=decouple, cia=cia,
            stellar_file=stellar_file, toa_irradiance_W_m2=sw["toa_irradiance_W_m2"],
            mean_molar_mass_g=sw["mean_molar_mass_g"],
            rayleigh_refractivity=sw["rayleigh_refractivity"],
            source_attr=str(c.get("source_attr", f"spectral:{stem}")),
            kappa_range_cm1=rng, kappa_dtype=dtype, kappa_split_cm1=split,
            k_interpolation=k_interp, planck_T_grid=planck_T, g_split=g_split,
            minor_gases=minor, minor_lines=minor_lines,
            stellar_weighted_k=stellar_k, lines_to_cm1=lines_to, cross_sections=xsc,
            rayleigh=c.get("rayleigh"), stellar_tails=tails,
            notes=list(notes), description=str(raw.get("description", "")))


def _g_split(v, ngpt) -> tuple[float, int]:
    if (not isinstance(v, list) or len(v) != 2 or isinstance(v[1], bool)
            or not isinstance(v[1], int) or not 0 < float(v[0]) < 1
            or not 1 <= v[1] < ngpt):
        raise ValueError(f"cork.g_split: [g_s in (0, 1), n_low in [1, ngpt)], got {v!r}")
    return float(v[0]), int(v[1])


def _stellar_options(c, edges, minor, base):
    """(stellar_weighted_k, lines_to_cm1, cross_sections, stellar_tails)."""
    on = c.get("stellar_weighted_k", False)
    if not isinstance(on, bool):
        raise ValueError("cork.stellar_weighted_k must be true or false")
    for k in ("lines_to_cm1", "cross_sections"):
        if k in c and not on:
            raise ValueError(f"cork.{k} needs cork.stellar_weighted_k = true")
    for k in ("co2_vmr_grid", "decouple_continuum", "kappa_range_cm1", "kappa_split_cm1"):
        if on and k in c:
            raise ValueError(f"cork.stellar_weighted_k does not take cork.{k}")
    to = c.get("lines_to_cm1")
    if to is not None and not edges[0] < float(to):
        raise ValueError(f"cork.lines_to_cm1 must be above the first band edge {edges[0]:g}")
    xsc = c.get("cross_sections", {})
    if not isinstance(xsc, dict):
        raise ValueError("cork.cross_sections must be a table {GAS = file}")
    for gas in xsc:
        if gas not in minor:
            raise ValueError(f"cork.cross_sections.{gas}: {gas} is not in cork.minor_gases")
    tails = c.get("stellar_tails", "rescale")
    if tails not in STELLAR_TAILS:
        raise ValueError(f"cork.stellar_tails: {tails!r} not in {list(STELLAR_TAILS)}")
    return (on, None if to is None else float(to),
            {g: resolve_path(f, base) for g, f in xsc.items()}, tails)


def _minor_gases(v, edges, kind, h2o, background, absorbers, path) -> dict[str, list[int]]:
    """cork.minor_gases {GAS = [[lo, hi], ...]} -> {GAS: [band index, ...]}."""
    if v is None:
        return {}
    where = "cork.minor_gases"
    if kind == "sw" and h2o is None:
        raise ValueError(f"{where} needs cork.h2o_vmr_grid (a pre-mixed background table)")
    if background is None and not absorbers:
        raise ValueError(f"{where}: the table has no air: give background_gas or composition")
    if not isinstance(v, dict) or not v:
        raise ValueError(f"{where} must be a table {{GAS = [[lo, hi], ...]}}")
    out = {}
    for gas, ranges in v.items():
        if gas not in MINOR_GASES[kind]:
            raise ValueError(f"{where}.{gas}: the runtime takes only {list(MINOR_GASES[kind])}")
        if gas in absorbers:
            raise ValueError(f"{where}.{gas}: {gas} is already an absorber of the main table")
        if (not isinstance(ranges, list) or not ranges
                or not all(isinstance(r, list) and len(r) == 2 for r in ranges)):
            raise ValueError(f"{where}.{gas}: a list of [lo, hi] wavenumber ranges")
        bands = set()
        for lo, hi in ranges:
            ilo = np.flatnonzero(np.isclose(edges, float(lo)))
            ihi = np.flatnonzero(np.isclose(edges, float(hi)))
            if ilo.size != 1 or ihi.size != 1 or not ilo[0] < ihi[0]:
                raise ValueError(f"recipe {path}: {where}.{gas}: [{lo}, {hi}] must run from "
                                 f"one band edge to a higher one (edges {edges.tolist()})")
            bands.update(range(int(ilo[0]), int(ihi[0])))
        out[str(gas)] = sorted(bands)
    return out


def subtract_cutoff(gas: str, mtckd: bool) -> bool:
    """Whether ``gas``'s lines lose their value at the cut-off: H2O's, when
    MT_CKD is added (MT_CKD counts that base as continuum; SOCRATES's
    ``-k`` does the same, and so did the old sampler's plinth removal)."""
    return gas == "H2O" and bool(mtckd)


def _absorbers(composition, h2o_vmr_grid, co2_vmr_grid) -> list[str]:
    """The gases a table holds: at fixed VMR, then on the H2O and CO2 axes."""
    return list(composition) + (["H2O"] if h2o_vmr_grid is not None else []) \
        + (["CO2"] if co2_vmr_grid is not None else [])


def _line_settings(tables: dict, absorbers: list[str], mtckd: bool, path: str,
                   optional=(), allow_others: bool = False) -> dict[str, LineSettings]:
    """{gas: LineSettings} from the [lines.GAS] tables: one per absorber, but
    for the ``optional`` ones, which may have none. ``allow_others``: accept
    tables for gases that are not absorbers."""
    out = {}
    for name, sec in tables.items():
        where = f"lines.{name}"
        if name not in HITRAN_MOLECULE_ID:
            raise ValueError(f"[{where}]: {name!r} is not a HITRAN molecule name "
                             f"(known: {', '.join(HITRAN_MOLECULE_ID)})")
        if name not in absorbers and not allow_others:
            raise ValueError(f"recipe {path}: [{where}]: {name} is not an absorber of this "
                             "recipe (cork.composition, cork.h2o_vmr_grid for H2O, "
                             "cork.co2_vmr_grid for CO2, cork.minor_gases)")
        if "cork" in sec:
            raise ValueError(f"[{where}.cork]: CORK takes no per-gas options; the "
                             f"[{where}] keys are {sorted(CORK_LINE_KEYS)}")
        for k in sec:
            if k not in CORK_LINE_KEYS:
                raise ValueError(f"{where}.{k}: a SOCRATES line option, not used by CORK "
                                 f"recipes (CORK reads {sorted(CORK_LINE_KEYS)})")
        src = sec.get("source", "hitran")
        if src != "hitran":
            raise ValueError(f'{where}.source = {src!r}: CORK takes its lines from '
                             'HITRANonline, source = "hitran" (fetched and cached)')
        if "cutoff_cm1" not in sec:
            raise ValueError(f"recipe {path}: [{where}]: missing 'cutoff_cm1'")
        cut = sec["cutoff_cm1"]
        if isinstance(cut, bool) or not isinstance(cut, (int, float)) or not cut > 0:
            raise ValueError(f"{where}.cutoff_cm1 must be > 0 (cm-1), got {cut!r}")
        prof = sec.get("line_profile", "voigt")
        if prof not in LINE_PROFILES:
            raise ValueError(f"{where}.line_profile: {prof!r} not in {list(LINE_PROFILES)}")
        if LINE_PROFILES[prof] is not None and name != "CO2":
            raise ValueError(f"{where}.line_profile: {prof!r} is a CO2 line shape")
        iso = sec.get("isotopologues", "all")
        if iso != "all" and not (isinstance(iso, list) and iso and all(
                isinstance(i, int) and not isinstance(i, bool) and i > 0 for i in iso)):
            raise ValueError(f'{where}.isotopologues: {iso!r} is not "all" or a list of '
                             "HITRAN isotopologue numbers")
        sha = sec.get("sha256")
        if sha is not None and not isinstance(sha, str):
            raise ValueError(f"{where}.sha256 must be a string")
        out[name] = LineSettings(cutoff_cm1=float(cut), chi_factor=LINE_PROFILES[prof],
                                 subtract_cutoff=subtract_cutoff(name, mtckd),
                                 isotopologues=iso, sha256=sha)
    for g in absorbers:
        if g not in out and g not in optional:
            raise ValueError(f"recipe {path}: absorber {g} has no [lines.{g}] table "
                             "(give its cutoff_cm1)")
    return out
