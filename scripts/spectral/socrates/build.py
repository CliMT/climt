"""Build a SOCRATES spectral file from a recipe.

``build(recipe, out_dir)`` runs, for each band in turn and each absorber in it:

- line gases (``[lines.*]``, ``[socrates.xsc.*]``): monochromatic k(nu) at every lookup
  pair (p, T) and gas fraction, streamed one spectrum at a time into
  ``ckd.fit_band`` (lines.py -> lbl.py, plus the MT_CKD foreign continuum and
  cross-sections where the recipe asks for them);
- generalised continua (``[continua.*]``): k(nu; T) streamed into
  ``ckd.fit_band_continuum``, optionally reusing a line gas's g-intervals
  (``use_line_weights_of``, Ccorr_k ``-lw``).

Bands run one after another; numba threads work inside each spectrum. Each
(band, absorber) result is cached in ``out_dir/cache/<absorber>_b<band>.npz``
with a hash of everything that determines it (the absorber's recipe section,
band limits and exclusions, the (p, T) grid, the weighting, code version), so a
build that stops can be restarted and an edit to one absorber or to the block 4
order rebuilds only what changed. The file is assembled from the fits and
written with ``specfile.write_spectral_file``; a JSON build log goes to
``out_dir/<name>.build.json``.

Decisions carried from earlier tasks:

- the cut-off subtraction (Ccorr_k ``-k``) is applied to H2O only, as SOCRATES
  does (corr_k_single.f90:1032), whatever the recipe says;
- a second Newton failure in ``ckd.fit_band`` stops the build with the band and
  absorber named;
- ``fit_band`` gets p_ref = the distinct pressures (ascending, last = max over
  pairs), t_ref = the temperature at position n_t // 2 of each pressure group
  (Fortran index_pt_ref), pairs grouped by ascending p (checked);
- Planck tables, solar fractions and Rayleigh use the file's band limits in m.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import warnings
from dataclasses import asdict

import numpy as np

from . import bands as bands_mod
from . import ckd
from ..data import continua, hitran, lbl, lines, sources
from .recipe import MOLAR_WEIGHT, SOCRATES_GAS_ID, Recipe
from .specfile import (ContKTerms, GasKTerms, LegacyContinuum, Rayleigh, SpectralFile,
                       read_spectral_file, write_spectral_file)

# Cache keys must stay as they are for existing caches (pinned by
# tests/spectral/socrates/test_build_provenance.py::test_cache_keys_pinned).
# AT THE NEXT DELIBERATE BUMP of CACHE_VERSION: key the line data on the
# sha256 of the line files actually read (as _line_data_provenance records in
# the log) and drop the linepyline install path and "?" version from
# _line_data_version.
CACHE_VERSION = 1
CLOUD_BLOCK_TYPES = (10, 12)


def _log(msg: str) -> None:
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Hashing and cache
# ---------------------------------------------------------------------------

def _file_digest(path: str | None) -> str | None:
    if path is None or not os.path.exists(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_DIGESTS: dict[str, str | None] = {}


def _digest(path):
    if path not in _DIGESTS:
        _DIGESTS[path] = _file_digest(path)
    return _DIGESTS[path]


def _jsonable(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    return x


def _hash(payload) -> str:
    s = json.dumps(_jsonable(payload), sort_keys=True)
    return hashlib.sha256(s.encode()).hexdigest()[:20]


def _line_data_version(source: str):
    # Part of the cache key (_gas_hash): do not change what it returns before
    # a CACHE_VERSION bump. Provenance for the log is _line_data_provenance.
    if source == "linepyline":
        import linepyline
        return {"source": "linepyline", "version": getattr(linepyline, "__version__", "?"),
                "dir": lines.linepyline_data_dir()}
    return {"source": source, "sha256": _digest(source)}


def _linepyline_version() -> str:
    try:
        from importlib.metadata import version
        return version("linepyline")
    except Exception:
        # Not installed as a distribution; a git describe of its source would
        # need the source tree, which an installed package does not carry.
        return "?"


def _hitran_range(recipe: Recipe, gas: str, bands):
    """[lo, hi] cm-1 spanning the given bands of ``gas`` widened by its cut-off."""
    lg = recipe.lines[gas]
    edges = bands_mod.wavelength_to_cm1(recipe.bands_m)[[b - 1 for b in bands]]
    return float(edges.min()) - lg.cutoff, float(edges.max()) + lg.cutoff


def _resolve_line_files(recipe: Recipe, sel) -> dict:
    """{(gas, band): line file} for every "hitran" band of the build, resolved
    once: one cached file (one fetch if needed) per gas spanning all the
    bands that use its main source (+- cut-off), and one per source_by_band
    entry. Every band load and the build log use these same paths."""
    out = {}
    for g, lg in recipe.lines.items():
        groups = {}
        main = [b for b in lg.bands if b not in lg.source_by_band]
        if lg.source == "hitran" and main:
            groups[tuple(main)] = main
        for b, src in lg.source_by_band.items():
            if src == "hitran":
                groups[(b,)] = [b]
        for bands in groups.values():
            if not any(b in sel for b in bands):
                continue
            lo, hi = _hitran_range(recipe, g, bands)
            path = str(hitran.fetch_lines(g, lo, hi, isotopologues=lg.isotopologues,
                                          sha256=lg.sha256))
            out.update({(g, b): path for b in bands})
    return out


def _line_data_provenance(source: str, gas: str, path: str | None = None):
    """Line data used for ``gas``: file path and sha256 of its content (and
    the linepyline version). For the build log only, not the cache key.
    For "hitran", the sidecar of ``path``, the file resolved for the build."""
    if source == "hitran":
        return {"file": path, **hitran.provenance(path)}
    if source == "linepyline":
        f = os.path.join(lines.linepyline_data_dir(), f"{gas.upper()}_hitran_line_data.nc")
        return {"source": "linepyline", "version": _linepyline_version(),
                "file": f, "sha256": _digest(f)}
    return {"source": source, "file": source, "sha256": _digest(source)}


def _par_range(path: str):
    """(first, last) line wavenumber of a HITRAN .par file, cm-1. Assumes the
    file is sorted by wavenumber (as HITRAN files are), so the first and last
    records suffice; records of every molecule count, not only the gas's."""
    with open(path, "rb") as f:
        recs = [r for r in f.read(4096).decode(errors="replace").splitlines() if r.strip()]
        first = float(recs[0][3:15])
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - 4096))
        recs = [r for r in f.read().decode(errors="replace").splitlines() if len(r) >= 15]
        last = float(recs[-1][3:15])
    return first, last


def _par_coverage_warnings(recipe: Recipe) -> list[str]:
    """Messages for each band whose .par line source does not span the band
    widened by the line cut-off."""
    bands_cm1 = bands_mod.wavelength_to_cm1(recipe.bands_m)
    out = []
    for g, lg in recipe.lines.items():
        for b in lg.bands:
            src = lg.source_for(b)
            if src in ("linepyline", "hitran") or not os.path.exists(src):
                continue
            lo, hi = (float(x) for x in bands_cm1[b - 1])
            first, last = _par_range(src)
            if first > lo - lg.cutoff or last < hi + lg.cutoff:
                out.append(f"{g}: band {b} needs lines over {lo - lg.cutoff:g}-"
                           f"{hi + lg.cutoff:g} cm-1 (band +- cut-off) but {src} "
                           f"spans {first:g}-{last:g} cm-1; it does not cover the band")
    return out


def _common_payload(recipe: Recipe, band: int, excluded):
    w = {"kind": recipe.weighting}
    if recipe.weighting == "stellar":
        w["file_sha256"] = _digest(recipe.stellar_file)
    return {"cache_version": CACHE_VERSION, "band_m": recipe.bands_m[band - 1],
            "excluded_cm1": excluded, "weighting": w}


def _clamped_in_band(blocks, recipe: Recipe, band: int) -> bool:
    """True if a .cia/.xsc block overlapping the band had negative values that
    the reader set to 0 (as SOCRATES does). Such a fit's hash gets an extra key,
    so a fit cached before that clamp existed is not reused, while the hashes
    of every other fit stay as they were."""
    lo, hi = bands_mod.wavelength_to_cm1(recipe.bands_m[band - 1])[0]
    return any(b.n_negative > 0 and b.nu[0] <= hi and b.nu[-1] >= lo for b in blocks)


def _gas_hash(recipe: Recipe, gas: str, band: int, excluded, xsc_blocks=None) -> str:
    p = _common_payload(recipe, band, excluded)
    if gas in recipe.lines:
        lg = recipe.lines[gas]
        sec = {k: v for k, v in asdict(lg).items()
               if k not in ("bands", "continuum_bands", "source_by_band",
                            "isotopologues", "sha256")}
        # The source in force in this band: bands without a source_by_band
        # entry hash exactly as before the key existed.
        sec["source"] = lg.source_for(band)
        # The options in force in this band, so that a recipe without
        # continuum_bands hashes as before and editing it refits only the
        # bands whose options change.
        sec["subtract_cutoff"], sec["foreign_continuum"] = _line_options(recipe, gas, band)
        sec["line_data"] = _line_data_version(lg.source_for(band))
        if lg.source_for(band) == "hitran":
            # Only for "hitran", so that other sources hash as before.
            sec["isotopologues"], sec["sha256"] = lg.isotopologues, lg.sha256
        p["lines"] = sec
    if gas in recipe.xsc:
        sec = {k: v for k, v in asdict(recipe.xsc[gas]).items() if k != "bands"}
        sec["sha256"] = _digest(recipe.xsc[gas].file)
        p["xsc"] = sec
        if xsc_blocks is not None and _clamped_in_band(xsc_blocks[gas], recipe, band):
            p["negative_sigma_zeroed"] = True
    if gas in recipe.lines and gas in recipe.xsc:
        # Which of the two sources is active in this band drives the fit;
        # `bands` is left out of the sections above so that editing it does
        # not refit gases that have only one source.
        p["lines_active"] = band in recipe.lines[gas].bands
        p["xsc_active"] = band in recipe.xsc[gas].bands
    p["grid"] = {"p": recipe.lookup_p, "t": recipe.lookup_t}
    return _hash(p)


def _cont_hash(recipe: Recipe, name: str, band: int, excluded, reuse_hash,
               cia_blocks=None) -> str:
    c = recipe.continua[name]
    p = _common_payload(recipe, band, excluded)
    sec = {k: v for k, v in asdict(c).items() if k not in ("bands", "overlap")}
    sec["sha256"] = _digest(c.file) if c.file else None
    p["continuum"] = sec
    p["t"] = recipe.cont_t
    p["reuse"] = reuse_hash
    if (c.source == "hitran_cia" and cia_blocks is not None
            and _clamped_in_band(cia_blocks[c.file], recipe, band)):
        p["negative_sigma_zeroed"] = True
    return _hash(p)


def _cache_path(out_dir, absorber, band):
    return os.path.join(out_dir, "cache", f"{absorber}_b{band}.npz")


def _save(path, fit, meta):
    meta = _jsonable(meta)
    arrays = {"meta": np.array(json.dumps(meta))}
    if fit is not None:
        for k in ("w_k", "ig", "k_ref", "lookup", "errors"):
            arrays[k] = np.asarray(getattr(fit, k))
        arrays["scalars"] = np.array([fit.n_k, fit.dnu, fit.g_error, fit.n_nu], dtype=float)
    tmp = path + ".tmp.npz"
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


def _load(path, want_hash, cont: bool):
    if not os.path.exists(path):
        return None
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
        if meta.get("hash") != want_hash:
            return None
        if meta["kind"] == "transparent":
            return None, meta
        n_k, dnu, g_error, n_nu = z["scalars"]
        kw = dict(n_k=int(n_k), w_k=z["w_k"], ig=z["ig"], dnu=float(dnu), k_ref=z["k_ref"],
                  lookup=z["lookup"], errors=z["errors"], g_error=float(g_error),
                  n_nu=int(n_nu))
    if cont:
        return ckd.ContFit(reused=bool(meta.get("reused", False)), **kw), meta
    return ckd.BandFit(**kw), meta


# ---------------------------------------------------------------------------
# Spectra
# ---------------------------------------------------------------------------

def _subtract_cutoff(recipe: Recipe, gas: str) -> bool:
    """SOCRATES subtracts the line value at the cut-off for H2O only
    (corr_k_single.f90:1032, ``l_ckd_cutoff .AND. i_gas == IP_H2O``)."""
    g = recipe.lines.get(gas)
    return bool(g is not None and g.subtract_cutoff and gas == "H2O")


def _line_options(recipe: Recipe, gas: str, band: int) -> tuple[bool, str | None]:
    """(subtract the cut-off value, foreign continuum) for ``gas`` in ``band``:
    the recipe's options inside the gas's ``continuum_bands``, both off
    outside them (Ccorr_k run without ``-k -x`` on those bands); the cut-off
    subtraction for H2O only."""
    sub, frn = recipe.lines[gas].options(band)
    return bool(sub and _subtract_cutoff(recipe, gas)), frn


def _weight_fn(recipe: Recipe, nu, spectrum):
    if recipe.weighting == "planck":
        return lambda T: sources.planck_weight(nu, T)
    w = sources.stellar_weight(nu, spectrum)
    return lambda T: w


def check_reference_profile(pair_p, p_ref, t_ref, pair_t):
    """The inputs ``ckd.fit_band`` assumes (corr_k_single.f90:729-740, 1149):
    pairs grouped by ascending p, p_ref = the distinct pressures (strictly
    ascending) with p_ref[-1] the maximum pair pressure, and t_ref the
    temperature at position n_t // 2 of each group (Fortran index_pt_ref)."""
    pair_p, pair_t = np.asarray(pair_p), np.asarray(pair_t)
    if np.any(np.diff(pair_p) < 0.0):
        raise ValueError("lookup pairs must be grouped by ascending pressure")
    if np.any(np.diff(p_ref) <= 0.0) or p_ref[-1] != pair_p.max():
        raise ValueError("p_ref must be strictly ascending and end at the maximum pressure")
    starts = np.flatnonzero(np.r_[True, np.diff(pair_p) > 0.0])
    if not np.array_equal(pair_p[starts], p_ref):
        raise ValueError("p_ref must be the distinct pair pressures")
    n_t = np.diff(np.r_[starts, pair_p.size])
    if not np.array_equal(pair_t[starts + n_t // 2], t_ref):
        raise ValueError("t_ref must be the temperature at position n_t // 2 of each group")


class _Progress:
    def __init__(self, label, total):
        self.label, self.total, self.n, self.t0 = label, total, 0, time.time()
        self.next_report = max(1, total // 10)

    def tick(self):
        self.n += 1
        if self.n >= self.next_report and self.n < self.total:
            dt = time.time() - self.t0
            _log(f"  {self.label}: {self.n}/{self.total} spectra, {dt:.0f} s, "
                 f"~{dt * (self.total - self.n) / self.n:.0f} s to go")
            self.next_report += max(1, self.total // 10)


def _fit_gas(recipe: Recipe, gas: str, band: int, lo, hi, excluded, spectrum, xsc_blocks,
             line_files=None):
    """Fit one gas in one band. Returns (BandFit or None if transparent, info).
    ``line_files``: {(gas, band): file} resolved for "hitran" sources."""
    lg = recipe.lines.get(gas)
    xs = recipe.xsc.get(gas)
    if lg is not None:
        max_path, res, tol = lg.max_path, lg.resolution, lg.tolerance
        fracs = lg.gas_fractions or [0.0]
    else:
        max_path, res, tol, fracs = xs.max_path, xs.resolution, xs.tolerance, [0.0]
    info = {"n_lines": 0}
    ll, frn = None, None
    if lg is not None and band in lg.bands:
        src = (line_files or {}).get((gas, band), lg.source_for(band))
        ll = lines.load_lines(gas, lo - lg.cutoff, hi + lg.cutoff, src,
                              isotopologues=lg.isotopologues, sha256=lg.sha256)
        info["n_lines"] = int(ll.nu.size)
        if ll.nu.size == 0:
            ll = None
        frn = _line_options(recipe, gas, band)[1]
    use_xsc = xs is not None and band in xs.bands
    if ll is None and frn is None and not use_xsc:
        return None, info

    nu, keep = bands_mod.band_grid(lo, hi, res, excluded)
    n = nu.size
    info["n_nu"] = int(n)
    keep_f = keep.astype(float)
    sub = _line_options(recipe, gas, band)[0] if lg is not None else False

    def k_of(p, T, gf):
        if ll is not None:
            adj = lines.adjust_lines(ll, T, p, gf)
            k = lbl.absorption(nu[0], res, n, adj, lg.cutoff, chi_factor=lg.chi_factor,
                               subtract_cutoff=sub, T=T, mask=keep)
        else:
            k = np.zeros(n)
        if frn is not None:
            k += continua.mtckd_foreign_k(nu, p, T, closure=frn == "mt_ckd_closure") * keep_f
        if use_xsc:
            k += continua.xsc_k(xsc_blocks[gas], nu, p, T, MOLAR_WEIGHT[gas]) * keep_f
        return k

    n_p, n_t = recipe.lookup_t.shape
    pair_p = np.repeat(recipe.lookup_p, n_t)
    pair_t = recipe.lookup_t.ravel()
    p_ref = recipe.lookup_p.copy()
    t_ref = recipe.lookup_t[:, n_t // 2].copy()
    check_reference_profile(pair_p, p_ref, t_ref, pair_t)

    prog = _Progress(f"{gas} band {band}", pair_p.size * len(fracs))

    def k_of_pt(ipt, igf):
        k = k_of(pair_p[ipt], pair_t[ipt], fracs[igf])
        prog.tick()
        return k

    weight = _weight_fn(recipe, nu, spectrum)
    try:
        fit = ckd.fit_band(k_of_pt, pair_p.size, len(fracs),
                           lambda ip, igf: k_of(p_ref[ip], t_ref[ip], fracs[igf]),
                           p_ref, t_ref, nu, res, keep, weight, tol, max_path, t_pt=pair_t)
    except RuntimeError as e:
        raise RuntimeError(f"band {band}, absorber {gas}: {e}") from e
    return fit, info


def _fit_continuum(recipe: Recipe, name: str, band: int, lo, hi, excluded, spectrum,
                   cia_blocks, reuse):
    c = recipe.continua[name]
    t = recipe.cont_t
    nu, keep = bands_mod.band_grid(lo, hi, c.resolution, excluded)
    info = {"n_nu": int(nu.size)}
    g1, g2 = c.gases
    if c.source == "hitran_cia":
        blocks = cia_blocks[c.file]

        def k_of_t(it):
            return continua.cia_k(blocks, nu, t[it], MOLAR_WEIGHT[g1], MOLAR_WEIGHT[g2])
    else:
        def k_of_t(it):
            return continua.mtckd_self_k(nu, t[it], closure=c.closure)

    if not any(np.any(k_of_t(it)[keep] > 0.0) for it in
               [t.size // 2] + [i for i in range(t.size) if i != t.size // 2]):
        return None, info
    weight = _weight_fn(recipe, nu, spectrum)
    try:
        fit = ckd.fit_band_continuum(k_of_t, t.size, t, nu, c.resolution, keep, weight,
                                     c.tolerance, c.max_path, reuse=reuse)
    except RuntimeError as e:
        raise RuntimeError(f"band {band}, absorber {name}: {e}") from e
    return fit, info


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def _git_state():
    # The whole builder (scripts/spectral: data/, socrates/, recipe.py, ...),
    # so an edit to the shared data layer also marks the build dirty.
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=here, capture_output=True,
                              text=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=here,
                                    capture_output=True, text=True).stdout.strip())
        return {"commit": head, "dirty_builder": dirty}
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None}


def _excluded_ranges(recipe: Recipe, band: int, bands_cm1):
    if not recipe.exclusions:
        return []
    return [tuple(float(x) for x in bands_cm1[j - 1]) for j in recipe.exclusions[band - 1]]


def build(recipe: Recipe, out_dir: str, *, bands: list[int] | None = None) -> str:
    """Build the recipe's spectral file in ``out_dir``; return its path.

    With ``bands``, only those bands are computed (others are not touched) and
    the file holds only them, renumbered 1..n and named
    ``<name>_bands_<i>_<j>...``; it is for checking, and its cached fits are
    reused by a later full build. Raises if an included band excludes a band
    that is not included.
    """
    t_start = time.time()
    os.makedirs(os.path.join(out_dir, "cache"), exist_ok=True)
    all_bands = list(range(1, recipe.n_band + 1))
    sel = all_bands if bands is None else sorted({int(b) for b in bands})
    if any(b not in all_bands for b in sel):
        raise ValueError(f"bands must lie in 1..{recipe.n_band}")
    subset = sel != all_bands
    renum = {b: i + 1 for i, b in enumerate(sel)}
    if subset and recipe.exclusions:
        for b in sel:
            missing = [j for j in recipe.exclusions[b - 1] if j not in renum]
            if missing:
                raise ValueError(f"band {b} excludes bands {missing}, not in the subset")

    bands_cm1 = bands_mod.wavelength_to_cm1(recipe.bands_m)
    spectrum = (sources.read_solar_spectrum(recipe.stellar_file)
                if recipe.stellar_file else None)
    cia_blocks = {c.file: continua.load_cia(c.file) for c in recipe.continua.values()
                  if c.source == "hitran_cia"}
    xsc_blocks = {g: continua.load_xsc(x.file) for g, x in recipe.xsc.items()}

    name = recipe.name if not subset else recipe.name + "_bands_" + "_".join(map(str, sel))
    path = os.path.join(out_dir, name)
    log_path = os.path.join(out_dir, f"{name}.build.json")
    line_notes = []
    build_warnings = []

    def warn(msg):
        warnings.warn(msg, stacklevel=2)
        build_warnings.append(msg)

    def fit_logged(label, fn, *args):
        """Run a fit; its warnings go to stderr and the log, and are returned
        for the cache meta so a cache hit can log them again."""
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            res = fn(*args)
        msgs = [f"{label}: {r.message}" for r in rec]
        for m in msgs:
            warn(m)
        return res, msgs

    line_files = _resolve_line_files(recipe, sel)
    line_data = {}
    for g, lg in recipe.lines.items():
        main = [b for b in lg.bands if b not in lg.source_by_band]
        main_file = next((line_files[(g, b)] for b in main if (g, b) in line_files), None)
        if lg.source == "hitran" and main_file is None:
            line_data[g] = {"source": "hitran", "file": None,
                            "note": "no band of this build uses the main source"}
        else:
            line_data[g] = _line_data_provenance(lg.source, g, main_file)
        if lg.source == "linepyline":
            line_notes.append(f"{g}: linepyline HITRAN 2024 netCDF lines, isotopologue 1 only")
        elif lg.source == "hitran":
            iso = lg.isotopologues
            iso_s = "all isotopologues" if iso == "all" else \
                "isotopologues " + ", ".join(map(str, iso))
            if line_data[g]["file"] is not None:
                line_notes.append(f"{g}: HITRANonline lines ({iso_s}), fetched "
                                  f"{line_data[g]['fetched_utc'][:10]}")
        for b, src in sorted(lg.source_by_band.items()):
            line_notes.append(f"{g}: band {b} lines from {src}")
        if lg.subtract_cutoff and g != "H2O":
            msg = (f"{g}: subtract_cutoff_value ignored; SOCRATES applies the cut-off "
                   "subtraction to H2O only (corr_k_single.f90:1032)")
            warn(msg)
            line_notes.append(msg)
    for msg in _par_coverage_warnings(recipe):
        warn(msg)
    git = _git_state()
    log = {
        "recipe": recipe.raw, "recipe_path": recipe.path,
        "recipe_sha256": _file_digest(recipe.path), "name": name,
        "started": datetime.datetime.now().isoformat(timespec="seconds"),
        "git": git,
        "env": {"python": sys.version.split()[0], "platform": platform.platform(),
                "NUMBA_NUM_THREADS": os.environ.get("NUMBA_NUM_THREADS"),
                "numpy": np.__version__},
        "line_data": line_data,
        "line_data_by_band": {g: {b: _line_data_provenance(src, g, line_files.get((g, b)))
                                  for b, src in lg.source_by_band.items()
                                  if src != "hitran" or (g, b) in line_files}
                              for g, lg in recipe.lines.items() if lg.source_by_band},
        "notes": list(recipe.notes) + line_notes,
        "warnings": build_warnings,
        "bands": [], "finished": None, "spectral_file": None,
    }

    if any(src == "hitran" for lg in recipe.lines.values()
           for src in [lg.source, *lg.source_by_band.values()]):
        log["citations"] = list(hitran.CITATIONS)

    def write_log():
        with open(log_path + ".tmp", "w") as f:
            json.dump(_jsonable(log), f, indent=1)
        os.replace(log_path + ".tmp", log_path)

    gas_fits: dict[tuple[str, int], ckd.BandFit | None] = {}
    cont_fits: dict[tuple[str, int], ckd.ContFit | None] = {}
    for band in sel:
        lo, hi = (float(x) for x in bands_cm1[band - 1])
        excluded = _excluded_ranges(recipe, band, bands_cm1)
        entry = {"band": band, "lo_cm1": lo, "hi_cm1": hi, "excluded_cm1": excluded,
                 "absorbers": []}
        log["bands"].append(entry)
        _log(f"band {band}: {lo:g}-{hi:g} cm-1, gases {recipe.band_gases(band)}, "
             f"continua {recipe.band_continua(band)}")
        hashes = {}
        for gas in recipe.band_gases(band):
            h = _gas_hash(recipe, gas, band, excluded, xsc_blocks)
            hashes[gas] = h
            cp = _cache_path(out_dir, gas, band)
            t0 = time.time()
            hit = _load(cp, h, cont=False)
            if hit is not None:
                fit, meta = hit
                info = meta.get("info", {})
                build_warnings.extend(meta.get("warnings", []))
            else:
                _log(f" {gas} band {band}: fitting")
                (fit, info), fit_warnings = fit_logged(
                    f"{gas} band {band}", _fit_gas, recipe, gas, band, lo, hi, excluded,
                    spectrum, xsc_blocks, line_files)
                meta = {"hash": h, "kind": "transparent" if fit is None else "fit",
                        "info": info, "seconds": time.time() - t0, "git": git,
                        "warnings": fit_warnings}
                _save(cp, fit, meta)
            gas_fits[(gas, band)] = fit
            entry["absorbers"].append(_absorber_entry(gas, fit, info, meta, hit is not None))
            _log(f" {gas} band {band}: {_summary(fit)}"
                 f"{' (cached)' if hit is not None else ''} in {meta['seconds']:.1f} s")
            write_log()
        order = recipe.band_gases(band)
        if len(order) > 1 and gas_fits[(order[0], band)] is None:
            msg = (f"band {band}: first gas {order[0]} is transparent; under k_eqv_scl "
                   "the first gas is the major absorber")
            warn(msg)
            log["notes"].append(msg)
        for cname in recipe.band_continua(band):
            c = recipe.continua[cname]
            reuse, reuse_hash = None, None
            if c.use_line_weights_of is not None:
                ref = c.use_line_weights_of
                reuse = gas_fits.get((ref, band))
                if reuse is None:
                    msg = (f"band {band}: {cname} cannot reuse {ref}'s g-intervals "
                           f"({ref} has no fit in this band); fitted independently")
                    log["notes"].append(msg)
                    _log(" " + msg)
                else:
                    reuse_hash = hashes.get(ref) or _gas_hash(recipe, ref, band, excluded,
                                                                xsc_blocks)
            h = _cont_hash(recipe, cname, band, excluded, reuse_hash, cia_blocks)
            cp = _cache_path(out_dir, cname, band)
            t0 = time.time()
            hit = _load(cp, h, cont=True)
            if hit is not None:
                fit, meta = hit
                info = meta.get("info", {})
                build_warnings.extend(meta.get("warnings", []))
            else:
                _log(f" {cname} band {band}: fitting")
                (fit, info), fit_warnings = fit_logged(
                    f"{cname} band {band}", _fit_continuum, recipe, cname, band, lo, hi,
                    excluded, spectrum, cia_blocks, reuse)
                meta = {"hash": h, "kind": "transparent" if fit is None else "fit",
                        "info": info, "seconds": time.time() - t0,
                        "reused": bool(fit is not None and fit.reused), "git": git,
                        "warnings": fit_warnings}
                _save(cp, fit, meta)
            cont_fits[(cname, band)] = fit
            entry["absorbers"].append(_absorber_entry(cname, fit, info, meta, hit is not None))
            _log(f" {cname} band {band}: {_summary(fit)}"
                 f"{' (cached)' if hit is not None else ''} in {meta['seconds']:.1f} s")
            write_log()

    if subset and recipe.clouds_from is not None:
        log["notes"].append("band subset: cloud blocks not copied")
    elif recipe.clouds_from is not None:
        log["notes"].append(f"cloud blocks (types {CLOUD_BLOCK_TYPES}) copied verbatim from "
                            f"{recipe.clouds_from}; they are not rebuilt")
    spec = assemble(recipe, sel, gas_fits, cont_fits, bands_cm1, spectrum)
    write_spectral_file(spec, path)
    log["spectral_file"] = path
    log["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
    log["wall_seconds"] = time.time() - t_start
    write_log()
    _log(f"wrote {path} ({time.time() - t_start:.0f} s)")
    return path


def _summary(fit):
    if fit is None:
        return "transparent"
    return f"{fit.n_k} k-terms, g-error {fit.g_error:.2e}, max lookup error {fit.errors.max():.2e}"


def _absorber_entry(name, fit, info, meta, cached):
    e = {"absorber": name, "cached": cached, "seconds": meta.get("seconds"),
         "kind": meta["kind"], **info}
    if fit is not None:
        e.update(n_k=fit.n_k, g_error=fit.g_error, max_lookup_error=float(fit.errors.max()),
                 reused_weights=bool(getattr(fit, "reused", False)))
    return e


def assemble(recipe: Recipe, sel, gas_fits, cont_fits, bands_cm1, spectrum) -> SpectralFile:
    """The SpectralFile for bands ``sel`` (renumbered 1..n) from the fits."""
    renum = {b: i + 1 for i, b in enumerate(sel)}
    n_p, n_t = recipe.lookup_t.shape
    fracs = recipe.gas_fractions()
    gas_k = []
    for b in sel:
        for gas in recipe.band_gases(b):
            fit = gas_fits[(gas, b)]
            sb = recipe.lines.get(gas) is not None and recipe.lines[gas].gas_fractions
            n_gf = len(fracs) if sb else 1
            if fit is None:
                k, w = np.zeros(1), np.ones(1)
                lookup = np.zeros((1, n_p, n_t, n_gf))
            else:
                k, w = fit.k_ref, fit.w_k
                lookup = fit.lookup.reshape(fit.n_k, n_p, n_t, n_gf)
            if not sb:
                lookup = lookup[..., 0]
            gas_k.append(GasKTerms(band=renum[b], gas_index=recipe.gas_index(gas),
                                   k=np.asarray(k, float), w=np.asarray(w, float),
                                   lookup=lookup))
    cont_names = list(recipe.continua)
    cont_k = []
    for b in sel:
        for cname in recipe.band_continua(b):
            fit = cont_fits[(cname, b)]
            c = recipe.continua[cname]
            if fit is None:
                k, w, lookup = np.zeros(1), np.ones(1), np.zeros((1, recipe.cont_t.size))
            else:
                k, w, lookup = fit.k_ref, fit.w_k, fit.lookup
            cont_k.append(ContKTerms(band=renum[b], cont_index=cont_names.index(cname) + 1,
                                     k=np.asarray(k, float), w=np.asarray(w, float),
                                     overlap=c.overlap, lookup=lookup))

    bands_m = recipe.bands_m[[b - 1 for b in sel]]
    exclusions = ([[renum[j] for j in recipe.exclusions[b - 1]] for b in sel]
                  if recipe.exclusions else [])
    if exclusions and not any(exclusions):
        exclusions = []
    sub_cm1 = bands_cm1[[b - 1 for b in sel]]
    gases = recipe.gases
    sbf = [1 if (g in recipe.lines and recipe.lines[g].gas_fractions) else 0 for g in gases]
    spec = SpectralFile(
        bands_m=bands_m,
        gases=[SOCRATES_GAS_ID[g] for g in gases],
        band_gases=[[recipe.gas_index(g) for g in recipe.band_gases(b)] for b in sel],
        gas_k=gas_k,
        continua=[(recipe.gas_index(c.gases[0]), recipe.gas_index(c.gases[1]))
                  for c in recipe.continua.values()],
        band_overlap=[0] * len(sel),
        band_continua=([[cont_names.index(c) + 1 for c in recipe.band_continua(b)]
                        for b in sel] if recipe.continua else []),
        exclusions=exclusions,
        cont_k=cont_k,
        self_broadened=sbf if any(sbf) else [],
        lookup_p=recipe.lookup_p.copy(),
        lookup_t=recipe.lookup_t.copy(),
        gas_fractions=None if fracs is None else np.asarray(fracs, float),
        cont_lookup_t=None if recipe.cont_t is None else recipe.cont_t.copy(),
        # Block 8 with no legacy continua: RUNES defaults l_continuum = .true.
        # and reads the per-band continuum counts, which only block 8 allocates.
        legacy_continuum=LegacyContinuum(
            index_water=recipe.gas_index("H2O") if "H2O" in gases else 0,
            band_continua=[[] for _ in sel]),
    )
    if recipe.planck is not None:
        pt = recipe.planck
        spec.planck = sources.planck_table(sub_cm1, exclusions or None, pt["t_min"],
                                           pt["t_max"], pt["n"], bands_m=bands_m)
    if recipe.source == "solar":
        spec.solar_fraction = sources.solar_fractions(sub_cm1, exclusions or None, spectrum,
                                                      enhance=recipe.enhance, bands_m=bands_m)
    if recipe.rayleigh_mode == "air":
        spec.rayleigh = Rayleigh(subtype=0, gases=None,
                                 coeff=sources.rayleigh_air(sub_cm1, exclusions or None,
                                                            spectrum, bands_m=bands_m))
    elif recipe.rayleigh_mode == "per_gas":
        coeff = sources.rayleigh_per_gas(sub_cm1, exclusions or None, spectrum,
                                         [g.lower() for g in recipe.rayleigh_gases],
                                         bands_m=bands_m)
        spec.rayleigh = Rayleigh(subtype=1, gases=[recipe.gas_index(g)
                                                   for g in recipe.rayleigh_gases],
                                 coeff=coeff)
    if recipe.clouds_from is not None and list(sel) == list(range(1, recipe.n_band + 1)):
        # Cloud fits are per band: copied only into a full build.
        ref = read_spectral_file(recipe.clouds_from)
        ref_m = np.asarray(ref.bands_m, float)
        if ref_m.shape != recipe.bands_m.shape or not np.allclose(ref_m, recipe.bands_m,
                                                                  rtol=1e-8, atol=0.0):
            raise ValueError(f"clouds.copy_from {recipe.clouds_from}: its bands differ "
                             "from the recipe's; cloud fits are per band")
        spec.verbatim_blocks = [v for v in ref.verbatim_blocks
                                if _block_type(v) in CLOUD_BLOCK_TYPES]
    return spec


def _block_type(text: str) -> int:
    return int(text.split("TYPE =")[1].split(":")[0])
