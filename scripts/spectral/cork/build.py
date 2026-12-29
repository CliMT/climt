"""Build a CORK correlated-k table from a ``format = "cork"`` recipe.

``build(recipe, out_dir)`` writes ``<out_dir>/<recipe.name>.nc``:

1. resolve each absorber's HITRAN line file (fetched once and cached, over the
   sampled range widened by its cut-off) and pin its sha256, so the kappa is
   computed from exactly the files the table records (``resolve_data``);
2. sample the mass absorption coefficient kappa(T, p[, X_H2O[, X_CO2]], nu)
   with the shared line-by-line engine (``scripts.spectral.data.kappa.
   kappa_grid``) over the bands (or ``kappa_range_cm1``), on ``dnu_cm1``, in one
   call or in two pieces (``kappa_split_cm1``); add the recipe's CIA pairs;
   with ``decouple_continuum``, the H2O MT_CKD continuum comes apart from the
   lines and is stored band-grey;
3. fit ``ngpt`` Gauss-Legendre g-points per band (``kappa_to_k_coeffs``);
   A sw recipe with ``stellar_weighted_k`` is sampled and fitted one band at a
   time, its cumulative g counting sunlight (``fit_bands_stellar``);
4. write the table with uniform Planck fractions (lw), or the stellar
   source per g-point and Rayleigh coefficients (sw).

This is the old driver ``scripts/generate_cork_tables_linepyline.py``
(``build_table``, ``sample_kappa``, ``write_table_from_kappa``) with its
scenario registry replaced by recipes and its kappa sampler replaced by the
engine SOCRATES uses; the Phase 3 options (sampling range, float32 kappa, two
pieces) come from ``scripts/experiments/socrates_phase3/build_tables.py``.
``tests/spectral/cork/test_cork_front_end.py`` checks that both sample the
same grids and, given the same kappa, write the same table.

``kappa_call_args(recipe)`` lists the keyword arguments of every
``kappa_grid`` call the build makes, in order; the build makes exactly those
calls.

Reproducibility: the engine's kernels are race-free and give the same result
on any number of numba threads. Each table records the command, the recipe's
sha256, the thread count, and each line file and the MT_CKD file with their
sha256, as global attributes, with the HITRAN and MT_CKD citations.
"""
from __future__ import annotations

import dataclasses
import hashlib
import os
import shlex

import numpy as np

from ..data import hitran, mtckd
from ..data.cross_sections import CrossSection, per_kg
from ..data.kappa import kappa_grid, mass_fractions
from .cia import cia_kappa_on_grid
from .k_distribution import band_splits, kappa_to_k_coeffs
from .netcdf_writer import append_minor_gases, write_lw_table, write_sw_table
from .planck_fraction import build_uniform_planck_fraction
from .recipe import subtract_cutoff
from .solar_source import (build_rayleigh_air, build_rayleigh_per_band,
                           build_solar_source_per_gpoint)

MTCKD_CITATION = ("E.J. Mlawer et al., The inclusion of the MT_CKD water vapor continuum "
                  "model in the HITRAN molecular spectroscopic database, J. Quant. "
                  "Spectrosc. Radiat. Transfer 306, 108645 (2023)")


# ---------------------------------------------------------------------------
# numba threads and provenance
# ---------------------------------------------------------------------------

def set_numba_threads(requested=None) -> int:
    """Set numba's thread count: ``requested``, or else numba's default
    (``NUMBA_NUM_THREADS``). The line-by-line kernels give the same result on
    any thread count. Returns the count."""
    import numba
    if requested is None:
        requested = numba.config.NUMBA_NUM_THREADS
    numba.set_num_threads(int(requested))
    return numba.get_num_threads()


def _display_path(path: str) -> str:
    rel = os.path.relpath(path)
    return path if rel.startswith("..") else rel


def build_provenance(recipe, out_dir: str, numba_threads: int) -> dict:
    """Global attributes that say how the table was built."""
    with open(recipe.path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    cmd = ["python", "-m", "scripts.spectral", "build", _display_path(recipe.path),
           "--out", _display_path(os.path.abspath(out_dir))]
    return {"build_command": shlex.join(cmd), "recipe": _display_path(recipe.path),
            "recipe_sha256": sha, "numba_threads": int(numba_threads),
            "kappa_engine": "scripts.spectral.data.kappa.kappa_grid (lines.py, lbl.py: "
                            "Voigt, Humlicek W4, two-grid sum; MT_CKD 4.3)"}


def _uses_mtckd(recipe) -> bool:
    return recipe.include_mtckd_continuum and "H2O" in recipe.lines


def resolve_data(recipe):
    """Fetch (or find in the cache) each absorber's HITRAN line file over the
    sampled range widened by its cut-off, and the MT_CKD file if used.

    Returns ``(recipe, attrs)``: the recipe with each line file's sha256
    pinned in its ``LineSettings`` (so every kappa call reads that same file,
    whatever else the cache holds), and the global attributes recording the
    files and the citations. Prints the files and the citations: they head
    the build log (stdout), as SOCRATES's build log carries its citations.
    """
    # Every call's grid, not the one-piece grid: a second piece's last point
    # can lie a rounding error above the one-piece grid's.
    calls = kappa_call_args(recipe)
    lo = min(float(kw["nu_grid"][0]) for kw in calls)
    hi = max(float(kw["nu_grid"][-1]) for kw in calls)
    pinned, attrs = {}, {}
    for g, s in {**recipe.lines, **recipe.minor_lines}.items():
        g_lo, g_hi = lo, hi
        if recipe.stellar_weighted_k and g in recipe.minor_lines:   # its own bands only
            grids = [_line_grid(recipe, b) for b in recipe.minor_gases[g]]
            g_lo = min(x[0] for x in grids if x.size)
            g_hi = max(x[-1] for x in grids if x.size)
        path = hitran.fetch_lines(g, max(0.0, g_lo - s.cutoff_cm1), g_hi + s.cutoff_cm1,
                                  isotopologues=s.isotopologues, sha256=s.sha256)
        side = hitran.provenance(path)
        pinned[g] = s._replace(sha256=side["sha256"])
        iso = s.isotopologues
        attrs.update({
            f"lines_{g}_file": os.path.basename(str(path)),
            f"lines_{g}_sha256": side["sha256"],
            f"lines_{g}_source": str(side.get("source", "?")),
            f"lines_{g}_fetched_utc": str(side.get("fetched_utc", "?")),
            f"lines_{g}_hitran_edition": str(side.get("hitran_edition", "?")),
            f"lines_{g}_hapi_version": str(side.get("hapi_version", "?")),
            f"lines_{g}_nu_range_cm1": f"{side['nu_min']!r}-{side['nu_max']!r}",
            f"lines_{g}_isotopologues": "all" if iso == "all" else ",".join(map(str, iso)),
            f"lines_{g}_cutoff_cm1": float(s.cutoff_cm1),
            f"lines_{g}_line_profile": s.chi_factor or "voigt",
        })
    files = {f"cross_section_{g}": f for g, f in recipe.cross_sections.items()}
    if recipe.stellar_weighted_k:
        files["stellar_spectrum"] = recipe.stellar_file
    for name, f in files.items():
        with open(f, "rb") as fh:
            attrs.update({f"{name}_file": os.path.basename(f),
                          f"{name}_sha256": hashlib.sha256(fh.read()).hexdigest()})
    citations = list(hitran.CITATIONS)
    if _uses_mtckd(recipe):
        mtckd.mtckd_path()          # downloads and checks the pinned sha256 if absent
        attrs.update({"mtckd_file": mtckd.MTCKD_NAME, "mtckd_sha256": mtckd.MTCKD_SHA256,
                      "mtckd_url": mtckd.MTCKD_URL})
        citations.append(MTCKD_CITATION)
    attrs["citation"] = "; ".join(citations)
    print_data_provenance(recipe.name, attrs, citations)
    return dataclasses.replace(
        recipe, lines={g: v for g, v in pinned.items() if g in recipe.lines},
        minor_lines={g: v for g, v in pinned.items() if g in recipe.minor_lines}), attrs


def print_data_provenance(name: str, attrs: dict, citations: list) -> None:
    """The build log's header: each line file and the MT_CKD file with their
    sha256, then the citations."""
    for key in sorted(k for k in attrs if k.startswith("lines_") and k.endswith("_file")):
        g = key[len("lines_"):-len("_file")]
        print(f"[{name}] {g} lines: {attrs[key]} (sha256 {attrs[f'lines_{g}_sha256']}; "
              f"{attrs[f'lines_{g}_source']}, fetched {attrs[f'lines_{g}_fetched_utc']}, "
              f"HITRAN edition {attrs[f'lines_{g}_hitran_edition']}, "
              f"hapi {attrs[f'lines_{g}_hapi_version']})")
    if "mtckd_file" in attrs:
        print(f"[{name}] MT_CKD: {attrs['mtckd_file']} (sha256 {attrs['mtckd_sha256']}; "
              f"{attrs['mtckd_url']})")
    print(f"[{name}] cite:")
    for c in citations:
        print(f"  {c}")


# ---------------------------------------------------------------------------
# kappa
# ---------------------------------------------------------------------------

def nu_grid(nu_min, nu_max, dnu) -> np.ndarray:
    """The uniform grid nu_min, nu_min + dnu, ..., up to nu_max."""
    return np.arange(nu_min, nu_max + dnu / 2, dnu)


def line_settings(recipe, mtckd: bool) -> dict:
    """The recipe's line settings for a kappa call with or without MT_CKD."""
    return {g: s._replace(subtract_cutoff=subtract_cutoff(g, mtckd))
            for g, s in recipe.lines.items()}


def _kwargs(recipe, nu, mtckd: bool, decouple: bool = False) -> dict:
    return dict(
        composition=recipe.composition,
        background_gas=recipe.background_gas,
        T_grid=recipe.T_grid,
        p_grid=recipe.p_grid,
        nu_grid=nu,
        lines=line_settings(recipe, mtckd),
        h2o_vmr_grid=recipe.h2o_vmr_grid,
        co2_vmr_grid=recipe.co2_vmr_grid,
        mtckd=mtckd,
        decouple_continuum=decouple,
    )


def sample_range(recipe) -> tuple[float, float]:
    """The wavenumber range kappa is sampled over."""
    if recipe.kappa_range_cm1 is not None:
        return recipe.kappa_range_cm1
    return recipe.band_edges[0], recipe.band_edges[-1]


def _pieces(recipe) -> list[np.ndarray]:
    """The nu grid of each coupled ``kappa_grid`` call; with a split, the two
    pieces are the grids the Phase 3 builder used."""
    lo, hi = sample_range(recipe)
    dnu = recipe.dnu_cm1
    if recipe.kappa_split_cm1 is None:
        return [nu_grid(lo, hi, dnu)]
    n_lo = int(round((recipe.kappa_split_cm1 - lo) / dnu))
    return [nu_grid(lo, lo + (n_lo - 1) * dnu, dnu), nu_grid(lo + n_lo * dnu, hi, dnu)]


def kappa_call_args(recipe) -> list[dict]:
    """Keyword arguments of every ``kappa_grid`` call ``build`` makes, in order:
    one per piece; with ``decouple_continuum``, one call that returns the lines
    (CO2 axis if any) and, apart, the MT_CKD continuum (no CO2 axis); with
    ``stellar_weighted_k``, one per band that ``lines_to_cm1`` reaches."""
    if recipe.stellar_weighted_k:
        grids = [_line_grid(recipe, b) for b in range(recipe.n_band)]
        calls = [_kwargs(recipe, nu, recipe.include_mtckd_continuum) for nu in grids if nu.size]
        for kw in calls:
            kw["dtype"] = np.dtype(recipe.kappa_dtype)
        return calls
    if recipe.decouple_continuum:
        nu = nu_grid(recipe.band_edges[0], recipe.band_edges[-1], recipe.dnu_cm1)
        kw = _kwargs(recipe, nu, True, decouple=True)
        if recipe.kappa_dtype != "float64":     # held as float32 (memory)
            kw["dtype"] = np.dtype(recipe.kappa_dtype)
        return [kw]
    return [_kwargs(recipe, nu, recipe.include_mtckd_continuum) for nu in _pieces(recipe)]


def _band_grid(recipe, b) -> np.ndarray:
    """Band ``b``'s wavenumbers: its lower edge, + dnu, ..., below its upper edge."""
    lo, hi = recipe.band_edges[b], recipe.band_edges[b + 1]
    nu = nu_grid(lo, hi, recipe.dnu_cm1)
    return nu[nu < hi - 1e-6 * recipe.dnu_cm1]


def _line_grid(recipe, b) -> np.ndarray:
    """The part of ``_band_grid`` that lines and continuum are sampled on."""
    nu = _band_grid(recipe, b)
    return nu if recipe.lines_to_cm1 is None else nu[nu <= recipe.lines_to_cm1]


def _stellar_weight(recipe, nu) -> np.ndarray:
    sun = load_stellar_spectrum(recipe.stellar_file)
    return np.interp(nu, sun["wavenumber"], sun["irradiance"])


def fit_bands_stellar(recipe):
    """The main k-distribution, band by band, g counting sunlight.

    Returns ``(k, weights)`` as ``kappa_to_k_coeffs`` does: k
    (nT, nP[, nX[, nC]], nband, ngpt), zero in bands above ``lines_to_cm1``.
    """
    splits = band_splits(recipe.g_split, recipe.n_band)
    calls = iter(kappa_call_args(recipe))
    ks, ws = [], []
    shape = (len(recipe.T_grid), len(recipe.p_grid)) + tuple(
        len(x) for x in (recipe.h2o_vmr_grid, recipe.co2_vmr_grid) if x is not None)
    for b in range(recipe.n_band):
        nu, n = _band_grid(recipe, b), _line_grid(recipe, b).size
        print(f"[{recipe.name}] band {b + 1}/{recipe.n_band}: {nu.size} wavenumbers, "
              f"{n} with lines", flush=True)
        kappa = np.zeros(shape + (nu.size if n else 1,), dtype=recipe.kappa_dtype)
        if n:
            kw = next(calls)
            kappa[..., :n] = add_cia(recipe, kappa_grid(**kw), kw["nu_grid"])
        else:
            nu = nu[:1]
        k, w = kappa_to_k_coeffs(kappa, nu, recipe.band_edges[b:b + 2], recipe.ngpt,
                                 split=splits[b], weight=_stellar_weight(recipe, nu))
        ks.append(k)
        ws.append(w)
    return np.concatenate(ks, axis=-2), np.concatenate(ws, axis=0)


def add_cia(recipe, kappa, nu):
    """Add the recipe's CIA (independent of X_H2O), broadcast over extra axes."""
    if not recipe.cia:
        return kappa
    print(f"[{recipe.name}] adding {len(recipe.cia)} CIA pair(s)")
    bg = recipe.background_gas
    for c in recipe.cia:
        kappa_cia = cia_kappa_on_grid(
            c.file, pair=c.pair, vmr_a=c.vmr[0], vmr_b=c.vmr[1],
            background_gas=bg,
            absorbers={**recipe.composition, bg: 1.0 - sum(recipe.composition.values())},
            T_grid=recipe.T_grid, p_grid=recipe.p_grid, nu_grid=nu,
        )
        # kappa_cia is (nT, nP, nNu)
        extra = kappa.ndim - 3
        kappa = kappa + kappa_cia[(slice(None), slice(None)) + (None,) * extra]
    return kappa


def sample_kappa(recipe, out=None):
    """Coupled kappa over ``sample_range(recipe)``, CIA added, as
    ``recipe.kappa_dtype``. Returns ``(kappa, nu_grid)``; kappa is
    (nT, nP[, nX[, nC]], nNu).

    ``out``, if given, is an array of that shape and dtype (e.g. an
    ``np.lib.format.open_memmap``) that each piece is written into as soon as
    it is sampled, so only one piece is held in memory; it is returned as
    kappa.
    """
    calls = kappa_call_args(recipe)
    lo, hi = sample_range(recipe)
    nu = nu_grid(lo, hi, recipe.dnu_cm1)
    print(f"[{recipe.name}] sampling kappa on (nT={len(recipe.T_grid)}, "
          f"nP={len(recipe.p_grid)}, nNu={len(nu)}) {lo:g}-{hi:g} cm^-1"
          + (f" in {len(calls)} pieces" if len(calls) > 1 else ""), flush=True)
    dtype = np.dtype(recipe.kappa_dtype)
    if out is not None and (out.dtype != dtype or out.shape[-1] != len(nu)):
        raise ValueError(f"out must be {dtype} with {len(nu)} wavenumbers, "
                         f"got {out.dtype} {out.shape}")
    if len(calls) == 1 and out is None:
        kappa = add_cia(recipe, kappa_grid(**calls[0]), calls[0]["nu_grid"])
        return (kappa if kappa.dtype == dtype else kappa.astype(dtype)), nu
    i0 = 0
    for kw in calls:
        k = add_cia(recipe, kappa_grid(**kw), kw["nu_grid"])
        if out is None:
            out = np.empty(k.shape[:-1] + (len(nu),), dtype=dtype)
        n = k.shape[-1]
        assert n == len(kw["nu_grid"])
        out[..., i0:i0 + n] = k
        i0 += n
        del k
    assert i0 == len(nu)
    return out, nu


def sample_decoupled(recipe):
    """Line kappa (CIA added) and the band-grey H2O continuum.

    Returns ``(kappa, nu_grid, continuum_band)``; continuum_band is
    (nband, nT, nP, nX), the band mean of the MT_CKD kappa (clipped at zero),
    sampled without the CO2 axis (the continuum does not depend on CO2). Each
    H2O line's value at its cut-off is removed from the lines, as MT_CKD
    counts it, so lines + continuum is the coupled kappa.
    """
    (kw,) = kappa_call_args(recipe)
    nu = kw["nu_grid"]
    print(f"[{recipe.name}] sampling kappa on (nT={len(recipe.T_grid)}, "
          f"nP={len(recipe.p_grid)}, nNu={len(nu)})  [decoupled continuum]", flush=True)
    kappa, kappa_cont = kappa_grid(**kw)
    np.clip(kappa_cont, 0.0, None, out=kappa_cont)
    edges = recipe.band_edges
    nT, nP, nX = len(recipe.T_grid), len(recipe.p_grid), len(recipe.h2o_vmr_grid)
    continuum_band = np.zeros((recipe.n_band, nT, nP, nX))
    for b in range(recipe.n_band):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        continuum_band[b] = kappa_cont[:, :, :, m].mean(axis=-1)
    kappa = add_cia(recipe, kappa, nu)
    return kappa, nu, continuum_band


# A minor gas is sampled at this VMR: small enough that its self-broadening
# does not matter, and its kappa is divided by its mass fraction (m^2 per kg
# of the gas), so the table holds no amount.
MINOR_GAS_SAMPLE_VMR = 1e-6


def sample_minor_gases(recipe):
    """The minor gases' k-distributions, apart from the main k.

    For each gas of ``recipe.minor_gases`` and each of its bands: kappa of the
    gas alone (its lines and its cross-section, if any, in the background gas, at
    ``MINOR_GAS_SAMPLE_VMR``) on the table's (T, p) nodes over the band, per
    kg of the gas, sorted and read at the table's g nodes. Bands without the
    gas hold zero.

    Returns ``(names, k, mask)``: k (nminor, nband, ngpt, nT, nP), mask
    (nminor, nband) int8; or None if the recipe has no minor gases.
    """
    if not recipe.minor_gases:
        return None
    edges = recipe.band_edges
    nu = nu_grid(edges[0], edges[-1], recipe.dnu_cm1)
    splits = band_splits(recipe.g_split, recipe.n_band)
    names = list(recipe.minor_gases)
    nT, nP = len(recipe.T_grid), len(recipe.p_grid)
    k = np.zeros((len(names), recipe.n_band, recipe.ngpt, nT, nP))
    mask = np.zeros((len(names), recipe.n_band), dtype=np.int8)
    for ig, gas in enumerate(names):
        vmr = {gas: MINOR_GAS_SAMPLE_VMR}
        q = mass_fractions(vmr, recipe.background_gas)[gas]
        for b in recipe.minor_gases[gas]:
            m = (nu >= edges[b]) & (nu < edges[b + 1])
            if recipe.stellar_weighted_k:
                nu_b = _band_grid(recipe, b)
                weight = _stellar_weight(recipe, nu_b)
            else:
                nu_b, weight = nu[m], None
            print(f"[{recipe.name}] minor gas {gas}: band {edges[b]:g}-{edges[b + 1]:g} "
                  f"cm^-1 on (nT={nT}, nP={nP}, nNu={nu_b.size})", flush=True)
            nu_l = _line_grid(recipe, b) if recipe.stellar_weighted_k else nu_b
            kap = np.zeros((nT, nP, nu_b.size))
            if nu_l.size and gas in recipe.minor_lines:
                kap[..., :nu_l.size] = kappa_grid(
                    composition=vmr, background_gas=recipe.background_gas,
                    T_grid=recipe.T_grid, p_grid=recipe.p_grid, nu_grid=nu_l,
                    lines={gas: recipe.minor_lines[gas]}, mtckd=False) / q
            if gas in recipe.cross_sections:
                xsc = CrossSection(recipe.cross_sections[gas])
                for iT, T in enumerate(recipe.T_grid):
                    kap[iT] += per_kg(gas) * xsc(nu_b, T)
            kc, _ = kappa_to_k_coeffs(kap, nu_b, edges[b:b + 2], recipe.ngpt,
                                      split=splits[b], weight=weight)   # (nT, nP, 1, ngpt)
            k[ig, b] = np.moveaxis(kc[:, :, 0, :], -1, 0)
            mask[ig, b] = 1
    return names, k, mask


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def load_stellar_spectrum(path: str) -> dict:
    data = np.load(path)
    return {"wavenumber": np.array(data["wavenumber"]),
            "irradiance": np.array(data["irradiance"])}


def write_table_from_kappa(recipe, kappa, nu, band_edges, ngpt, output_path,
                           solar_band_flux=None, attrs=None, continuum_band=None,
                           minor=None):
    """Fit and write an LW or SW table (``recipe.kind``) from a kappa sample.

    ``band_edges`` must lie within [nu[0], nu[-1] + dnu]; ``recipe`` gives the
    grids, the source attribute and, for sw, the stellar spectrum and Rayleigh.
    ``solar_band_flux`` (nband,) W/m^2, if given (sw only), replaces the
    stellar-spectrum partition: S[b, g] = solar_band_flux[b].
    ``minor``: ``sample_minor_gases``'s ``(names, k, mask)``.
    """
    band_edges = np.asarray(band_edges, dtype=float)
    nu = np.asarray(nu, dtype=float)
    dnu = nu[1] - nu[0] if len(nu) > 1 else 0.0
    tol = 1e-6 * max(dnu, 1e-12)
    if band_edges[0] < nu[0] - tol or band_edges[-1] > nu[-1] + dnu + tol:
        raise ValueError(
            f"band edges {band_edges[0]}-{band_edges[-1]} cm^-1 outside the "
            f"sampled range {nu[0]}-{nu[-1] + dnu} cm^-1")
    if np.any(np.diff(band_edges) <= 0):
        raise ValueError("band edges must be strictly increasing")

    print(f"[{recipe.name}] building k-distribution (ngpt={ngpt})", flush=True)
    k_coeffs, gpt_weights = kappa_to_k_coeffs(kappa, nu, band_edges, ngpt,
                                              split=recipe.g_split)
    write_fitted_table(recipe, k_coeffs, gpt_weights, band_edges, ngpt, output_path,
                       solar_band_flux=solar_band_flux, attrs=attrs,
                       continuum_band=continuum_band, minor=minor)


def write_fitted_table(recipe, k_coeffs, gpt_weights, band_edges, ngpt, output_path,
                       solar_band_flux=None, attrs=None, continuum_band=None, minor=None):
    """Write an LW or SW table from ``kappa_to_k_coeffs``'s ``(k, weights)``;
    the other arguments as in ``write_table_from_kappa``."""
    if recipe.k_interpolation is not None:
        # the runtime's interpolation rule for this table (correlated_k.k_log_tp)
        attrs = {**(attrs or {}), "k_interpolation": recipe.k_interpolation}
    # Add the leading "ngas=1" axis and move (nband, ngpt) after it:
    # (1, nT, nP[, nX[, nC]], nband, ngpt) -> (1, nband, ngpt, nT, nP[, ...])
    k_coeffs = k_coeffs[np.newaxis]
    k_coeffs = np.moveaxis(k_coeffs, (-2, -1), (1, 2))
    log_p_grid = np.log(recipe.p_grid)

    if recipe.kind == "lw":
        planck_T = recipe.T_grid if recipe.planck_T_grid is None else recipe.planck_T_grid
        planck_fraction = build_uniform_planck_fraction(band_edges, ngpt, planck_T)
        # planck_T_grid only when the recipe gives one: other tables are written as before
        extra = {} if recipe.planck_T_grid is None else {"planck_T_grid": recipe.planck_T_grid}
        write_lw_table(
            output_path,
            k_coefficients=k_coeffs,
            gpoint_weights=gpt_weights,
            T_grid=recipe.T_grid,
            log_p_grid=log_p_grid,
            band_edges=band_edges,
            planck_fraction=planck_fraction,
            **extra,
            h2o_vmr_grid=recipe.h2o_vmr_grid,
            co2_vmr_grid=recipe.co2_vmr_grid,
            source=recipe.source_attr,
            continuum_kappa=continuum_band,
            attrs=attrs,
            **({} if minor is None else {"minor_gases": minor}),
        )
    else:
        nband = len(band_edges) - 1
        if solar_band_flux is not None:
            flux = np.asarray(solar_band_flux, dtype=float)
            if flux.shape != (nband,):
                raise ValueError(f"solar_band_flux must have shape ({nband},)")
            solar = np.repeat(flux[:, np.newaxis], ngpt, axis=1)
        else:
            solar = build_solar_source_per_gpoint(
                load_stellar_spectrum(recipe.stellar_file), band_edges, ngpt,
                toa_irradiance=recipe.toa_irradiance_W_m2, tails=recipe.stellar_tails)
        if recipe.rayleigh == "air":
            rayleigh = build_rayleigh_air(load_stellar_spectrum(recipe.stellar_file), band_edges)
        else:
            rayleigh = build_rayleigh_per_band(
                band_edges,
                mean_molar_mass_g=recipe.mean_molar_mass_g,
                refractivity_298K=recipe.rayleigh_refractivity,
            )
        write_sw_table(
            output_path,
            k_coefficients=k_coeffs,
            gpoint_weights=gpt_weights,
            T_grid=recipe.T_grid,
            log_p_grid=log_p_grid,
            band_edges=band_edges,
            solar_source_per_gpoint=solar,
            rayleigh_coefficient=rayleigh,
            h2o_vmr_grid=recipe.h2o_vmr_grid,
            source=recipe.source_attr,
            attrs=attrs,
            **({} if recipe.co2_vmr_grid is None else {"co2_vmr_grid": recipe.co2_vmr_grid}),
            **({} if minor is None else {"minor_gases": minor}),
        )
    print(f"[{recipe.name}] wrote {output_path}  k_coefficients.shape={k_coeffs.shape}",
          flush=True)


def build_table(recipe, output_path: str, attrs=None) -> str:
    """Sample kappa and write the recipe's table to ``output_path``."""
    if recipe.stellar_weighted_k:
        k, weights = fit_bands_stellar(recipe)
        write_fitted_table(recipe, k, weights, recipe.band_edges, recipe.ngpt, output_path,
                           attrs=attrs, minor=sample_minor_gases(recipe))
        return output_path
    if recipe.decouple_continuum:
        kappa, nu, continuum_band = sample_decoupled(recipe)
    else:
        (kappa, nu), continuum_band = sample_kappa(recipe), None
    minor = sample_minor_gases(recipe)
    write_table_from_kappa(recipe, kappa, nu, recipe.band_edges, recipe.ngpt,
                           output_path, attrs=attrs, continuum_band=continuum_band,
                           minor=minor)
    return output_path


def add_minor_gases(recipe, table_path: str, output_path: str, attrs=None) -> str:
    """Write ``table_path`` with ``recipe``'s minor gases added, to ``output_path``.

    The table must have the recipe's bands, g-points and (T, p) nodes (it is
    the recipe's table built without minor gases); every array it has is
    copied unchanged. Saves the main k's build when only the minor gases are
    new.
    """
    from scipy.io import netcdf_file

    with netcdf_file(table_path, "r", mmap=False) as nc:
        lim = np.asarray(nc.variables["band_wavenumber_limits"][:], dtype=float)
        T = np.asarray(nc.variables["temperature_grid"][:], dtype=float)
        lp = np.asarray(nc.variables["pressure_grid_log"][:], dtype=float)
        ngpt = nc.dimensions["gpoint"]
    edges = np.concatenate([lim[:, 0], lim[-1:, 1]])
    if (not np.allclose(edges, recipe.band_edges, rtol=1e-6) or ngpt != recipe.ngpt
            or not np.allclose(T, recipe.T_grid, rtol=1e-6)
            or not np.allclose(lp, np.log(recipe.p_grid), rtol=1e-6)):
        raise ValueError(f"{table_path} does not have the bands, g-points and (T, p) "
                         f"nodes of recipe {recipe.path}")
    minor = sample_minor_gases(recipe)
    if minor is None:
        raise ValueError(f"recipe {recipe.path} has no cork.minor_gases")
    append_minor_gases(table_path, output_path, minor, attrs=attrs)
    print(f"[{recipe.name}] wrote {output_path} with minor gases {minor[0]}", flush=True)
    return output_path


def build(recipe, out_dir: str) -> str:
    """Build ``<out_dir>/<recipe.name>.nc``; returns its path."""
    if recipe.unplaced_gases:
        raise ValueError(f"recipe {recipe.path}: {', '.join(recipe.unplaced_gases)} have "
                         "[lines] tables but no place in the table (cork.composition, or "
                         "cork.h2o_vmr_grid and cork.co2_vmr_grid)")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{recipe.name}.nc")
    threads = set_numba_threads(None)
    recipe, data_attrs = resolve_data(recipe)
    attrs = {**build_provenance(recipe, out_dir, threads), **data_attrs}
    return build_table(recipe, path, attrs=attrs)
