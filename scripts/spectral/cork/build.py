"""Build a CORK correlated-k table from a ``format = "cork"`` recipe.

``build(recipe, out_dir)`` writes ``<out_dir>/<recipe.name>.nc``:

1. sample the mass absorption coefficient kappa(T, p[, X_H2O[, X_CO2]], nu)
   with linepyline (``sample_kappa_grid``) over the bands (or
   ``kappa_range_cm1``), on ``dnu_cm1``, in one call or in two pieces
   (``kappa_split_cm1``); add the recipe's CIA pairs;
   with ``decouple_continuum``, sample the lines and, apart from them, the
   H2O MT_CKD continuum, stored band-grey;
2. fit ``ngpt`` Gauss-Legendre g-points per band (``kappa_to_k_coeffs``);
3. write the table with uniform Planck fractions (lw), or the stellar
   source per g-point and Rayleigh coefficients (sw).

This is the old driver ``scripts/generate_cork_tables_linepyline.py``
(``build_table``, ``sample_kappa``, ``write_table_from_kappa``) with its
scenario registry replaced by recipes; the Phase 3 options (sampling range,
float32 kappa, two pieces) come from ``scripts/experiments/socrates_phase3/
build_tables.py``. ``tests/spectral/cork/test_cork_front_end.py`` checks that
both make the same ``sample_kappa_grid`` and table-writer calls.

``kappa_call_args(recipe)`` lists the keyword arguments of every
``sample_kappa_grid`` call the build makes, in order; the build makes exactly
those calls.

Reproducibility: linepyline's numba line kernels lose updates on more than one
thread unless the installed linepyline has the race fix
(rodrigo-caballero/linepyline#1), so the build runs numba on one thread unless
it does. Each table records the command, the recipe's sha256, the linepyline
version, which fixes it has and the thread count as global attributes.
"""
from __future__ import annotations

import hashlib
import os
import shlex

import numpy as np

from .cia import cia_kappa_on_grid
from .k_distribution import kappa_to_k_coeffs
from .kappa_sampling import sample_kappa_grid
from .netcdf_writer import write_lw_table, write_sw_table
from .planck_fraction import build_uniform_planck_fraction
from .solar_source import build_rayleigh_per_band, build_solar_source_per_gpoint


# ---------------------------------------------------------------------------
# numba threads and provenance
# ---------------------------------------------------------------------------

def linepyline_fixes() -> dict:
    """Which known kernel defects the installed linepyline has fixed.

    race_fixed: the numba line kernels split the grid, not the lines, between
        threads (rodrigo-caballero/linepyline#1), so results do not depend on
        the thread count.
    edge_weight_fixed: the binned kernel weights lines beyond the ends of the
        grid correctly.
    """
    from linepyline import heavy_lifting_numba as hln
    return {"race_fixed": hasattr(hln, "lines_by_window"),
            "edge_weight_fixed": hasattr(hln, "edge_weight")}


def set_numba_threads(requested=None) -> int:
    """Set numba's thread count: ``requested``, or else numba's default if the
    installed linepyline has the race fix and 1 if not. Returns the count."""
    import numba
    if requested is None:
        requested = (numba.config.NUMBA_NUM_THREADS
                     if linepyline_fixes()["race_fixed"] else 1)
        if requested == 1:
            print("linepyline's numba kernels have the thread race: running "
                  "numba on one thread")
    numba.set_num_threads(int(requested))
    return numba.get_num_threads()


def linepyline_provenance() -> dict:
    from importlib.metadata import version
    fixes = linepyline_fixes()
    return {"linepyline_version": version("linepyline"),
            "linepyline_race_fixed": str(fixes["race_fixed"]).lower(),
            "linepyline_edge_weight_fixed": str(fixes["edge_weight_fixed"]).lower()}


def _display_path(path: str) -> str:
    rel = os.path.relpath(path)
    return path if rel.startswith("..") else rel


def build_provenance(recipe, out_dir: str, numba_threads: int) -> dict:
    """Global attributes that let a table be rebuilt exactly."""
    with open(recipe.path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    cmd = ["python", "-m", "scripts.spectral", "build", _display_path(recipe.path),
           "--out", _display_path(os.path.abspath(out_dir))]
    return {"build_command": shlex.join(cmd), "recipe": _display_path(recipe.path),
            "recipe_sha256": sha, **linepyline_provenance(),
            "numba_threads": int(numba_threads)}


# ---------------------------------------------------------------------------
# kappa
# ---------------------------------------------------------------------------

def nu_grid(nu_min, nu_max, dnu) -> np.ndarray:
    """The uniform grid nu_min, nu_min + dnu, ..., up to nu_max."""
    return np.arange(nu_min, nu_max + dnu / 2, dnu)


def _kwargs(recipe, nu, continuum: bool, with_co2: bool) -> dict:
    return dict(
        background_gas=recipe.background_gas,
        absorbers=recipe.composition,
        h2o_vmr_grid=recipe.h2o_vmr_grid,
        co2_vmr_grid=(recipe.co2_vmr_grid if with_co2 else None),
        T_grid=recipe.T_grid,
        p_grid=recipe.p_grid,
        nu_grid=nu,
        line_shape=recipe.line_shape,
        binning=recipe.binning,
        include_mtckd_continuum=continuum,
    )


def sample_range(recipe) -> tuple[float, float]:
    """The wavenumber range kappa is sampled over."""
    if recipe.kappa_range_cm1 is not None:
        return recipe.kappa_range_cm1
    return recipe.band_edges[0], recipe.band_edges[-1]


def _pieces(recipe) -> list[np.ndarray]:
    """The nu grid of each coupled ``sample_kappa_grid`` call; with a split,
    the two pieces are the grids the Phase 3 builder used."""
    lo, hi = sample_range(recipe)
    dnu = recipe.dnu_cm1
    if recipe.kappa_split_cm1 is None:
        return [nu_grid(lo, hi, dnu)]
    n_lo = int(round((recipe.kappa_split_cm1 - lo) / dnu))
    return [nu_grid(lo, lo + (n_lo - 1) * dnu, dnu), nu_grid(lo + n_lo * dnu, hi, dnu)]


def kappa_call_args(recipe) -> list[dict]:
    """Keyword arguments of every ``sample_kappa_grid`` call ``build`` makes,
    in order."""
    with_co2 = recipe.co2_vmr_grid is not None
    if recipe.decouple_continuum:
        nu = nu_grid(recipe.band_edges[0], recipe.band_edges[-1], recipe.dnu_cm1)
        return [_kwargs(recipe, nu, False, with_co2),     # lines (CO2 axis if any)
                _kwargs(recipe, nu, False, False),        # continuum: lines only ...
                _kwargs(recipe, nu, True, False)]         # ... and lines + MT_CKD
    return [_kwargs(recipe, nu, recipe.include_mtckd_continuum, with_co2)
            for nu in _pieces(recipe)]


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
        kappa = add_cia(recipe, sample_kappa_grid(**calls[0]), calls[0]["nu_grid"])
        return (kappa if kappa.dtype == dtype else kappa.astype(dtype)), nu
    i0 = 0
    for kw in calls:
        k = add_cia(recipe, sample_kappa_grid(**kw), kw["nu_grid"])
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
    (nband, nT, nP, nX), the band mean of (lines + MT_CKD) - lines, clipped at
    zero, sampled without the CO2 axis (the continuum does not depend on CO2).
    """
    lines_kw, cont_lines_kw, cont_total_kw = kappa_call_args(recipe)
    nu = lines_kw["nu_grid"]
    print(f"[{recipe.name}] sampling kappa on (nT={len(recipe.T_grid)}, "
          f"nP={len(recipe.p_grid)}, nNu={len(nu)})  [decoupled continuum]", flush=True)
    kappa = sample_kappa_grid(**lines_kw)
    cont_lines = sample_kappa_grid(**cont_lines_kw)
    cont_total = sample_kappa_grid(**cont_total_kw)
    kappa_cont = cont_total - cont_lines
    np.clip(kappa_cont, 0.0, None, out=kappa_cont)
    edges = recipe.band_edges
    nT, nP, nX = len(recipe.T_grid), len(recipe.p_grid), len(recipe.h2o_vmr_grid)
    continuum_band = np.zeros((recipe.n_band, nT, nP, nX))
    for b in range(recipe.n_band):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        continuum_band[b] = kappa_cont[:, :, :, m].mean(axis=-1)
    kappa = add_cia(recipe, kappa, nu)
    return kappa, nu, continuum_band


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def load_stellar_spectrum(path: str) -> dict:
    data = np.load(path)
    return {"wavenumber": np.array(data["wavenumber"]),
            "irradiance": np.array(data["irradiance"])}


def write_table_from_kappa(recipe, kappa, nu, band_edges, ngpt, output_path,
                           solar_band_flux=None, attrs=None, continuum_band=None):
    """Fit and write an LW or SW table (``recipe.kind``) from a kappa sample.

    ``band_edges`` must lie within [nu[0], nu[-1] + dnu]; ``recipe`` gives the
    grids, the source attribute and, for sw, the stellar spectrum and Rayleigh.
    ``solar_band_flux`` (nband,) W/m^2, if given (sw only), replaces the
    stellar-spectrum partition: S[b, g] = solar_band_flux[b].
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
    k_coeffs, gpt_weights = kappa_to_k_coeffs(kappa, nu, band_edges, ngpt)
    # Add the leading "ngas=1" axis and move (nband, ngpt) after it:
    # (1, nT, nP[, nX[, nC]], nband, ngpt) -> (1, nband, ngpt, nT, nP[, ...])
    k_coeffs = k_coeffs[np.newaxis]
    k_coeffs = np.moveaxis(k_coeffs, (-2, -1), (1, 2))
    log_p_grid = np.log(recipe.p_grid)

    if recipe.kind == "lw":
        planck_fraction = build_uniform_planck_fraction(band_edges, ngpt, recipe.T_grid)
        write_lw_table(
            output_path,
            k_coefficients=k_coeffs,
            gpoint_weights=gpt_weights,
            T_grid=recipe.T_grid,
            log_p_grid=log_p_grid,
            band_edges=band_edges,
            planck_fraction=planck_fraction,
            h2o_vmr_grid=recipe.h2o_vmr_grid,
            co2_vmr_grid=recipe.co2_vmr_grid,
            source=recipe.source_attr,
            continuum_kappa=continuum_band,
            attrs=attrs,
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
                toa_irradiance=recipe.toa_irradiance_W_m2)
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
        )
    print(f"[{recipe.name}] wrote {output_path}  k_coefficients.shape={k_coeffs.shape}",
          flush=True)


def build_table(recipe, output_path: str, attrs=None) -> str:
    """Sample kappa and write the recipe's table to ``output_path``."""
    if recipe.decouple_continuum:
        kappa, nu, continuum_band = sample_decoupled(recipe)
    else:
        (kappa, nu), continuum_band = sample_kappa(recipe), None
    write_table_from_kappa(recipe, kappa, nu, recipe.band_edges, recipe.ngpt,
                           output_path, attrs=attrs, continuum_band=continuum_band)
    return output_path


def build(recipe, out_dir: str) -> str:
    """Build ``<out_dir>/<recipe.name>.nc``; returns its path."""
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{recipe.name}.nc")
    threads = set_numba_threads(None)
    return build_table(recipe, path, attrs=build_provenance(recipe, out_dir, threads))
