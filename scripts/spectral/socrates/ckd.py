"""Correlated-k core: a port of SOCRATES ``Ccorr_k`` (``src/correlated_k``).

It turns monochromatic k(nu; p, T[, gas fraction]) into SOCRATES k-terms:

1. ``tau1_rank``: rank each wavenumber by the pressure at which the optical
   depth from the top reaches 1 for the maximum path (the "rank2" ranking,
   ``corr_k_single.f90:1146-1201``);
2. ``mapping_weights``: the Planck (or stellar) weight at the temperature of
   that tau = 1 level, normalised per pressure (``corr_k_single.f90:1314-1338``);
3. ``set_g_points``: g-interval boundaries in equal steps of log k, adding
   intervals until the weighted RMS transmission error is below ``tol``
   (``set_g_point_90.f90``);
4. ``optimal_k``: the k that best fits the band transmission over 20 paths,
   by Newton iteration (``optimal_k.f90``);
5. ``fit_band`` / ``fit_band_continuum``: the lookup tables, one k per
   g-interval for every (p, T[, gf]) or T, with k re-sorted at each point
   (``ck_fit_k``, ``corr_k_single.f90:2418-2477``).

Only the tolerance fit (``IP_ck_tol``, ``Ccorr_k -t``) with one pressure bin is
ported: no pressure-binned ranking (``-b``), no fixed number of terms (``-n``),
no line-absorption weighting of continua (``-cw``), no instrument response.

Units: k in m2 kg-1 (lines) or m5 kg-2 (continua), max_path in the matching
column unit (kg m-2 or kg2 m-5), pressure in Pa, wavenumber in cm-1. The grid
spacing ``dnu`` cancels in every weight ratio; it is carried so that a continuum
that reuses a line fit can check that both use the same grid.

Memory: spectra are requested one at a time through callables; nothing holds
more than a few arrays of the band's length.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from typing import Callable, NamedTuple

import numpy as np

# ck_parm_acf.f90
N_PATH_KOPT = 20            # n_path_kopt_default
NP_KOPT_MAX_ITER = 100      # np_kopt_max_iter
UMIN_KOPT = 1.0e-9          # umin_kopt_default (kg m-2)
UMAX_FACTOR = 10.0          # umax_kopt = max_path * 10 (corr_k_single.f90:1362)

_EPS = np.finfo(float).eps      # Fortran EPSILON(1.0_RealK), RealK = double
_TINY = np.finfo(float).tiny    # Fortran TINY(1.0_RealK)

# A continuum's tau = 1 rank uses a pressure only as a scale that cancels
# (k_eff = max_p**2 / (max_path * rank**2) = k); any positive value works.
_P_CONTINUUM = 1.0e5


class GPoints(NamedTuple):
    """g-intervals of a band. Interval ``j`` holds sorted points ``ig[j]:ig[j+1]``
    (``ig`` is Fortran's ``ig(0:n_k)``: ``ig[0] = 0``, ``ig[-1] = n_nu``)."""
    ig: np.ndarray
    w_k: np.ndarray
    k_opt: np.ndarray
    error: float

    @property
    def n_k(self) -> int:
        return int(self.w_k.size)


@dataclass
class BandFit:
    """k-terms of one gas in one band.

    ``k_ref`` is the k_opt of each g-interval for the tau = 1 effective k (what
    ``write_fit_90`` puts in block 5); ``lookup[n_k, n_pt, n_gf]`` is k in
    m2 kg-1 on the file's (p, T) pairs and gas fractions; ``errors[n_pt, n_gf]``
    is the weighted RMS transmission error of each lookup fit; ``g_error`` is the
    error of the g-point fit; ``n_nu`` is the number of kept wavenumbers.
    """
    n_k: int
    w_k: np.ndarray
    ig: np.ndarray
    dnu: float
    k_ref: np.ndarray
    lookup: np.ndarray
    errors: np.ndarray
    g_error: float
    n_nu: int


@dataclass
class ContFit:
    """k-terms of one generalised continuum in one band.

    As ``BandFit``, with ``lookup[n_k, n_t]`` in m5 kg-2 on the continuum's
    temperatures and ``errors[n_t]``. ``reused`` is True when ``ig`` and ``w_k``
    come from a line fit (``Ccorr_k -lw``).
    """
    n_k: int
    w_k: np.ndarray
    ig: np.ndarray
    dnu: float
    k_ref: np.ndarray
    lookup: np.ndarray
    errors: np.ndarray
    g_error: float
    n_nu: int
    reused: bool = False


# ---------------------------------------------------------------------------
# optimal_k.f90
# ---------------------------------------------------------------------------

def _paths(k_min: float, k_max: float, tol: float, max_path: float) -> np.ndarray | None:
    """The 20 log-spaced absorber paths of ``optimal_k.f90:113-131``, with
    ``umax_kopt = 10 max_path`` and ``umin_kopt = 1e-9`` (corr_k_single.f90:1362-1363).
    None when ``umin > umax`` (weak absorption: grey is optimal)."""
    umax = UMAX_FACTOR * max_path
    if k_min > 0.0:
        umax = min(umax, -math.log(tol) / k_min)
    umin = UMIN_KOPT
    if k_max > 0.0:
        umin = max(umin, -math.log(1.0 - tol) / k_max)
    if umin > umax:
        return None
    i = np.arange(N_PATH_KOPT, dtype=float)
    return umin * np.exp(i * math.log(umax / umin) / (N_PATH_KOPT - 1))


def _band_transmission(k: np.ndarray, w: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Weighted transmission sum(w exp(-k u)) / sum(w) on each path
    (optimal_k.f90:150-156; nu_inc cancels). One path at a time: O(n) memory."""
    sw = w.sum()
    return np.array([np.dot(w, np.exp(-k * ui)) for ui in u]) / sw


def optimal_k(k: np.ndarray, w: np.ndarray, tol: float, max_path: float,
              k_mean: float | None = None) -> tuple[float, float]:
    """Optimal grey k for monochromatic ``k`` with weights ``w``: port of
    ``optimal_k.f90``.

    Minimises the RMS difference between exp(-k_opt u) and the weighted band
    transmission over 20 log-spaced paths u between
    ``umin = max(1e-9, -log(1-tol)/k_max)`` and ``umax = min(10 max_path,
    -log(tol)/k_min)`` (optimal_k.f90:113-131; corr_k_single.f90:1362-1363,
    2388-2393). Newton iteration from ``min(k)`` with the safeguards of
    optimal_k.f90:160-247: halve k when a step would make it negative or when
    the second derivative is negative; halve the step when it changes sign and
    converges slowly; restart once from ``k_mean`` (the weighted mean) after
    101 iterations or an ill-conditioned step. Returns ``(k_opt, rms_error)``.

    Departure: if ``sum(w) == 0`` (weights underflowed) uniform weights are used,
    where Fortran would divide by zero.
    """
    k = np.asarray(k, dtype=float)
    w = np.asarray(w, dtype=float)
    if k.size == 0:
        raise ValueError("optimal_k needs at least one wavenumber")
    if not w.sum() > 0.0:
        w = np.ones_like(k)
    if k_mean is None:
        k_mean = float(np.dot(k, w) / w.sum())
    k_min, k_max = float(k.min()), float(k.max())

    u = _paths(k_min, k_max, tol, max_path)
    if u is None:
        return k_mean, 0.0                             # optimal_k.f90:122-126
    trans_exact = _band_transmission(k, w, u)
    return _newton(u, trans_exact, k_min, k_mean, tol)


def _newton(u, trans_exact, k_start, k_mean, tol):
    """Newton-Raphson loop of optimal_k.f90:160-247."""
    n = float(u.size)
    u2 = u * u
    k_opt = k_start
    it = 0
    retried = False                 # Fortran ierr == i_warning
    dk = 0.0
    while True:
        exku = np.exp(-k_opt * u)
        diff = exku - trans_exact
        error = math.sqrt(float(np.dot(diff, diff)) / n)
        d1 = (2.0 / n) * float(-np.dot(u * exku, diff))
        d2 = (2.0 / n) * float(np.dot(u2 * exku, 2.0 * exku - trans_exact))
        ratio = abs(d1 / d2) if d2 != 0.0 else math.inf

        if ((error < tol and it > NP_KOPT_MAX_ITER) or abs(d1) < 2048.0 * _EPS
                or ratio < _EPS):
            return k_opt, error
        if it > NP_KOPT_MAX_ITER:
            if not retried:
                it, k_opt, retried = 0, k_mean, True
                continue
            raise RuntimeError(
                "optimal_k: failure to converge in Newton-Raphson iteration "
                f"(k_mean={k_mean:.6e}, error={error:.3e}, tol={tol:.1e})")
        if abs(d2) > _EPS:
            it += 1
            if d2 > 0.0:
                k_prime = k_opt - d1 / d2
                if k_prime < 0.0:
                    k_opt *= 0.5
                    dk = -k_opt
                elif it > 1 and dk * d1 / d2 > 0.0 and abs(2.0 * d1) > abs(dk * d2):
                    dk = -d1 / (2.0 * d2)
                    k_opt += dk
                else:
                    dk = k_prime - k_opt
                    k_opt = k_prime
            else:
                # Concave approach to the large-k asymptote: back off.
                k_opt *= 0.5
                dk = -k_opt
        else:
            if not retried:
                it, k_opt, retried = 0, k_mean, True
                continue
            warnings.warn("optimal_k: ill-conditioned division in Newton-Raphson "
                          "iteration; using the weighted mean k", RuntimeWarning)
            return k_mean, 0.0


# ---------------------------------------------------------------------------
# set_g_point_90.f90
# ---------------------------------------------------------------------------

def _fit_intervals(k_sorted, w_sorted, ig, tol, max_path):
    """optimal_k on each interval ``ig[j]:ig[j+1]`` of sorted k (set_g_point_90.f90:
    246-264, ck_fit_k corr_k_single.f90:2446-2462). Returns ``(k_opt, w_k, error)``
    with ``w_k`` the weight fraction of each interval and ``error`` the RMS of the
    interval errors weighted by ``w_k`` (set_g_point_90.f90:261)."""
    n_k = len(ig) - 1
    integ = w_sorted.sum()
    if not integ > 0.0:
        w_sorted = np.ones_like(k_sorted)
        integ = float(k_sorted.size)
    k_opt = np.empty(n_k)
    w_k = np.empty(n_k)
    err2 = 0.0
    for j in range(n_k):
        a, b = int(ig[j]), int(ig[j + 1])
        ks, ws = k_sorted[a:b], w_sorted[a:b]
        integ_k = ws.sum()
        k_mean = float(np.dot(ks, ws) / integ_k) if integ_k > 0.0 else float(ks.mean())
        w_k[j] = integ_k / integ
        k_opt[j], err = optimal_k(ks, ws, tol, max_path, k_mean=k_mean)
        err2 += w_k[j] * err * err
    return k_opt, w_k, math.sqrt(err2)


def _divisions(k_sorted: np.ndarray, n_div: int, dlogk: float) -> np.ndarray:
    """``ig`` for ``n_div`` equal steps of log k below ``k_max`` (set_g_point_90.f90:
    207-243). Division j (1-based) holds the points with k above the previous
    boundary and ``k <= k_max / exp((n_div - j) dlogk / n_div)``; the last one
    takes the rest. The binary chop is a ``searchsorted``; empty divisions are
    dropped, as Fortran's ``n_k`` only advances past non-empty ones."""
    j = np.arange(1, n_div + 1)
    ktop = k_sorted[-1] / np.exp((n_div - j) * (dlogk / n_div))
    ends = np.searchsorted(k_sorted, ktop, side="right")
    ends[-1] = k_sorted.size
    return np.unique(np.r_[0, ends])


def set_g_points(k_sorted: np.ndarray, w_sorted: np.ndarray, tol: float,
                 max_path: float, nd_k_term: int = 64) -> GPoints:
    """g-intervals for ascending ``k_sorted`` with weights ``w_sorted``: port of
    ``set_g_point_90.f90`` for ``IP_ck_tol``.

    Intervals are equal steps in log k from ``k_max`` down to ``k_min`` or, if
    smaller k exist, ``k_max_grey = 0.5 sqrt(tol) / max_path``; all k below the
    lowest boundary (zeros included) fall in the first interval. Starting from
    one interval, the number of divisions grows by one until the error
    ``sqrt(sum_j w_j err_j**2)`` is below ``tol``, or until ``nd_k_term`` terms
    (warning). Empty divisions are dropped, so ``n_k`` may be fewer than the
    divisions (set_g_point_90.f90:207-243).

    If ``log(k_max / k_low) < eps`` (``k_max <= k_max_grey``, a constant k, or a
    transparent band) one grey term is returned with ``w_k = [1]``.
    Departure: Fortran then still runs its trial loop and would split further if
    that grey term missed ``tol``; we stop at one term, as the brief requires.
    """
    k = np.asarray(k_sorted, dtype=float)
    w = np.asarray(w_sorted, dtype=float)
    n = k.size
    if n == 0 or w.shape != k.shape:
        raise ValueError("k_sorted and w_sorted must be non-empty and the same shape")
    if np.any(np.diff(k) < 0.0):
        raise ValueError("k_sorted must be ascending")

    k_max_grey = 0.5 * math.sqrt(tol) / max_path              # set_g_point_90.f90:172
    k_hi = float(k[-1])
    k_lo = float(k[0]) if k_max_grey < k[0] else k_max_grey
    dlogk = math.log(k_hi / k_lo) if k_hi > 0.0 else -math.inf

    if dlogk < _EPS:                                          # set_g_point_90.f90:185-192
        ig = np.array([0, n])
        k_opt, _, err = _fit_intervals(k, w, ig, tol, max_path)
        return GPoints(ig, np.array([1.0]), k_opt, err)

    n_div = 1
    while True:
        ig = _divisions(k, n_div, dlogk)
        k_opt, w_k, err = _fit_intervals(k, w, ig, tol, max_path)
        if err < tol:
            break
        if w_k.size > nd_k_term - 1:
            warnings.warn("set_g_points: too many terms are required for a fit to "
                          f"the requested accuracy (n_k={w_k.size}, error={err:.3e})",
                          RuntimeWarning)
            break
        n_div += 1
    return GPoints(ig, w_k, k_opt, err)


# ---------------------------------------------------------------------------
# Ranking and mapping (corr_k_single.f90:1146-1338)
# ---------------------------------------------------------------------------

def tau1_rank(k_ref, p_ref: np.ndarray, max_path: float,
              continuum: bool = False) -> np.ndarray:
    """The "rank2" pressure: where the optical depth from the top reaches 1 for
    the maximum path; -1 where k = 0 (corr_k_single.f90:1146-1201).

    ``k_ref`` is an array ``[n_p, n_nu]`` or a callable ``ip -> k[n_nu]`` giving
    k at the reference (median) temperature of each pressure ``p_ref[ip]``
    (strictly ascending, top to bottom). Spectra are requested one at a time,
    top down, and no deeper than needed, so memory is O(n_nu).

    Lines: integrate ``sum_i k(p_i) (p_i - p_{i-1})`` (p_0 = 0) down from the top
    until it exceeds ``max_p / max_path``; the crossing is placed linearly in the
    layer with that layer's k, and extrapolated below the bottom level if the
    column never reaches tau = 1. ``k_eff = max_p / (max_path p_tau1)``.
    Continua (k independent of p): ``p_tau1 = max_p / sqrt(max_path k)`` from
    the first level; ``k_eff = max_p**2 / (max_path p_tau1**2)``.
    A rank is -1 when k at the level where the search stops is below TINY.
    """
    p = np.asarray(p_ref, dtype=float)
    if p.ndim != 1 or p.size == 0 or np.any(np.diff(p) <= 0.0):
        raise ValueError("p_ref must be strictly ascending (top to bottom)")
    get = k_ref if callable(k_ref) else (lambda i: k_ref[i])
    n_p = p.size
    max_p = float(p[-1])

    k = np.asarray(get(0), dtype=float)
    rank = np.full(k.shape, -1.0)
    if continuum:
        pos = k >= _TINY
        rank[pos] = max_p / np.sqrt(max_path * k[pos])
        return rank

    target = max_p / max_path
    cum = k * p[0]
    stop = (cum > target) | (n_p == 1)
    _place(rank, stop, k, np.broadcast_to(target, k.shape), 0.0)
    done = stop
    for i in range(1, n_p):
        if done.all():
            break
        k = np.asarray(get(i), dtype=float)
        work = cum + k * (p[i] - p[i - 1])
        stop = ~done & ((work > target) | (i == n_p - 1))
        _place(rank, stop, k, target - cum, p[i - 1])
        done = done | stop
        cum = work
    return rank


def _place(rank, stop, k, remaining, p_above):
    """Where ``stop``: rank = remaining / k + p_above, or -1 where k < TINY
    (corr_k_single.f90:1174-1178, 1186-1192)."""
    idx = np.flatnonzero(stop)
    if idx.size == 0:
        return
    ks = k[idx]
    pos = ks >= _TINY
    rank[idx] = np.where(pos, remaining[idx] / np.where(pos, ks, 1.0) + p_above, -1.0)


def k_effective(rank: np.ndarray, max_p: float, max_path: float,
                continuum: bool = False) -> np.ndarray:
    """k for which tau = 1 at the rank pressure; 0 where rank is -1
    (corr_k_single.f90:1282-1295)."""
    rank = np.asarray(rank, dtype=float)
    out = np.zeros(rank.shape)
    pos = rank >= _TINY
    if continuum:
        out[pos] = max_p ** 2 / (max_path * rank[pos] ** 2)
    else:
        out[pos] = max_p / (max_path * rank[pos])
    return out


def mapping_weights(rank: np.ndarray, nu: np.ndarray,
                    weight_fn: Callable[[np.ndarray, float], np.ndarray],
                    t_ref_profile: np.ndarray, p_ref: np.ndarray) -> np.ndarray:
    """Weight of each wavenumber for the g-point fit (corr_k_single.f90:1314-1338).

    Each point takes ``weight_fn(nu, T)`` at the reference temperature of the
    level nearest its rank in log p (first such level on a tie, as MINLOC), or
    of the bottom level where the rank is -1, divided by the sum of that weight
    over the band. Memory O(n_nu): one temperature at a time.
    """
    rank = np.asarray(rank, dtype=float)
    nu = np.asarray(nu, dtype=float)
    t_ref = np.asarray(t_ref_profile, dtype=float)
    ln_p = np.log(np.asarray(p_ref, dtype=float))
    n_p = ln_p.size
    if t_ref.size != n_p:
        raise ValueError("t_ref_profile and p_ref must have the same length")

    level = np.full(rank.shape, n_p - 1, dtype=np.intp)
    pos = rank >= _TINY
    if n_p > 1 and pos.any():
        x = np.log(rank[pos])
        j = np.clip(np.searchsorted(ln_p, x), 1, n_p - 1)
        upper_closer = np.abs(ln_p[j] - x) < np.abs(x - ln_p[j - 1])
        level[pos] = np.where(upper_closer, j, j - 1)

    w = np.zeros(rank.shape)
    for ip in np.unique(level):
        wt = np.asarray(weight_fn(nu, float(t_ref[ip])), dtype=float)
        total = wt.sum()
        sel = level == ip
        if total > 0.0:
            w[sel] = wt[sel] / total
    return w


# ---------------------------------------------------------------------------
# Streaming band fits
# ---------------------------------------------------------------------------

def _kept(arr, n_full, keep, what):
    a = np.asarray(arr, dtype=float)
    if a.shape != (n_full,):
        raise ValueError(f"{what} must return an array over nu (shape ({n_full},)), "
                         f"got {a.shape}")
    return a if keep is None else a[keep]


def _keep_mask(nu, keep):
    if keep is None:
        return None
    keep = np.asarray(keep, dtype=bool)
    if keep.shape != nu.shape:
        raise ValueError("keep must have the shape of nu")
    if keep.all():
        return None
    if not keep.any():
        raise ValueError("keep excludes every wavenumber of the band")
    return keep


def _lookup_fit(k, w, ig, tol, max_path):
    """ck_fit_k (corr_k_single.f90:2418-2477) with one pressure bin: re-sort k
    over the band, then one optimal k per g-interval."""
    order = np.argsort(k, kind="stable")
    k_opt, _, err = _fit_intervals(k[order], w[order], ig, tol, max_path)
    return k_opt, err


def fit_band(k_of_pt: Callable[[int, int], np.ndarray], n_pt: int, n_gf: int,
             ref_spectra_of_p: Callable[[int, int], np.ndarray],
             p_ref: np.ndarray, t_ref_of_p, nu: np.ndarray, dnu: float,
             keep: np.ndarray | None,
             weight_at_T: Callable[[float], np.ndarray], tol: float,
             max_path: float, *, t_pt: np.ndarray, nd_k_term: int = 64) -> BandFit:
    """Fit the k-terms and lookup table of one gas in one band, streaming spectra.

    - ``k_of_pt(ipt, igf)``: k (m2 kg-1) over ``nu`` at lookup pair ``ipt`` and
      gas-fraction index ``igf``; each pair is requested once.
    - ``ref_spectra_of_p(ip, igf)``: k over ``nu`` at ``p_ref[ip]`` and its
      reference (median) temperature ``t_ref_of_p[ip]``; called with
      ``igf = n_gf // 2`` (Fortran ``n_gas_frac/2+1``, corr_k_single.f90:1143),
      i.e. gf = 1 for fractions {0, 1}. ``p_ref`` is strictly ascending.
    - ``t_ref_of_p``: array (or callable ``ip -> T``) of reference temperatures.
    - ``t_pt``: temperature of each lookup pair, for the Planck weight of its
      fit (corr_k_single.f90:1440-1444).
    - ``keep``: False at wavenumbers excluded from the band (``bands.band_grid``);
      they drop out of the ranking, the weights and every fit. None keeps all.
    - ``weight_at_T(T)``: Planck or stellar weight over ``nu`` (T-independent
      for a stellar weight).

    Steps: tau = 1 ranking at the reference spectra, mapping weights,
    ``set_g_points`` on the sorted effective k (corr_k_single.f90:1138-1392),
    then for each (p, T, gf) a re-sort and ``optimal_k`` per g-interval
    (corr_k_single.f90:1438-1497).
    """
    nu = np.asarray(nu, dtype=float)
    n_full = nu.size
    keep = _keep_mask(nu, keep)
    nu_k = nu if keep is None else nu[keep]
    p_ref = np.asarray(p_ref, dtype=float)
    n_p = p_ref.size
    t_ref = (np.array([float(t_ref_of_p(i)) for i in range(n_p)])
             if callable(t_ref_of_p) else np.asarray(t_ref_of_p, dtype=float))
    t_pt = np.asarray(t_pt, dtype=float)
    if t_pt.shape != (n_pt,):
        raise ValueError(f"t_pt must have shape ({n_pt},)")
    igf_ref = n_gf // 2

    rank = tau1_rank(lambda ip: _kept(ref_spectra_of_p(ip, igf_ref), n_full, keep,
                                      "ref_spectra_of_p"), p_ref, max_path)
    w_map = mapping_weights(rank, nu_k,
                            lambda _nu, T: _kept(weight_at_T(T), n_full, keep,
                                                 "weight_at_T"),
                            t_ref, p_ref)
    k_eff = k_effective(rank, p_ref[-1], max_path)
    del rank
    order = np.argsort(k_eff, kind="stable")
    gp = set_g_points(k_eff[order], w_map[order], tol, max_path, nd_k_term)
    del k_eff, w_map, order

    lookup = np.empty((gp.n_k, n_pt, n_gf))
    errors = np.empty((n_pt, n_gf))
    for ipt in range(n_pt):
        w = _kept(weight_at_T(float(t_pt[ipt])), n_full, keep, "weight_at_T")
        for igf in range(n_gf):
            k = _kept(k_of_pt(ipt, igf), n_full, keep, "k_of_pt")
            lookup[:, ipt, igf], errors[ipt, igf] = _lookup_fit(k, w, gp.ig, tol,
                                                                max_path)
    return BandFit(n_k=gp.n_k, w_k=gp.w_k, ig=gp.ig, dnu=float(dnu), k_ref=gp.k_opt,
                   lookup=lookup, errors=errors, g_error=gp.error, n_nu=nu_k.size)


def fit_band_continuum(k_of_t: Callable[[int], np.ndarray], n_t: int,
                       t: np.ndarray, nu: np.ndarray, dnu: float,
                       keep: np.ndarray | None,
                       weight_at_T: Callable[[float], np.ndarray], tol: float,
                       max_path: float, *, reuse: BandFit | None = None,
                       nd_k_term: int = 64) -> ContFit:
    """Fit the k-terms and T lookup table of one generalised continuum in one band
    (``Ccorr_k -ct``; k in m5 kg-2, ``max_path`` in kg2 m-5).

    - ``k_of_t(it)``: continuum k over ``nu`` at temperature ``t[it]``.
    - The reference spectrum is ``it = n_t // 2`` (Fortran
      ``index_pt_ref(1) = 1 + n_t/2``, corr_k_single.f90:719-722); with one
      pressure the tau = 1 effective k is that spectrum itself and the mapping
      weight is ``weight_at_T(t[n_t // 2])``.
    - ``reuse`` (``Ccorr_k -lw``, ``l_load_wgt``): keep the line fit's ``ig``
      and ``w_k``; the grid must match (``dnu`` and number of kept points),
      otherwise ``ValueError``. As in Fortran (input_wgt_band_cdf only loads
      ``ig``, ``w_k`` and the pressure-bin map, not ``map``), the continuum k is
      re-sorted over the whole band, which is the single pressure bin, at every
      temperature (``ck_fit_k``, corr_k_single.f90:2422-2431) and cut at the
      line's ``ig``. Without ``reuse``, ``set_g_points`` chooses the intervals.
    """
    nu = np.asarray(nu, dtype=float)
    n_full = nu.size
    keep = _keep_mask(nu, keep)
    nu_k = nu if keep is None else nu[keep]
    t = np.asarray(t, dtype=float)
    if t.shape != (n_t,):
        raise ValueError(f"t must have shape ({n_t},)")
    if reuse is not None:
        if not math.isclose(float(dnu), float(reuse.dnu), rel_tol=1e-9, abs_tol=0.0):
            raise ValueError(f"continuum dnu {dnu} differs from the reused line fit's "
                             f"dnu {reuse.dnu}; reuse needs the same fine grid")
        if nu_k.size != reuse.n_nu:
            raise ValueError(f"continuum band has {nu_k.size} wavenumbers, the reused "
                             f"line fit {reuse.n_nu}; reuse needs the same fine grid")

    it_ref = n_t // 2
    p = np.array([_P_CONTINUUM])
    k_ref_spec = _kept(k_of_t(it_ref), n_full, keep, "k_of_t")
    rank = tau1_rank(k_ref_spec[None, :], p, max_path, continuum=True)
    w_map = mapping_weights(rank, nu_k,
                            lambda _nu, T: _kept(weight_at_T(T), n_full, keep,
                                                 "weight_at_T"),
                            t[it_ref:it_ref + 1], p)
    k_eff = k_effective(rank, p[-1], max_path, continuum=True)
    del rank, k_ref_spec
    order = np.argsort(k_eff, kind="stable")
    if reuse is None:
        gp = set_g_points(k_eff[order], w_map[order], tol, max_path, nd_k_term)
        ig, w_k, k_ref, g_error = gp.ig, gp.w_k, gp.k_opt, gp.error
    else:
        # calc_k_opt_ref (corr_k_single.f90:2341-2368) with the loaded ig, w_k.
        ig, w_k = np.asarray(reuse.ig).copy(), np.asarray(reuse.w_k).copy()
        k_ref, _, g_error = _fit_intervals(k_eff[order], w_map[order], ig, tol,
                                           max_path)
    del k_eff, w_map, order

    n_k = w_k.size
    lookup = np.empty((n_k, n_t))
    errors = np.empty(n_t)
    for it in range(n_t):
        w = _kept(weight_at_T(float(t[it])), n_full, keep, "weight_at_T")
        k = _kept(k_of_t(it), n_full, keep, "k_of_t")
        lookup[:, it], errors[it] = _lookup_fit(k, w, ig, tol, max_path)
    return ContFit(n_k=n_k, w_k=w_k, ig=ig, dnu=float(dnu), k_ref=k_ref,
                   lookup=lookup, errors=errors, g_error=g_error, n_nu=nu_k.size,
                   reused=reuse is not None)
