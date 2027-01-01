"""Monochromatic line absorption k(ν) on a uniform wavenumber grid.

Each line contributes, as ``corr_k_single.f90`` (``calc_line_abs_int``) does::

    line_value(Δν) = 0                                   if |Δν| > cutoff
                   = (voigt(Δν) − k_at_cutoff) · χ(Δν)   otherwise

with ``k_at_cutoff = voigt(cutoff)`` when ``subtract_cutoff`` (Ccorr_k ``-k``,
CKD continuum) and 0 otherwise, and χ the optional CO₂ sub-Lorentzian factor
of Perrin & Hartmann (1989) (``line_prof_corr_mod.f90``). The Voigt profile is
Humlicek's W4 algorithm, as ``voigt_profile.f90``.

Two-grid summation (default). The grid is ``ν_i = nu0 + i·dnu``; every
``coarse_factor``-th point is a coarse node.

1. Coarse pass: every line's ``line_value`` at every coarse node.
2. Fine pass: inside each line's core window, at every fine point, the line's
   ``line_value`` minus the linear interpolant of its two enclosing coarse-node
   values. The same correction is made on the few coarse intervals around
   ``±cutoff``, where ``line_value`` steps to 0 (or, with ``subtract_cutoff``,
   has a kink): interpolating across the step would smear the line past its
   cut-off.
3. k = linear interpolant of the coarse sums + fine residuals.

So k is the exact sum inside each line's core window and at its cut-off edges,
and the interpolated sum in the smooth wings between them. Both passes call the
same ``line_value``, so the residual is exactly the error of interpolating that
line, also where the window reaches past the cut-off. The core half-width of
line j is ``min(cutoff, max(core_halfwidth, 30·(α_L,j + α_D,j)))``, widened to
coarse nodes.

The loops are chunked by wavenumber: each chunk owns a disjoint range of the
output and sums its lines in line order, so the result is race-free and
bit-identical from run to run, whatever the number of threads. Numba's
workqueue layer gives each thread one contiguous block of loop indices, and
lines bunch in wavenumber (CO2 near 2350 cm⁻¹ fills one part of 2020-3000
cm⁻¹), so loop index t runs chunk (t·CHUNK_STRIDE) mod N_CHUNK: each thread's
block is spread over the whole range.

Units: wavenumbers and widths in cm⁻¹, line intensities in m² kg⁻¹ cm⁻¹,
k in m² kg⁻¹.
"""
from __future__ import annotations

import numba as nb
import numpy as np

CITATIONS = [
    "J. Humlicek, Optimized computation of the Voigt and complex probability "
    "functions, J. Quant. Spectrosc. Radiat. Transfer 27, 437-444 (1982)",
    "M.Y. Perrin and J.M. Hartmann, Temperature-dependent measurements and modeling of "
    "absorption by CO2-N2 mixtures in the far line-wings of the 4.3 um CO2 band, "
    "J. Quant. Spectrosc. Radiat. Transfer 42, 311-317 (1989)",
]
SQRT_LN2 = float(np.sqrt(np.log(2.0)))
RSQRT_PI = float(1.0 / np.sqrt(np.pi))
N_CHUNK = 256
CHUNK_STRIDE = 97   # odd, so t -> (t*CHUNK_STRIDE) % N_CHUNK visits every chunk once

CHI_NONE = 0
CHI_CO2_PH1989 = 1
CHI_FACTORS = {None: CHI_NONE, "co2_perrin_hartmann_1989": CHI_CO2_PH1989}


@nb.njit(cache=True, inline="always")
def _humlicek_re(x, y):
    t = complex(y, -x)
    s1 = abs(x) + y
    s2 = 0.195 * abs(x) - 0.176
    if s1 >= 15.0:
        z = (t * 0.5641896) / (0.5 + t * t)
    elif s1 >= 5.5:
        u = t * t
        z = (t * (1.410474 + u * 0.5641896)) / (0.75 + (u * (3.0 + u)))
    elif y >= s2:
        z = (16.4955 + t * (20.20933 + t * (11.96482 + t * (3.778987 + t * 0.5642236)))) / \
            (16.4955 + t * (38.82363 + t * (39.27121 + t * (21.69274 + t * (6.699398 + t)))))
    else:
        u = t * t
        z = np.exp(u) - (t * (36183.31 - u * (3321.9905 - u * (1540.787 - u * (219.0313 - u * (
            35.76683 - u * (1.320522 - u * 0.56419))))))) / \
            (32066.6 - u * (24322.84 - u * (9022.228 - u * (2186.181 - u * (
                364.2191 - u * (61.57037 - u * (1.841439 - u)))))))
    return z.real


@nb.njit(cache=True, inline="always")
def voigt(dnu, S, aL, aD):
    """Voigt profile × S at distance ``dnu`` from the centre (HWHMs aL, aD)."""
    r = SQRT_LN2 / aD
    return S * r * RSQRT_PI * _humlicek_re(dnu * r, aL * r)


def ph1989_b(alpha, beta, epsilon, T):
    """B factor of Perrin & Hartmann (1989), T clamped to 190–800 K."""
    t = min(800.0, max(190.0, T))
    return alpha + beta * np.exp(-epsilon * t)


def ph1989_coefficients(T: float):
    """(b_co2[3], b_n2[3]) at temperature T, as ``set_line_prof_corr_cnst``."""
    b_co2 = np.array([ph1989_b(0.0888, -0.16, 0.0041, T),
                      ph1989_b(0.0, 0.0526, 0.00152, T),
                      ph1989_b(0.0232, 0.0, 0.0, T)])
    b_n2 = np.array([ph1989_b(0.416, -0.354, 0.00386, T),
                     ph1989_b(0.00167, 0.0421, 0.00248, T),
                     ph1989_b(0.02, 0.0, 0.0, T)])
    return b_co2, b_n2


@nb.njit(cache=True, inline="always")
def chi_ph1989(dnu, a_air, a_self, b_co2, b_n2):
    """CO₂ χ factor at ``dnu`` cm⁻¹ from the centre: the N₂- and CO₂-broadened
    factors weighted by the air and self Lorentz widths (``line_prof_corr``)."""
    d = abs(dnu)
    if d < 3.0:
        c_air = 1.0
    elif d < 10.0:
        c_air = np.exp(-b_n2[0] * (d - 3.0))
    elif d < 70.0:
        c_air = np.exp(-b_n2[0] * 7.0 - b_n2[1] * (d - 10.0))
    else:
        c_air = np.exp(-b_n2[0] * 7.0 - b_n2[1] * 60.0 - b_n2[2] * (d - 70.0))
    if d < 3.0:
        c_self = 1.0
    elif d < 30.0:
        c_self = np.exp(-b_co2[0] * (d - 3.0))
    elif d < 120.0:
        c_self = np.exp(-b_co2[0] * 27.0 - b_co2[1] * (d - 30.0))
    else:
        c_self = np.exp(-b_co2[0] * 27.0 - b_co2[1] * 90.0 - b_co2[2] * (d - 120.0))
    a = a_air + a_self
    if a <= 0.0:
        return 1.0
    return (a_air * c_air + a_self * c_self) / a


@nb.njit(cache=True, inline="always")
def _line_value(d, j, S, aL, aD, a_air, a_self, kcut, cutoff, ichi, b_co2, b_n2):
    """Contribution of line j at distance d; the one kernel every pass calls."""
    if abs(d) > cutoff:
        return 0.0
    v = voigt(d, S[j], aL[j], aD[j]) - kcut[j]
    if ichi == CHI_CO2_PH1989:
        v *= chi_ph1989(d, a_air[j], a_self[j], b_co2, b_n2)
    return v


@nb.njit(cache=True)
def _voigt_at(d, S, aL, aD):
    out = np.empty(S.size)
    for j in range(S.size):
        out[j] = voigt(d, S[j], aL[j], aD[j])
    return out


@nb.njit(parallel=True, cache=True)
def _brute(nu0, dnu, n, lc, S, aL, aD, a_air, a_self, kcut, cutoff, ichi, b_co2, b_n2, keep):
    out = np.zeros(n)
    cs = (n + N_CHUNK - 1) // N_CHUNK
    for t in nb.prange(N_CHUNK):
        c = (np.int64(t) * CHUNK_STRIDE) % N_CHUNK
        i0 = c * cs
        i1 = min(n, i0 + cs)
        if i0 >= i1:
            continue
        j0 = np.searchsorted(lc, nu0 + i0 * dnu - cutoff - dnu)
        j1 = np.searchsorted(lc, nu0 + (i1 - 1) * dnu + cutoff + dnu, side="right")
        for j in range(j0, j1):
            a = max(i0, int(np.floor((lc[j] - cutoff - nu0) / dnu)) - 1)
            b = min(i1, int(np.ceil((lc[j] + cutoff - nu0) / dnu)) + 2)
            for i in range(a, b):
                if keep[i]:
                    out[i] += _line_value(nu0 + i * dnu - lc[j], j, S, aL, aD, a_air, a_self,
                                          kcut, cutoff, ichi, b_co2, b_n2)
    return out


@nb.njit(parallel=True, cache=True)
def _twogrid(nu0, dnu, n, m, lc, S, aL, aD, a_air, a_self, kcut, wcore, cutoff,
             ichi, b_co2, b_n2, keep, node_needed):
    dc = m * dnu
    nc = (n - 1) // m + 2
    coarse = np.zeros(nc)
    fine = np.zeros(n)

    # 1. Coarse pass, chunked over coarse nodes. Node k sits at fine index k*m.
    cs = (nc + N_CHUNK - 1) // N_CHUNK
    for t in nb.prange(N_CHUNK):
        c = (np.int64(t) * CHUNK_STRIDE) % N_CHUNK
        k0 = c * cs
        k1 = min(nc, k0 + cs)
        if k0 >= k1:
            continue
        j0 = np.searchsorted(lc, nu0 + k0 * dc - cutoff - dc)
        j1 = np.searchsorted(lc, nu0 + (k1 - 1) * dc + cutoff + dc, side="right")
        for j in range(j0, j1):
            a = max(k0, int(np.floor((lc[j] - cutoff - nu0) / dc)) - 1)
            b = min(k1, int(np.ceil((lc[j] + cutoff - nu0) / dc)) + 2)
            for k in range(a, b):
                if node_needed[k]:
                    coarse[k] += _line_value(nu0 + (k * m) * dnu - lc[j], j, S, aL, aD,
                                             a_air, a_self, kcut, cutoff, ichi, b_co2, b_n2)

    # 2. Fine residual pass, chunked over fine points. Each line is corrected
    #    on three disjoint runs of coarse intervals: its core window, and the
    #    intervals around −cutoff and +cutoff where line_value is not smooth
    #    (a step, or a kink with subtract_cutoff), so linear interpolation
    #    across it would smear the line past its cut-off. The search radius
    #    covers the cut-off edges plus their rounding to coarse nodes.
    radius = cutoff + 3.0 * dc
    fs = (n + N_CHUNK - 1) // N_CHUNK
    for t in nb.prange(N_CHUNK):
        c = (np.int64(t) * CHUNK_STRIDE) % N_CHUNK
        i0 = c * fs
        i1 = min(n, i0 + fs)
        if i0 >= i1:
            continue
        kmin = i0 // m
        kmax = (i1 - 1) // m + 1
        j0 = np.searchsorted(lc, nu0 + i0 * dnu - radius)
        j1 = np.searchsorted(lc, nu0 + (i1 - 1) * dnu + radius, side="right")
        for j in range(j0, j1):
            klo = int(np.floor((lc[j] - wcore[j] - nu0) / dc))
            khi = int(np.ceil((lc[j] + wcore[j] - nu0) / dc))
            e_lo = int(np.floor((lc[j] - cutoff - nu0) / dc))
            e_hi = int(np.floor((lc[j] + cutoff - nu0) / dc))
            for seg in range(3):
                if seg == 0:    # interval(s) around −cutoff, below the core
                    ka, kb = e_lo - 1, min(e_lo + 2, klo)
                elif seg == 1:  # core window
                    ka, kb = klo, khi
                else:           # interval(s) around +cutoff, above the core
                    ka, kb = max(e_hi - 1, khi), e_hi + 2
                ka = max(ka, kmin)
                kb = min(kb, kmax)
                for k in range(ka, kb):
                    va = _line_value(nu0 + (k * m) * dnu - lc[j], j, S, aL, aD,
                                     a_air, a_self, kcut, cutoff, ichi, b_co2, b_n2)
                    vb = _line_value(nu0 + ((k + 1) * m) * dnu - lc[j], j, S, aL, aD,
                                     a_air, a_self, kcut, cutoff, ichi, b_co2, b_n2)
                    ia = max(i0, k * m)
                    ib = min(i1, (k + 1) * m)
                    for i in range(ia, ib):
                        if keep[i]:
                            f = (i - k * m) / m
                            fine[i] += _line_value(nu0 + i * dnu - lc[j], j, S, aL, aD,
                                                   a_air, a_self, kcut, cutoff, ichi,
                                                   b_co2, b_n2) - (va + f * (vb - va))

    # 3. Interpolated coarse sum plus fine residual.
    out = np.zeros(n)
    for i in nb.prange(n):
        if keep[i]:
            k = i // m
            f = (i - k * m) / m
            out[i] = coarse[k] + f * (coarse[k + 1] - coarse[k]) + fine[i]
    return out


def absorption(nu0: float, dnu: float, n: int, adjusted: tuple, cutoff: float, *,
               profile: str = "voigt", chi_factor: str | None = None,
               subtract_cutoff: bool = False, T: float, coarse_factor: int = 20,
               core_halfwidth: float = 0.5, brute: bool = False,
               mask: np.ndarray | None = None) -> np.ndarray:
    """Line absorption coefficient (m² kg⁻¹) at ``nu0 + i·dnu``, i = 0..n−1 (cm⁻¹).

    ``adjusted`` is the tuple from ``lines.adjust_lines``: (centre, S_adj,
    α_L, α_L,air, α_L,self, α_D), centres sorted. ``T`` (K) sets the χ-factor
    constants. ``mask`` (bool, length n) selects the points to compute
    (band exclusions); the others are returned as 0. ``brute=True`` sums every
    line at every fine point within the cut-off, for validation.
    ``subtract_cutoff`` (Ccorr_k ``-k``): SOCRATES applies it to H2O only
    (corr_k_single.f90:1032, ``l_ckd_cutoff .AND. i_gas == IP_H2O``), so
    ``build.py`` passes True for H2O only.
    """
    if profile != "voigt":
        raise ValueError(f"unsupported line profile {profile!r} (only 'voigt')")
    if chi_factor not in CHI_FACTORS:
        raise ValueError(f"unknown chi_factor {chi_factor!r}; use one of {list(CHI_FACTORS)}")
    ichi = CHI_FACTORS[chi_factor]
    n = int(n)
    m = int(coarse_factor)
    if n < 1 or m < 1 or dnu <= 0.0 or cutoff <= 0.0:
        raise ValueError("need n >= 1, coarse_factor >= 1, dnu > 0 and cutoff > 0")

    lc, S, aL, a_air, a_self, aD = (np.ascontiguousarray(a, dtype=np.float64)
                                    for a in adjusted)
    if lc.size > 1 and np.any(np.diff(lc) < 0.0):
        raise ValueError("line centres must be sorted")
    if mask is None:
        keep = np.ones(n, dtype=np.bool_)
    else:
        keep = np.ascontiguousarray(mask, dtype=np.bool_)
        if keep.shape != (n,):
            raise ValueError(f"mask must have shape ({n},), got {keep.shape}")
    b_co2, b_n2 = ph1989_coefficients(T)
    kcut = _voigt_at(float(cutoff), S, aL, aD) if subtract_cutoff else np.zeros(lc.size)

    if brute:
        return _brute(float(nu0), float(dnu), n, lc, S, aL, aD, a_air, a_self, kcut,
                      float(cutoff), ichi, b_co2, b_n2, keep)

    wcore = np.minimum(float(cutoff), np.maximum(float(core_halfwidth), 30.0 * (aL + aD)))
    # A coarse node is needed if either interval it bounds holds a kept point.
    nc = (n - 1) // m + 2
    interval_kept = np.zeros(nc - 1, dtype=np.bool_)
    interval_kept[: (n + m - 1) // m] = np.logical_or.reduceat(keep, np.arange(0, n, m))
    node_needed = np.zeros(nc, dtype=np.bool_)
    node_needed[:-1] |= interval_kept
    node_needed[1:] |= interval_kept
    return _twogrid(float(nu0), float(dnu), n, m, lc, S, aL, aD, a_air, a_self, kcut,
                    wcore, float(cutoff), ichi, b_co2, b_n2, keep, node_needed)
