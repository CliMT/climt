"""Spike: two-grid Voigt line summation vs brute force (timing + accuracy)."""
import time
import numpy as np
import numba as nb
import xarray as xr
from linepyline import hapi

SQRT_LN2 = np.sqrt(np.log(2.0))
RSQRT_PI = 1.0 / np.sqrt(np.pi)


@nb.njit(cache=True, inline="always")
def humlicek_re(x, y):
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
    r = SQRT_LN2 / aD
    return S * r * RSQRT_PI * humlicek_re(dnu * r, aL * r)


@nb.njit(parallel=True, cache=True)
def brute(nu0, dnu, n, lc, S, aL, aD, cutoff):
    out = np.zeros(n)
    nchunk = 64
    csize = (n + nchunk - 1) // nchunk
    for c in nb.prange(nchunk):
        i0 = c * csize
        i1 = min(n, i0 + csize)
        if i0 >= i1:
            continue
        lo = nu0 + i0 * dnu - cutoff
        hi = nu0 + (i1 - 1) * dnu + cutoff
        j0 = np.searchsorted(lc, lo)
        j1 = np.searchsorted(lc, hi)
        for j in range(j0, j1):
            a = max(i0, int(np.ceil((lc[j] - cutoff - nu0) / dnu)))
            b = min(i1, int(np.floor((lc[j] + cutoff - nu0) / dnu)) + 1)
            for i in range(a, b):
                out[i] += voigt(nu0 + i * dnu - lc[j], S[j], aL[j], aD[j])
    return out


@nb.njit(parallel=True, cache=True)
def twogrid(nu0, dnu, n, m, lc, S, aL, aD, cutoff, wcore):
    """Fine grid nu0 + i*dnu, coarse grid every m fine points.

    Coarse: full profile at coarse nodes within cutoff.  Fine: in the core
    window (aligned to coarse nodes) add profile minus the linear interpolant
    of the coarse samples, so the sum equals the exact profile in the core
    and the interpolated profile in the wings.  Chunks own disjoint ranges.
    """
    dc = m * dnu
    nc = (n - 1) // m + 2
    coarse = np.zeros(nc)
    fine = np.zeros(n)
    nchunk = 64
    # coarse pass (chunks over coarse nodes)
    cs = (nc + nchunk - 1) // nchunk
    for c in nb.prange(nchunk):
        k0 = c * cs
        k1 = min(nc, k0 + cs)
        if k0 >= k1:
            continue
        j0 = np.searchsorted(lc, nu0 + k0 * dc - cutoff)
        j1 = np.searchsorted(lc, nu0 + (k1 - 1) * dc + cutoff)
        for j in range(j0, j1):
            a = max(k0, int(np.ceil((lc[j] - cutoff - nu0) / dc)))
            b = min(k1, int(np.floor((lc[j] + cutoff - nu0) / dc)) + 1)
            for k in range(a, b):
                coarse[k] += voigt(nu0 + k * dc - lc[j], S[j], aL[j], aD[j])
    # fine residual pass (chunks over fine points)
    fs = (n + nchunk - 1) // nchunk
    for c in nb.prange(nchunk):
        i0 = c * fs
        i1 = min(n, i0 + fs)
        if i0 >= i1:
            continue
        j0 = np.searchsorted(lc, nu0 + i0 * dnu - wcore - 2 * dc)
        j1 = np.searchsorted(lc, nu0 + (i1 - 1) * dnu + wcore + 2 * dc)
        for j in range(j0, j1):
            klo = int(np.floor((lc[j] - wcore - nu0) / dc))
            khi = int(np.ceil((lc[j] + wcore - nu0) / dc))
            for k in range(klo, khi):
                va = voigt(nu0 + k * dc - lc[j], S[j], aL[j], aD[j])
                vb = voigt(nu0 + (k + 1) * dc - lc[j], S[j], aL[j], aD[j])
                ia = max(i0, k * m)
                ib = min(i1, (k + 1) * m)
                for i in range(ia, ib):
                    f = (i - k * m) / m
                    fine[i] += voigt(nu0 + i * dnu - lc[j], S[j], aL[j], aD[j]) - (va + f * (vb - va))
    out = np.empty(n)
    for i in nb.prange(n):
        k = i // m
        f = (i - k * m) / m
        out[i] = coarse[k] + f * (coarse[k + 1] - coarse[k]) + fine[i]
    return out


def lines(mol, numin, numax, T, p, gf):
    D = "/Users/joymonteiro/miniconda3/envs/linepyline/lib/python3.12/site-packages/linepyline/HITRAN/HITRAN2024/netcdf"
    ds = xr.open_dataset(f"{D}/{mol}_hitran_line_data.nc").sel(nu_l=slice(numin, numax))
    nu = ds.nu_l.values
    mid = ds.molec_id.values
    iso = ds.local_iso_id.values
    Q = np.array([hapi.partitionSum(int(a), int(b), T) / hapi.partitionSum(int(a), int(b), 296.0)
                  for a, b in zip(mid, iso)])
    mass = np.array([hapi.molecularMass(int(a), int(b)) for a, b in zip(mid, iso)])
    c2 = 1.4387769
    S = ds.sw.values / Q * np.exp(-c2 * ds.elower.values * (1 / T - 1 / 296.0)) * \
        (1 - np.exp(-c2 * nu / T)) / (1 - np.exp(-c2 * nu / 296.0))
    S = S * 1e-4 * 6.02214076e23 / (mass * 1e-3) / ds.sw.values.size * ds.sw.values.size
    aL = ((1 - gf) * ds.gamma_air.values + gf * ds.gamma_self.values) * (p / 101325.0) * (296.0 / T) ** ds.n_air.values
    aD = nu / 2.99792458e10 * np.sqrt(2 * np.log(2) * 8.314462618 * T / (mass * 1e-3))
    o = np.argsort(nu)
    return nu[o], S[o], aL[o], aD[o]


if __name__ == "__main__":
    import sys
    mol, b0, b1, cut, p, T, gf = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), \
        float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
    dnu = 1e-3
    lc, S, aL, aD = lines(mol, b0 - cut, b1 + cut, T, p, gf)
    n = int(round((b1 - b0) / dnu))
    print(f"{mol} lines={len(lc)} grid={n} p={p} T={T}")
    t0 = time.time(); twogrid(b0, dnu, 200, 25, lc[:10], S[:10], aL[:10], aD[:10], cut, 0.5); brute(b0, dnu, 200, lc[:10], S[:10], aL[:10], aD[:10], cut)
    print("compile", time.time() - t0)
    for m, wc in [(25, 0.5), (50, 1.0), (100, 2.0)]:
        t0 = time.time(); k2 = twogrid(b0, dnu, n, m, lc, S, aL, aD, cut, wc); t2 = time.time() - t0
        print(f"twogrid m={m} wcore={wc}: {t2:.2f}s")
        if m == 25:
            kk = k2
    if len(sys.argv) > 8:
        t0 = time.time(); kb = brute(b0, dnu, n, lc, S, aL, aD, cut); tb = time.time() - t0
        rel = np.abs(kk - kb) / np.maximum(kb, 1e-30)
        print(f"brute: {tb:.2f}s; rel err median {np.median(rel):.2e} p99 {np.percentile(rel, 99):.2e} max {rel.max():.2e}")
        # transmission-weighted check: band mean exp(-k u) for a few u
        for u in [1e-3, 1e-1, 10, 1e3]:
            print(f"  u={u:g}: Tbrute={np.mean(np.exp(-kb*u)):.6f} Ttwo={np.mean(np.exp(-kk*u)):.6f}")
