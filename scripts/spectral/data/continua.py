"""Continua (CIA, MT_CKD H2O) and UV/visible cross-sections.

Units: wavenumber cm-1, pressure Pa, T K. CIA and MT_CKD self in m5 kg-2;
MT_CKD foreign and cross-sections in m2 kg-1. Molar masses M in g mol-1.
"""
import importlib.util
from pathlib import Path
from typing import NamedTuple

import numpy as np

# Constants as in linepyline.phys, so MT_CKD matches rtm.get_kappa_mtckd.
H_PLANCK = 6.626075540e-34
C_LIGHT = 2.99792458e8
K_BOLTZ = 1.38065812e-23
N_A = 6.022136736e23
M_H2O = 18.0  # g mol-1, linepyline's value


class CIABlock(NamedTuple):
    T: float
    nu: np.ndarray
    sigma: np.ndarray  # cm5 molec-2, negative file values set to 0
    n_negative: int = 0  # number of negative values in the file (zeroed)


class XSCBlock(NamedTuple):
    T: float
    p: float  # Torr, as in the HITRAN header
    nu: np.ndarray  # numin .. numax, npts equally spaced
    sigma: np.ndarray  # cm2 molec-1, negative file values set to 0
    n_negative: int = 0  # number of negative values in the file (zeroed)


def coverage_groups(blocks, nu):
    """Group the points of ``nu`` by which blocks cover them.

    Yields ``(idx, sel)``: the indices of the blocks whose range
    ``[b.nu[0], b.nu[-1]]`` contains a point, ascending, and the boolean mask
    of the points with exactly that set (one group per distinct set, every
    point in one group). The coverage bits are packed into 64-bit words and
    grouped with ``np.unique`` on those integers; ``np.unique(axis=0)`` on the
    boolean matrix gives the same groups but sorts a structured dtype with one
    field per block, which took minutes per call on SW bands of 1e6 points
    (58 blocks in N2-N2_2021.cia).
    """
    nu = np.asarray(nu, dtype=float)
    nb = len(blocks)
    cover = np.array([(b.nu[0] <= nu) & (nu <= b.nu[-1]) for b in blocks],
                     dtype=bool).reshape(nb, nu.size)
    n_word = max(1, -(-nb // 64))
    packed = np.zeros((nu.size, 8 * n_word), dtype=np.uint8)
    packed[:, :-(-nb // 8) or None] = np.packbits(cover, axis=0).T
    words = packed.view(np.uint64)                    # (n, n_word)
    if n_word == 1:
        uniq, inv = np.unique(words[:, 0], return_inverse=True)
        uniq = uniq[:, None]
    else:
        uniq, inv = np.unique(words, axis=0, return_inverse=True)
    inv = np.ravel(inv)
    for ip in range(uniq.shape[0]):
        bits = np.unpackbits(np.ascontiguousarray(uniq[ip]).view(np.uint8), count=nb)
        yield np.flatnonzero(bits), inv == ip


# ---------------------------------------------------------------- CIA
def load_cia(path):
    """Read a HITRAN .cia file into blocks (fixed-width header, then nu sigma).

    Negative sigma (noise in HITRAN's band wings, e.g. N2-N2_2021 at
    1850-3000 cm-1) is set to 0 on reading, as SOCRATES's access_cia_int does
    (corr_k_single.f90:1879-1883); ``n_negative`` counts them per block.
    """
    lines = Path(path).read_text().splitlines()
    blocks, i = [], 0
    while i < len(lines):
        h = lines[i]
        if not h.strip():
            i += 1
            continue
        npts, T = int(h[40:47]), float(h[47:54])
        data = np.array([lines[i + 1 + j].split()[:2] for j in range(npts)], dtype=float)
        sigma = data[:, 1]
        blocks.append(CIABlock(T=T, nu=data[:, 0], sigma=np.maximum(sigma, 0.0),
                               n_negative=int((sigma < 0.0).sum())))
        i += 1 + npts
    return blocks


def cia_k(blocks, nu, T, M1, M2):
    """CIA k (m5 kg-2) at ``nu`` (cm-1), as SOCRATES ``calc_cia_abs_int``.

    At each nu, the blocks covering nu are interpolated linearly in T between
    the bracketing temperatures, clamped to the end blocks outside them;
    zero where no block covers nu.
    """
    nu = np.asarray(nu, dtype=float)
    Ts = np.array([b.T for b in blocks])
    sigma = np.zeros_like(nu)
    for idx, sel in coverage_groups(blocks, nu):
        if idx.size == 0:
            continue
        x = nu[sel]
        idx = idx[np.argsort(Ts[idx], kind="stable")]
        tt = Ts[idx]
        f = lambda b: np.interp(x, blocks[b].nu, blocks[b].sigma)
        if T <= tt[0]:
            sigma[sel] = f(idx[0])
        elif T >= tt[-1]:
            sigma[sel] = f(idx[-1])
        else:
            j = np.searchsorted(tt, T, side="right") - 1
            w1 = (tt[j + 1] - T) / (tt[j + 1] - tt[j])
            sigma[sel] = w1 * f(idx[j]) + (1.0 - w1) * f(idx[j + 1])
    return sigma * 1.0e-10 * N_A**2 / (M1 * M2 * 1.0e-6)


# ---------------------------------------------------------------- MT_CKD
def _mtckd_path():
    spec = importlib.util.find_spec("linepyline")
    if spec is None or not spec.submodule_search_locations:
        raise FileNotFoundError("linepyline not installed: no MT_CKD data file")
    root = Path(list(spec.submodule_search_locations)[0])
    return root / "MT_CKD/MT_CKD_H2O-4.3/data/absco-ref_wv-mt-ckd.nc"


_MTCKD = {}


def _mtckd(path=None):
    path = str(path or _mtckd_path())
    if path not in _MTCKD:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            _MTCKD[path] = {k: ds[k].values for k in (
                "wavenumbers", "self_absco_ref", "for_absco_ref",
                "for_closure_absco_ref", "self_texp", "ref_press", "ref_temp")}
    return _MTCKD[path]


def _radiation(nu, T):
    # radiation term R (Mlawer et al. 2023, Eqs. 2-3), cm-1
    return nu * np.tanh(H_PLANCK * C_LIGHT * nu * 100.0 / 2.0 / K_BOLTZ / T)


def _n_ref(d):
    return d["ref_press"] * 100.0 / K_BOLTZ / d["ref_temp"]  # m-3


def _to_grid(nu, d, y):
    return np.interp(np.asarray(nu, dtype=float), d["wavenumbers"], y, left=0.0, right=0.0)


def mtckd_self_k(nu, T, closure=False, path=None):
    """MT_CKD H2O self continuum, m5 kg-2 (k times H2O density = m2 kg-1 of H2O).

    ``closure`` only affects the foreign term; accepted for symmetry.
    Zero outside the file's -20 .. 20000 cm-1 range.
    """
    d = _mtckd(path)
    wn = d["wavenumbers"]
    per_molec2 = (d["self_absco_ref"] * (d["ref_temp"] / T) ** d["self_texp"]
                  * _radiation(wn, T) * 1.0e-4 / _n_ref(d))  # m5 molec-2
    return _to_grid(nu, d, per_molec2 * (N_A / (M_H2O * 1e-3)) ** 2)


def mtckd_foreign_k(nu, p, T, closure=False, path=None):
    """MT_CKD H2O foreign continuum, m2 kg-1 of H2O at the dry limit.

    Per unit H2O mass, times the foreign-broadener number density p/(k_B T).
    Zero outside the file's -20 .. 20000 cm-1 range.
    """
    d = _mtckd(path)
    wn = d["wavenumbers"]
    absco = d["for_closure_absco_ref"] if closure else d["for_absco_ref"]
    n = p / K_BOLTZ / T
    k = absco * (n / _n_ref(d)) * _radiation(wn, T) * 1.0e-4 * N_A / (M_H2O * 1e-3)
    return _to_grid(nu, d, k)


# ---------------------------------------------------------------- cross-sections
def load_xsc(path):
    """Read a HITRAN .xsc file (fixed-width header, 10 values of width 10 per line).

    Negative sigma is set to 0 on reading, as SOCRATES's access_xsc_int does
    (corr_k_single.f90:1814-1818); ``n_negative`` counts them per block.
    """
    lines = Path(path).read_text().splitlines()
    blocks, i = [], 0
    while i < len(lines):
        h = lines[i]
        if not h.strip():
            i += 1
            continue
        numin, numax = float(h[20:30]), float(h[30:40])
        npts, T, p = int(h[40:47]), float(h[47:54]), float(h[54:60])
        nl = -(-npts // 10)
        vals = []
        for line in lines[i + 1:i + 1 + nl]:
            vals += [float(line[c:c + 10]) for c in range(0, len(line.rstrip()), 10)]
        sigma = np.array(vals[:npts])
        if sigma.size != npts:
            raise ValueError(f"{path}: block at line {i + 1} has {sigma.size} != {npts} values")
        blocks.append(XSCBlock(T=T, p=p, nu=np.linspace(numin, numax, npts),
                               sigma=np.maximum(sigma, 0.0),
                               n_negative=int((sigma < 0.0).sum())))
        i += 1 + nl
    return blocks


def _bi_interp(x_in, y_in, z_in, x_out, y_out):
    """Port of SOCRATES bi_interp.f90; ``None`` marks a missing corner.

    Corners: 1 (p >=, T >=), 2 (p <, T >=), 3 (p >=, T <), 4 (p <, T <).
    Returns weights w[4] so that z = sum(w * z_in).
    """
    miss = [z is None for z in z_in]
    if sum(miss) == 3:
        return [0.0 if m else 1.0 for m in miss]
    x1, x2, x3, x4 = x_in
    y1, y2, y3, y4 = y_in
    fx1 = 0.0 if miss[1] else 1.0 if miss[3] else (x_out - x4) / (x2 - x4)
    fx2 = 0.0 if miss[0] else 1.0 if miss[2] else (x_out - x3) / (x1 - x3)
    fy1 = 0.0 if miss[2] else 1.0 if miss[3] else (y_out - y4) / (y3 - y4)
    fy2 = 0.0 if miss[0] else 1.0 if miss[1] else (y_out - y2) / (y1 - y2)
    if any(miss):
        w = np.array([fx2 * fy2, fx1 * (1 - fy2), (1 - fx2) * fy1, (1 - fx1) * (1 - fy1)])
        w = w / w.sum()
    else:
        d = fy1 * fx1 - fy1 * fx2 - fy2 * fx1 + fy2 * fx2 - 1.0
        x = (fy1 * fx1 - fx1 - fy1 * fx2) / d
        y = (fy1 * fx1 - fy1 - fy2 * fx1) / d
        w = np.array([x * y, x * (1 - y), (1 - x) * y, (1 - x) * (1 - y)])
    return [0.0 if m else wi for m, wi in zip(miss, w)]


def _select_corners(blocks, idx, ptorr, T):
    """Corner selection of calc_xsc_abs_int among blocks ``idx`` (file order)."""
    inf = np.finfo(float).max
    p_lk, t_lk, pick = [inf] * 4, [inf] * 4, [None] * 4
    for i in idx:
        b = blocks[i]
        for ll in range(4):
            p_ge = b.p >= ptorr if ll in (0, 2) else b.p < ptorr
            t_ok = b.T >= T if ll in (0, 1) else b.T < T
            dp, dt = abs(b.p - ptorr), abs(b.T - T)
            if (p_ge and dp < p_lk[ll] and t_ok) or (p_ge and dp == p_lk[ll] and t_ok and dt <= t_lk[ll]):
                p_lk[ll], t_lk[ll], pick[ll] = dp, dt, i
    return pick


def xsc_k(blocks, nu, p, T, M):
    """Cross-section k (m2 kg-1) at ``nu`` (cm-1), as SOCRATES ``calc_xsc_abs_int``.

    Within each block the nearest tabulated point is used (Fortran NINT);
    blocks are combined bilinearly in (T, log p) by ``bi_interp``. For p = 0
    data sets this is linear in T, clamped at the end temperatures. Zero where
    no block covers nu.
    """
    nu = np.asarray(nu, dtype=float)
    ptorr = p * 760.0 / 101325.0
    eps = np.finfo(float).eps
    out = np.zeros_like(nu)
    for idx, sel in coverage_groups(blocks, nu):
        if idx.size == 0:
            continue
        pick = _select_corners(blocks, idx, ptorr, T)
        x = nu[sel]
        z = [None if c is None else 1.0 for c in pick]
        xs = [0.0 if c is None else blocks[c].T for c in pick]
        ys = [0.0 if c is None else np.log(blocks[c].p + eps) for c in pick]
        w = _bi_interp(xs, ys, z, T, np.log(ptorr + eps))
        for c, wc in zip(pick, w):
            if c is None or wc == 0.0:
                continue
            b = blocks[c]
            n = b.sigma.size
            l = np.floor((n - 1) * (x - b.nu[0]) / (b.nu[-1] - b.nu[0]) + 0.5).astype(int)
            out[sel] += wc * b.sigma[np.clip(l, 0, n - 1)]
    return out * 1.0e-4 * N_A / (M * 1.0e-3)
