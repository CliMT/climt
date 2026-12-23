"""Shortwave line-by-line reference on the frozen Earth columns (climt-dev).

CORK's own two-stream solver (delta-Eddington, adding: ``cork.sw.kernels``) at
every wavenumber, so a table's error against it is the spectral approximation
alone. Per layer of the RCE and MLS columns (``earth_kfit_ladder.column``)

    dtau(nu) = sum_g q_g k_g(nu; T, p) dm + k_Rayleigh(nu) dm,

per kg of air, dm = dp / g. Gases (``GASES``):

H2O  HITRAN lines cut at 25 cm^-1 plus MT_CKD 4.3, as in the longwave recipes;
CO2, O2, CH4  HITRAN lines cut at 100 cm^-1 (CO2 at the column's amount, O2 0.2095,
     CH4 1.79 ppm); O2 also has JPL's continuum cross-section (205-245 nm);
O3   the cross-sections SOCRATES ships (O3_110nm-1100nm.xsc: Serdyuchenko, Brion,
     HITRAN 2020, Malicet), linear in T between their temperatures, ``init_ozone``.

Not included: O2-O2 and O2-N2 collision-induced absorption, O2 Schumann-Runge
bands (below 205 nm), NO2, ozone lines above 3250 cm^-1.

Grid: 2000-25000 cm^-1 every DNU, then to 57000 cm^-1 every 5, where only ozone, O2
and Rayleigh scattering are left. Sun: Lean (2000-2011 mean, SOCRATES's
``solar/lean_12``), scaled so that the whole spectrum holds 1361 W m^-2.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=4 nice python scripts/experiments/spectral/sw_lbl.py kappa --case earth_rce --gas H2O
    PYTHONPATH=$PWD python scripts/experiments/spectral/sw_lbl.py flux
"""
import argparse
import re
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
import lbl_column as lc  # noqa: E402
from climt._components.cork.sw.kernels import (  # noqa: E402
    _adding, _delta_scale, _sw_dif_and_source)
from scripts.spectral.data import continua, lbl  # noqa: E402
from scripts.spectral.data import lines as lines_mod  # noqa: E402
from scripts.spectral.data.kappa import MOLAR_MASS_G  # noqa: E402
from scripts.spectral.data.sources import (  # noqa: E402
    read_solar_spectrum, rayleigh_scatter_air, stellar_weight)

SOC = Path.home() / "github/other_libs/socrates_2511/data"
CACHE = L.REPO / "spectral_build" / "sw_lbl"
CASES = ("earth_rce", "earth_mls")
GASES = ("H2O", "CO2", "O3", "O2", "CH4")
NU0, NU1, NU2, DNU, DNU_UV = 2000.0, 25000.0, 57000.0, 0.02, 5.0
CUT = {"H2O": 25.0, "CO2": 100.0, "O2": 100.0, "CH4": 100.0}
VMR = {"O2": 0.2095, "CH4": 1.7897e-6}
TSI = 1361.0
AVOGADRO = 6.02214076e23


def grids(dnu=DNU):
    a = NU0 + dnu * np.arange(int(round((NU1 - NU0) / dnu)))
    b = NU1 + DNU_UV * np.arange(int(round((NU2 - NU1) / DNU_UV)))
    return a, b


def read_xsc(path):
    """[(nu0, nu1, T, sigma cm^2/molecule on a uniform grid)] of a HITRAN-format file."""
    out = []
    for line in open(path):
        if re.match(r"^ *\d\.\d+E", line):
            out[-1][4].extend(float(x) for x in line.split())
        else:
            h = line[20:]
            out.append([float(h[:10]), float(h[10:20]), int(h[20:27]), float(h[27:34]), []])
    return [(a, b, T, np.array(v[:n])) for a, b, n, T, v in out]


class CrossSection:
    """sigma(nu, T) from the .xsc blocks: linear in T within each spectral range.

    One-point blocks (the visible and the far UV of the ozone file: one cell
    each) are joined into one spectrum per temperature, those at 293-298 K as
    one; where only one temperature reaches, it is used alone."""

    def __init__(self, path):
        ranges, cells = {}, {}
        for a, b, T, s in read_xsc(path):
            if s.size == 1:
                part = "visible" if b < 35000.0 else "UV"
                cells.setdefault((part, 295.0 if T > 290.0 else T), []).append((0.5 * (a + b), s[0]))
            else:
                ranges.setdefault((a, b), []).append((T, np.linspace(a, b, s.size), s))
        for part in ("visible", "UV"):
            blocks = [(T, *np.array(sorted(v)).T) for (pt, T), v in cells.items() if pt == part]
            if blocks:
                ranges[(min(b[1][0] for b in blocks), max(b[1][-1] for b in blocks))] = blocks
        self.ranges = ranges

    def __call__(self, nu, T):
        out = np.zeros(nu.size)
        filled = np.zeros(nu.size, bool)
        for (a, b), blocks in sorted(self.ranges.items()):
            m = (nu >= a) & (nu <= b) & ~filled
            blocks = sorted(blocks, key=lambda x: x[0])
            Ts = np.array([bl[0] for bl in blocks])
            vals = np.array([np.interp(nu[m], x, s, left=np.nan, right=np.nan) for _, x, s in blocks])
            have = np.isfinite(vals)
            nearest = np.take_along_axis(
                vals, np.where(have, np.abs(Ts - T)[:, None], np.inf).argmin(0)[None], 0)[0]
            if len(Ts) == 1:
                out[m] = nearest
            else:
                i = int(np.clip(np.searchsorted(Ts, T) - 1, 0, len(Ts) - 2))
                f = np.clip((T - Ts[i]) / (Ts[i + 1] - Ts[i]), 0.0, 1.0)
                mix = (1 - f) * vals[i] + f * vals[i + 1]
                out[m] = np.where(np.isfinite(mix), mix, nearest)
            filled |= m
        return np.maximum(np.nan_to_num(out), 0.0)


def layer_vmr(c, gas):
    if gas == "H2O":
        return lc.h2o_vmr(c["q"], "cork", None, None)
    if gas == "CO2":
        return np.asarray(c["co2_vmr"], float)
    if gas == "O3":
        from climt._core.initialization import init_ozone
        return np.asarray(init_ozone(np.asarray(c["p_mid"], float), float(c["ps"])), float)
    return np.full(c["p_mid"].size, VMR[gas])


def kappa(case, gas, dnu=DNU, cache=CACHE):
    """kappa_g per kg of air on the two grids: (nlay, n_ir) float32, (nlay, n_uv)."""
    path = Path(cache) / f"{case}_{gas}_{dnu:g}.npz"
    if path.exists():
        d = np.load(path)
        return d["ir"], d["uv"]
    c = L.column(case)
    a, b = grids(dnu)
    x = layer_vmr(c, gas)
    q = np.asarray(c["q"], float) if gas == "H2O" else (
        x * MOLAR_MASS_G[gas] / MOLAR_MASS_G["air"] * (1 - np.asarray(c["q"], float)))
    ir, uv = np.zeros((x.size, a.size), np.float32), np.zeros((x.size, b.size))
    per_kg = AVOGADRO / (MOLAR_MASS_G[gas] * 1e-3) * 1e-4      # cm^2/molecule -> m^2/kg
    xsc = None
    if gas in ("O3", "O2"):
        xsc = CrossSection(SOC / "gases" / ("O3_110nm-1100nm.xsc" if gas == "O3" else "jpl_o2.xsc"))
    if gas != "O3":
        ll = lines_mod.load_lines(gas, max(0.0, NU0 - CUT[gas]), min(NU1 + CUT[gas], 25900.0)
                                  if gas != "CH4" else 11700.0, "hitran", isotopologues="all")
        print(f"{gas}: {ll.nu.size} lines", flush=True)
    t0 = time.time()
    for i, (T, p) in enumerate(zip(c["T_mid"], c["p_mid"])):
        T, p = float(T), float(p)
        if gas != "O3":
            adj = lines_mod.adjust_lines(ll, T, p, float(x[i]))
            k = lbl.absorption(a[0], dnu, a.size, adj, CUT[gas], chi_factor=None,
                               subtract_cutoff=(gas == "H2O"), T=T)
            k = np.maximum(k, 0.0)
            if gas == "H2O":
                rho = x[i] * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
                k += np.maximum(continua.mtckd_self_k(a, T) * rho
                                + continua.mtckd_foreign_k(a, p, T) * (1 - x[i]), 0.0)
            ir[i] = q[i] * k
        if xsc is not None:
            ir[i] += (q[i] * per_kg * xsc(a, T)).astype(np.float32)
            uv[i] = q[i] * per_kg * xsc(b, T)
        if i % 5 == 0:
            print(f"  {case} {gas} layer {i + 1}/{x.size} ({time.time() - t0:.0f} s)", flush=True)
    Path(cache).mkdir(parents=True, exist_ok=True)
    np.savez(path, ir=ir, uv=uv)
    return ir, uv


@njit(parallel=True, fastmath=False)
def _solve(dtau_abs, ray, dm, S, cloud_tau, cloud_ssa, cloud_g, band, nband, mu0, albedo):
    """Band-summed (up, down) with layers bottom-up; arrays (nlay, nnu)."""
    nlay, nnu = dtau_abs.shape
    nblock = 64
    up = np.zeros((nblock, nband, nlay + 1))
    dn = np.zeros((nblock, nband, nlay + 1))
    for ib in prange(nblock):
        Rdif, Tdif, su, sd = np.zeros(nlay), np.zeros(nlay), np.zeros(nlay), np.zeros(nlay)
        fd = np.zeros(nlay + 1)
        for j in range(ib * nnu // nblock, (ib + 1) * nnu // nblock):
            if band[j] < 0:
                continue
            fd[nlay] = 1.0
            for k in range(nlay - 1, -1, -1):
                tr = ray[j] * dm[k]
                tc = cloud_tau[k, j] if cloud_tau.shape[0] == nlay else 0.0
                t = dtau_abs[k, j] + tr + tc
                sc = tr
                g = 0.0
                if tc > 0.0:
                    sc += tc * cloud_ssa[k, j]
                    g = tc * cloud_ssa[k, j] * cloud_g[k, j] / sc
                w = sc / t if t > 0.0 else 0.0
                ts, ws, gs = _delta_scale(t, w, g)
                Rdif[k], Tdif[k], rd, td, tn = _sw_dif_and_source(ts, ws, gs, mu0)
                su[k], sd[k] = rd * fd[k + 1], td * fd[k + 1]
                fd[k] = tn * fd[k + 1]
            fu, fdif = _adding(nlay, albedo, Rdif, Tdif, su, sd, fd[0] * albedo, fd)
            b = band[j]
            for k in range(nlay + 1):
                up[ib, b, k] += fu[k] * S[j] * mu0
                dn[ib, b, k] += (fd[k] + fdif[k]) * S[j] * mu0
    return up, dn


class Reference:
    """One column: kappa of every gas (bottom-up), solar flux per grid cell (W m^-2)."""

    def __init__(self, case, dnu=DNU, gases=GASES):
        c = L.column(case)
        self.c, self.case = c, case
        self.dm = (np.diff(c["p_lay_int"]) / float(c["g"]))[::-1].copy()
        a, b = grids(dnu)
        self.nu = np.concatenate([a, b])
        self.dnu = np.concatenate([np.full(a.size, dnu), np.full(b.size, DNU_UV)])
        sun = read_solar_spectrum(SOC / "solar" / "lean_12")
        F = stellar_weight(self.nu, sun) * 100.0 * self.dnu        # W m^-2 per cell
        fine = np.geomspace(20.0, 83000.0, 400001)
        w = stellar_weight(fine, sun) * 100.0
        self.solar_total_file = float(np.trapezoid(w, fine))
        self.S = F * TSI / self.solar_total_file
        self.below = float(np.trapezoid(w[fine < NU0], fine[fine < NU0])) * TSI / self.solar_total_file
        self.ray = rayleigh_scatter_air(1.0 / (self.nu * 100.0))
        self.k = {g: np.concatenate(kappa(case, g, dnu), axis=1)[::-1] for g in gases}

    def tau(self, amounts=None):
        amounts = {g: 1.0 for g in self.k} if amounts is None else amounts
        t = np.zeros(next(iter(self.k.values())).shape)
        for g, x in amounts.items():
            if x:
                t += x * self.k[g]
        t *= self.dm[:, None]
        return t

    def flux(self, edges, mu0, albedo, amounts=None, cloud=None):
        """(up, down) (nband, nlay + 1), bottom-up, summed over [edges)."""
        edges = np.asarray(edges, float)
        band = np.searchsorted(edges, self.nu + 1e-9, side="right") - 1
        band[(band >= edges.size - 1)] = -1
        e = np.zeros((1, 1))
        ct, cw, cg = (e, e, e) if cloud is None else cloud
        up, dn = _solve(self.tau(amounts), self.ray, self.dm, self.S, ct, cw, cg,
                        band.astype(np.int64), edges.size - 1, mu0, albedo)
        return up.sum(0), dn.sum(0)

    def heating(self, up, dn):
        net = (dn - up).sum(0) if up.ndim == 2 else dn - up
        return np.diff(net) / self.dm / float(self.c["cp"]) * 86400.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("kappa", "flux"))
    ap.add_argument("--case", choices=CASES)
    ap.add_argument("--gas", choices=GASES)
    ap.add_argument("--dnu", type=float, default=DNU)
    a = ap.parse_args()
    if a.what == "kappa":
        kappa(a.case, a.gas, a.dnu)
        return
    for case in CASES if a.case is None else (a.case,):
        R = Reference(case, a.dnu)
        print(f"{case}: Lean total {R.solar_total_file:.2f}; scaled to {TSI}: in grid {R.S.sum():.2f}, "
              f"below {NU0:g} cm^-1 {R.below:.2f} W m^-2")
        edges = [NU0, 3250, 8000, 14000, 30000, NU2]
        for mu0 in (0.25, 0.5, 1.0):
            for lab, am in [("all", None)] + [("no " + g, {x: 1.0 for x in GASES if x != g}) for g in GASES]:
                up, dn = R.flux(edges, mu0, 0.15, am)
                ab = (dn - up)[:, -1] - (dn - up)[:, 0]
                q = R.heating(up, dn)
                print(f"  mu0 {mu0:4.2f} {lab:7s} up {up[:, -1].sum():7.2f}  sfc dn {dn[:, 0].sum():7.2f}  "
                      f"absorbed {ab.sum():6.2f}  per band {np.round(ab, 2)}  Q top 3 {np.round(q[-3:], 2)}", flush=True)


if __name__ == "__main__":
    main()
