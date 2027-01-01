"""How to average cloud optics over the wide 3250-7700 cm^-1 shortwave band.

The gases stay line-by-line (``sw_lbl.Reference``). The cloud's extinction,
single-scattering albedo and asymmetry are replaced by band averages, so the
error printed is that of the average alone, not of the k table.

Averages (weight of each wavenumber):
  thin     sunlight; the albedo from mean scattering / mean extinction
  thick    sunlight; the albedo that gives the mean reflectivity of a
           semi-infinite cloud (SOCRATES's thick average)
  +vapour  the same two, with sunlight times exp(-tau_gas / mu) down to the cloud
           of a reference column (``--weight-case``) at a zenith cosine of 0.5
``split N`` divides the band at N cm^-1, each part with its own average.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=5 python scripts/experiments/spectral/sw_cloud_average.py --case earth_rce
"""
import argparse

import numpy as np

import sw_table_check as C

S = C.S
LOW, HIGH = 3250.0, 7700.0
CASES = [("liquid 12um", 850e2, w) for w in (0.02, 0.06, 0.2)] + [
    ("liquid 6um", 850e2, 0.06), ("liquid 12um", 500e2, 0.06), ("ice", 250e2, 0.02)]
SPLITS = ((), (4000.0,), (4500.0,), (5200.0,), (4000.0, 5200.0))


def average(nu, w, mono, edges, thick):
    out = [np.zeros(nu.size) for _ in range(3)]
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (nu >= lo - 1e-9) & (nu < hi - 1e-9)
        e, o, g = (x[m] for x in mono)
        ww = w[m] / w[m].sum()
        E = (ww * e).sum()
        W = (ww * e * o).sum() / E
        G = (ww * e * o * g).sum() / (E * W)
        if thick:
            phi, psi = np.sqrt(1 - o), np.sqrt(1 - o * g)
            r = (ww * (psi - phi) / (psi + phi)).sum()
            W = 4 * r / ((1 + r) ** 2 - G * (1 - r) ** 2)
        for x, v in zip(out, (E, W, G)):
            x[m] = v
    return out


def restrict(R):
    m = (R.nu >= LOW - 1e-9) & (R.nu < HIGH - 1e-9)
    R.k = {g: np.ascontiguousarray(v[:, m]) for g, v in R.k.items()}
    R.nu, R.S, R.ray = R.nu[m], R.S[m], R.ray[m]
    return R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="earth_rce")
    ap.add_argument("--weight-case", default="earth_mls")
    ap.add_argument("--high", type=float, default=HIGH, help="upper edge; earth_low_res_sw has 8000")
    ap.add_argument("--no-splits", action="store_true")
    a = ap.parse_args()
    globals()["HIGH"] = a.high
    R = restrict(S.Reference(a.case))
    W = R if a.weight_case == a.case else restrict(S.Reference(a.weight_case))
    p, pw = (np.asarray(x.c["p_mid"])[::-1] for x in (R, W))
    tau_w = W.tau()
    mono, _ = C.monochromatic(R.nu, S.L.REPO / "climt/_data/cork/cloud_optics/earth_default_cloud_optics.npz")
    small = C.R_LIQUID
    C.R_LIQUID = 6e-6
    mono6, _ = C.monochromatic(R.nu, S.L.REPO / "climt/_data/cork/cloud_optics/earth_default_cloud_optics.npz")
    C.R_LIQUID = small
    optics = {"liquid 12um": mono["liquid"], "liquid 6um": mono6["liquid"], "ice": mono["ice"]}
    print(f"{a.case}, vapour weight from {a.weight_case}; band {LOW:g}-{HIGH:g} cm^-1, errors in W m^-2")
    for lab, p_cloud, path in CASES:
        k = int(np.argmin(np.abs(p - p_cloud)))
        above = np.exp(-tau_w[pw < p[k]].sum(0) / 0.5)

        def flux(o, mu0):
            c = [np.zeros((p.size, R.nu.size)) for _ in range(3)]
            for x, v in zip(c, (path * o[0], o[1], o[2])):
                x[k] = v
            u, d = R.flux([LOW, HIGH], mu0, C.ALBEDO, None, c)
            u, d = u[0], d[0]
            return np.array([u[-1], d[0], (d - u)[-1] - (d - u)[0]])
        ref = {mu0: flux(optics[lab], mu0) for mu0 in (1.0, 0.25)}
        print(f"{lab} {1e3 * path:g} g/m2 at {p[k] / 100:.0f} hPa: lbl (up, sfc, abs) mu0 1 {np.round(ref[1.0], 1)}")
        for split in SPLITS[:1 if a.no_splits else None]:
            edges = (LOW,) + split + (HIGH,)
            line = f"  split {'/'.join(f'{x:g}' for x in split) or '-':10s}"
            for name, w, thick in (("thin", R.S, 0), ("thick", R.S, 1),
                                   ("thin+vapour", R.S * above, 0), ("thick+vapour", R.S * above, 1)):
                o = average(R.nu, w, optics[lab], edges, thick)
                e = [flux(o, m) - ref[m] for m in (1.0, 0.25)]
                line += f" | {name} {e[0][0]:+6.1f} {e[0][1]:+6.1f} {e[0][2]:+6.1f} ({e[1][2]:+5.1f})"
            print(line, flush=True)


if __name__ == "__main__":
    main()
