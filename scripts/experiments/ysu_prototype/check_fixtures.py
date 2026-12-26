"""Compare the spike's tendencies with the June Fortran fixtures. Usage: check_fixtures.py <dir>"""
import sys
import numpy as np
from ysu_column import FORTRAN, ysu_column
root = sys.argv[1]


def load(d):
    out = {}
    for line in open(f"{d}/manifest.txt"):
        name, kind, nd, *shape = line.split()
        shape = [int(s) for s in shape]
        out[name] = np.fromfile(f"{d}/{name}.bin", dtype=kind).reshape(shape, order="F")
    return out


def pad(a):
    return np.concatenate([[0.0], np.asarray(a, float)])


for s in ("unstable", "stable", "cloudy", "ocean", "multitracer"):
    a, r = load(f"{root}/{s}_inputs"), load(f"{root}/{s}")
    c = {k: float(v[0]) for k, v in a.items() if v.shape == (1,)}
    i = 0
    P = lambda k: pad(a[k][i])
    out, info, *_ = ysu_column(
        P("ux"), P("vx"), P("tx"), pad(a["qx"][i, :, 0]), pad(a["qx"][i, :, 1]), pad(a["qx"][i, :, 2]),
        P("p2d"), P("p2di"), P("pi2d"), P("phii") / c["g"], P("phil") / c["g"],
        pad(a["swh"][i] * a["xmu"][i] + a["hlw"][i]), a["psfcpa"][i], np.sqrt(a["stress"][i]),
        0.01 * a["zorl"][i], a["psim"][i], a["psih"][i], bool(a["landmask"][i]), a["heat"][i],
        a["evap"][i], a["wspd"][i], a["br"][i], np.hypot(a["u10"][i], a["v10"][i]), c["g"], c["rd"],
        c["cp"], c["rv"], c["xlv"], c["karman"], c["dt"], 2.0, FORTRAN, c["ep1"],
        np.zeros(a["im"][0] + 40), False)
    err = {}
    for n, x, y in (("T", out[0], r["ten_t"][i]), ("u", out[4], r["ten_u"][i]), ("v", out[5], r["ten_v"][i]),
                    ("q", out[1], r["ten_q"][i, :, 0]), ("qc", out[2], r["ten_q"][i, :, 1]),
                    ("qi", out[3], r["ten_q"][i, :, 2])):
        err[n] = np.abs(x[1:31] - y).max() / max(np.abs(y).max(), 1e-300)
    print(f"{s:12s} kpbl {int(info[1])}/{r['kpbl1d'][i]} h {info[0]:.3f}/{r['hpbl'][i]:.3f}  max rel err:",
          " ".join(f"{k}={v:.1e}" for k, v in err.items()))
