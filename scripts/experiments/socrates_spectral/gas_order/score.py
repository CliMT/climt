import json, glob, os, sys, numpy as np
B = os.path.dirname(os.path.abspath(__file__))
G = 9.80665

def load(fam, var, case):
    d = json.load(open(f"{B}/runs/{fam}_{var}_{case}.json"))
    p = np.array(d["p"]); up = np.array(d["up"]); dn = np.array(d["down"])
    net = dn - up                                  # levels x bands
    hr = G / d["cp"] * np.diff(net, axis=0) / np.diff(p)[:, None] * 86400
    return p, up, dn, hr

def band_errors(fam, var, cases):
    """per band: max over cases of RMS heating-rate error (K/day, all layers) and of |dTOA up| (W/m2)"""
    e_hr, e_toa, e_sfc = [], [], []
    for c in cases:
        p, up0, dn0, hr0 = load(fam, "ref", c)
        _, up, dn, hr = load(fam, var, c)
        d = (hr - hr0)
        e_hr.append(np.sqrt((d ** 2).mean(axis=0)))
        e_toa.append(np.abs(up[0] - up0[0]))
        e_sfc.append(np.abs((dn - up)[-1] - (dn0 - up0)[-1]))
    return np.max(e_hr, 0), np.max(e_toa, 0), np.max(e_sfc, 0)

def cases_of(fam):
    return sorted({os.path.basename(f).split("_")[-1][:-5] for f in glob.glob(f"{B}/runs/{fam}_ref_*.json")})

if __name__ == "__main__":
    choice = {}
    for fam in ["tr_lw", "tr_sw", "ma_lw", "ma_sw"]:
        cases = cases_of(fam)
        h = band_errors(fam, "h2o", cases); c = band_errors(fam, "co2", cases)
        pick = np.where(c[0] < h[0], "co2", "h2o")
        choice[fam] = pick.tolist()
        print(f"== {fam} cases {cases}\n band  rmsHR h2o-first  co2-first |  dTOAup h2o  co2 | dSfcNet h2o co2 -> pick")
        for b in range(len(pick)):
            print(f" {b+1:3d}   {h[0][b]:9.3f} {c[0][b]:9.3f} | {h[1][b]:6.2f} {c[1][b]:6.2f} | {h[2][b]:6.2f} {c[2][b]:6.2f}  -> {pick[b]}")
    json.dump(choice, open(f"{B}/choice.json", "w"))
