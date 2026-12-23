"""OLR error of a built gas table per band, without and with O3, CH4 and N2O (climt-dev).

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_gas_error_by_band.py \\
        earth_rce hr18 spectral_build/kfit_hr18/earth_high_res18_lw_gases.nc

err0 and err_all: table minus line-by-line with no minor gas and with all three.
dF err (LBL F): error of, and line-by-line, OLR change on removing each gas.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kfit_gas_tables as T  # noqa: E402
import kfit_gases as KG  # noqa: E402


def olr(G, path, amounts):
    """Per-band OLR of the table and of line-by-line, and the band edges."""
    up, _, _, edges = T.harness(G, path, amounts)
    return np.asarray(up), np.asarray(T.lbl(G, edges, amounts)[0]), edges


def main():
    case, label, path = sys.argv[1:4]
    G = KG.GasCase(case)
    t0, l0, e = olr(G, path, {})
    t1, l1, _ = olr(G, path, T.ALL)
    dF = {}
    for g in T.ALL:
        t, ref, _ = olr(G, path, {k: v for k, v in T.ALL.items() if k != g})
        dF[g] = ((t - t1) - (ref - l1), ref - l1)
    print(f"{case} {label}: OLR err no gases {np.sum(t0 - l0):+.2f}, all {np.sum(t1 - l1):+.2f}")
    print("band            err0   err_all |  dF err (LBL F): " + ", ".join(T.ALL))
    for b in range(len(e) - 1):
        gases = "  ".join(f"{err[b]:+.2f} ({ref[b]:.2f})" for err, ref in dF.values())
        print(f"{e[b]:6.0f}-{e[b + 1]:6.0f} {(t0 - l0)[b]:+7.2f} {(t1 - l1)[b]:+7.2f} | {gases}")


if __name__ == "__main__":
    main()
