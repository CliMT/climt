"""Hab1 CORK LW against line-by-line, through the real k-table lookup.

Phase 3 Task 7a check: with k interpolated geometrically along the H2O axis
(``interpolate_k``), Hab1 OLR and surface down LW come back to
g2: 261.5 / 297.3 W/m^2 and g8: 258.9 / 296.3 W/m^2, against line-by-line
257.3 / 310.7 W/m^2. The old linear-in-k blend gave surface down LW
247.1 (g2) / 353.6 (g8).

Run (from the repo root):
    PYTHONPATH=$PWD conda run -n climt-dev \
        python scripts/experiments/socrates_phase3/logk_check.py g2 g8
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import columns as C  # noqa: E402

# Line-by-line reference: (OLR, surface down LW), W/m^2.
REF = {"trappist1e_hab1": (257.347, 310.691)}


def main(tags):
    for tag in tags:
        for case, (olr_ref, dn_ref) in REF.items():
            table = f"climt/_data/cork/correlated_k/{case}_lw_{tag}.nc"
            _, d = C.run_cork(case, "lw", table=table)
            flux = {key: np.asarray(d[f"{key}welling_longwave_flux_in_air"]
                                    .values).ravel() for key in ("up", "down")}
            up, dn = flux["up"], flux["down"]
            print(f"{case} {tag}: OLR {up[-1]:.1f} (LBL {olr_ref:.1f})  "
                  f"sfc_dn {dn[0]:.1f} (LBL {dn_ref:.1f})")


if __name__ == "__main__":
    main(sys.argv[1:] or ["g2", "g8"])
