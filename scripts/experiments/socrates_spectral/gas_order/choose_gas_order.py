"""Pick per band whether CO2 or the file's original first gas should be the k_eqv_scl major gas.
score = max-over-cases RMS band heating-rate error (K/day) + 0.01 * (|dTOA up| + |dSfc net|) (W/m2), vs exact random overlap.
Change a band from the original order only if it lowers the score by more than 0.01 (0.01 K/day or 1 W/m2)."""
import json, numpy as np
from score import band_errors, cases_of
from reorder_block4 import read_block4
import os
T = os.environ.get("SOCRATES_REF_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "debug_data", "socrates_spectral", "reference", "climt", "_lib", "socrates", "spectral_files_THAI"))
SRC = {"tr_lw": T + "/trappist_1e/sp_lw_17_trappist1e", "tr_sw": T + "/trappist_1e/sp_sw_42_trappist1e",
       "ma_lw": T + "/dsa_mars/sp_lw_17_dsa_mars", "ma_sw": T + "/dsa_mars/sp_sw_42_dsa_mars_trappist1"}
out = {}
for fam, src in SRC.items():
    cases = cases_of(fam)
    h = band_errors(fam, "h2o", cases); c = band_errors(fam, "co2", cases)
    sh = h[0] + 0.01 * (h[1] + h[2]); sc = c[0] + 0.01 * (c[1] + c[2])
    bands = read_block4(src)[4]
    first = {}
    for (b, n, ovl, idx, _), a, bb in zip(bands, sh, sc):
        if n < 2:
            continue
        orig = idx[0]
        best = 2 if bb < a - 0.01 else orig   # 'h2o' variant == original order
        if best != orig:
            first[b] = best
    out[fam] = first
    print(fam, "bands changed to CO2-first:", sorted(first))
json.dump(out, open("changes.json", "w"))
