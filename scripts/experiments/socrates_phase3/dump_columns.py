"""Freeze the planet columns to .npz for the linepyline env (climt-dev).

Writes debug_data/socrates_phase3/columns_{planet}.npz with p_int, p_mid, T_int,
T_mid, Ts, q, co2_vmr, ps (climt order: index 0 at the surface).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from columns import CASE_SETUP, column_arrays, planet_env, reference_state  # noqa: E402

OUT = HERE.parents[2] / "debug_data" / "socrates_phase3"

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for planet in (sys.argv[1:] or list(CASE_SETUP)):
        with planet_env(planet):
            cols = column_arrays(reference_state(planet))
        if cols["T_int"] is None:
            cols.pop("T_int")
        np.savez(OUT / f"columns_{planet}.npz", **cols)
        print(planet, {k: np.shape(v) for k, v in cols.items()})
