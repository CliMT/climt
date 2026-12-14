"""Run one SOCRATES call with a spectral file; exit 0 on success (climt-dev).

Usage: python check_file_runs.py PATH lw|sw [--planet NAME]

Run in a subprocess before loading an edited spectral file in-process: the
vendored SOCRATES readers have no IOSTAT, so a bad file can abort Python.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("kind", choices=("lw", "sw"))
    ap.add_argument("--planet", default="trappist1e_hab1")
    a = ap.parse_args()
    from columns import run_socrates
    import numpy as np
    _, d = run_socrates(a.planet, a.kind, a.path)
    key = "upwelling_longwave_flux_in_air" if a.kind == "lw" else "upwelling_shortwave_flux_in_air"
    up = np.asarray(d[key].values).reshape(d[key].values.shape[0], -1)[:, 0]
    if not np.all(np.isfinite(up)):
        sys.exit("non-finite fluxes")
    print(f"TOA up {up[-1]:.4f} W/m^2")


if __name__ == "__main__":
    main()
