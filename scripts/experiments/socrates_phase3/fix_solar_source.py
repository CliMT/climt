"""Rescale a CORK SW table whose solar source was divided by ngpt.

Usage: python fix_solar_source.py TABLE.nc NGPT EXPECTED_TOA

Multiplies ``solar_source_per_gpoint`` by NGPT in place (dtype kept). Refuses
when sum(S * w) already equals EXPECTED_TOA, so it cannot be applied twice.
See the 2026-12-14 SOCRATES Phase 3 spec, D1.
"""
import sys

import netCDF4
import numpy as np


def main(path, ngpt, expected):
    with netCDF4.Dataset(path, "r+") as ds:
        var = ds.variables["solar_source_per_gpoint"]
        S = var[:]
        w = np.broadcast_to(ds.variables["gpoint_weights"][:], S.shape)
        total = float((S * w).sum())
        if np.isclose(total, expected, rtol=1e-4):
            sys.exit(f"refusing: sum(S*w) = {total} already equals {expected}")
        if not np.isclose(total * ngpt, expected, rtol=1e-4):
            sys.exit(f"refusing: sum(S*w)*ngpt = {total * ngpt} != {expected}")
        var[:] = (S * ngpt).astype(var.dtype)
    print(f"{path}: sum(S*w) {total} -> {total * ngpt}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]))
