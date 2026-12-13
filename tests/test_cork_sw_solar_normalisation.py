"""Shipped CORK SW tables: sum_b sum_g S[b,g] * w[b,g] equals the TOA irradiance.

S[b,g] is the band flux (identical for every g in a band), so weighting by the
g-point weights (which sum to 1 per band) recovers the band flux. A table whose
source was divided by ngpt would give TOA / ngpt here.
"""
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

TABLE_DIR = Path(__file__).resolve().parents[1] / "climt" / "_data" / "cork" / "correlated_k"

EXPECTED_TOA = {
    "earth_low_res": 1361.0,
    "earth": 1361.0,
    "mars": 1361.0,
    "venus": 1361.0,
    "titan": 15.0,
    "trappist1e_hab1": 878.0,
    "trappist1e_hab2": 878.0,
}

XFAIL = {
    "trappist1e_hab1_sw.nc": "rebuilt in Task 4",
    "trappist1e_hab2_sw.nc": "rebuilt in Task 4",
}


def _stem(name):
    s = name[:-3]
    for suffix in ("_g2", "_g8", "_g32"):
        if s.endswith(suffix):
            s = s[: -len(suffix)]
    assert s.endswith("_sw"), name
    return s[:-3]


def _params():
    out = []
    for p in sorted(TABLE_DIR.glob("*_sw*.nc")):
        marks = []
        if p.name in XFAIL:
            marks.append(pytest.mark.xfail(strict=True, reason=XFAIL[p.name]))
        out.append(pytest.param(p, id=p.name, marks=marks))
    return out


@pytest.mark.parametrize("path", _params())
def test_sw_table_solar_source_sums_to_toa(path):
    with xr.open_dataset(path) as ds:
        S = ds["solar_source_per_gpoint"].values
        w = ds["gpoint_weights"].values
    w = np.broadcast_to(w, S.shape)
    total = float((S * w).sum())
    assert total == pytest.approx(EXPECTED_TOA[_stem(path.name)], rel=1e-4)
