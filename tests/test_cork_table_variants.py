"""Shipped CORK g-point variants (SOCRATES Phase 3, D2).

``<name>.nc`` (loaded by default) must be a byte copy of ``<name>_<DEFAULT_VARIANT>.nc``
so the broadband test measures the declared default (Review Focus 3).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

TABLE_DIR = Path(__file__).resolve().parents[1] / "climt" / "_data" / "cork" / "correlated_k"

DEFAULT_VARIANT = {
    "trappist1e_hab1_lw": "g2",
    "trappist1e_hab1_sw": "g2",
    "trappist1e_hab2_lw": "g2",
    "trappist1e_hab2_sw": "g2",
    "mars_lw": "g2",
    "mars_sw": "g2",
}


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.mark.parametrize("name", sorted(DEFAULT_VARIANT))
def test_default_is_byte_copy_of_variant(name):
    assert _sha(TABLE_DIR / f"{name}.nc") == _sha(TABLE_DIR / f"{name}_{DEFAULT_VARIANT[name]}.nc")


@pytest.mark.parametrize("name", sorted(DEFAULT_VARIANT))
def test_variants_share_edges_and_weights_normalised(name):
    edges = []
    for v in ("g2", "g8"):
        with xr.open_dataset(TABLE_DIR / f"{name}_{v}.nc") as ds:
            edges.append(ds["band_wavenumber_limits"].values)
            w = ds["gpoint_weights"].values
            assert w.shape[-1] == int(v[1:])
            np.testing.assert_allclose(np.broadcast_to(w, (edges[-1].shape[0], w.shape[-1])).sum(axis=-1),
                                       1.0, rtol=1e-6)
    np.testing.assert_array_equal(edges[0], edges[1])
