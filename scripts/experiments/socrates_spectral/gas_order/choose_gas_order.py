"""Choose, band by band, the first gas of block 4 for SOCRATES's default gas
overlap, ``k_eqv_scl``, against exact random overlap.

Under ``k_eqv_scl`` (``ip_overlap_k_eqv_scl`` = 4) the first gas in a band's
block 4 is the major absorber and every other gas a grey equivalent
extinction, so the order matters; under random overlap (``ip_overlap_random``
= 2) it does not. For every gas that shares a band with another, this script
writes a copy of the file with that gas first wherever it appears
(``reorder_block4.py``; only block 4 changes) and runs the Task 1 harness
(``scripts/spectral/socrates/harness``) on validation columns, once per copy
under ``k_eqv_scl`` and once on the original under random overlap. For a band
b and a first gas g::

    score(b, g) = max over columns [ RMS over layers |ΔQ_b| (K/day)
                                     + 0.01 (|ΔF↑_b(TOA)| + |ΔF_net,b(surface)|) (W m-2) ]

with Δ = (k_eqv_scl, g first) − (random) and Q_b the band's heating rate.
A band changes from the file's order only if its best gas lowers the score by
more than ``margin`` (default 0.01, i.e. 0.01 K/day or 1 W m-2).

Columns (``--columns``): ``earthlike`` = Ben1 (N2 + 400 ppmv CO2), Ben2
(CO2), Hab1 (Ben1 + H2O), Hab2 (CO2 + H2O) on a 1e5 Pa column, as used for
TRAPPIST-1e; ``mars`` = Mdry (610 Pa CO2), Mwet (+ H2O). Every call passes the
column's gas constant (N2 296.8, CO2 188.9 J kg-1 K-1). Bands are independent
in SOCRATES, so one copy per gas scores every band.

Usage (repository root on PYTHONPATH)::

    python scripts/experiments/socrates_spectral/gas_order/choose_gas_order.py \
        <spectral file> <lw|sw> --columns earthlike [--out changes.json]

prints per band the scores and the ``[socrates.gas_order]`` lines for a recipe.
The 2026-12-13 result for Giri's/THAI files is ``changes.json`` (gas index
of the new first gas per changed band): TRAPPIST-1e LW bands 6-9 and 17
CO2-first; no change for the THAI Mars LW and the two SW files. The
extracted reference ``sp_lw_17_trappist1e`` already carries the new order
(the files were fixed, not the callers), so on it the script reports no
change; the test starts from an H2O-first copy.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reorder_block4 import read_block4, write_reordered  # noqa: E402

from scripts.spectral.socrates.harness import harness  # noqa: E402
from scripts.spectral.socrates.recipe import SOCRATES_GAS_ID  # noqa: E402
from scripts.spectral.socrates.specfile import read_spectral_file  # noqa: E402

G = 9.80665
R_N2, R_CO2 = 296.8, 188.9
COLUMNS = {"earthlike": ("Ben1", "Ben2", "Hab1", "Hab2"), "mars": ("Mdry", "Mwet")}
GAS_NAME = {v: k for k, v in SOCRATES_GAS_ID.items()}


def column(case: str):
    """(p_level [Pa], t_level [K], gases_mmr, r_gas) of a validation column,
    top to bottom."""
    if case.startswith("M"):                       # Mars, 610 Pa CO2
        p = np.concatenate([[1e-3], np.geomspace(1e-2, 610.0, 60)])
        t = np.clip(210 * (p / 610) ** (188.9 / 840 * 0.5), 140, 250)
        pl = 0.5 * (p[1:] + p[:-1])
        gas = {"co2": 1.0}
        if case == "Mwet":
            gas["h2o"] = np.clip(2e-4 * (pl / 610) ** 2, 1e-7, None)
        return p, t, gas, R_CO2
    p = np.concatenate([[1.0], np.geomspace(10, 1e5, 60)])
    t = np.clip(288 * (p / 1e5) ** (287 / 1004 * 0.6), 180, 300)
    pl = 0.5 * (p[1:] + p[:-1])
    h2o = np.clip(1e-2 * (pl / 1e5) ** 3, 3e-6, None)
    co2_trace = 400e-6 * 44 / 28
    gas, r = {"Ben1": ({"co2": co2_trace, "n2": 1.0}, R_N2),
              "Ben2": ({"co2": 1.0}, R_CO2),
              "Hab1": ({"co2": co2_trace, "n2": 1.0, "h2o": h2o}, R_N2),
              "Hab2": ({"co2": 1.0, "h2o": h2o}, R_CO2)}[case]
    return p, t, gas, r


def band_fluxes(path: str, source: str, case: str, overlap: str):
    """(p_level, cp, up, down) with up/down [levels x bands], W m-2."""
    p, t, gas, r = column(case)
    kw = dict(solar_irrad=900.0, cos_zen=0.5, albedo=0.1) if source == "sw" else {}
    res = harness.column_fluxes(source, path, p, t, gas, r_gas=r, gas_overlap=overlap, **kw)
    return p, (840.0 if r < 200 else 1004.0), res["flux_up_band"], res["flux_down_band"]


def band_score(ref, var):
    """Per band: RMS heating-rate error (K/day) + 0.01 (|dTOA up| + |dsurface net|)."""
    p, cp, up0, dn0 = ref
    _, _, up, dn = var
    hr = [G / cp * np.diff(d - u, axis=0) / np.diff(p)[:, None] * 86400.0
          for u, d in ((up0, dn0), (up, dn))]
    rms = np.sqrt(((hr[1] - hr[0]) ** 2).mean(axis=0))
    toa = np.abs(up[0] - up0[0])
    sfc = np.abs((dn - up)[-1] - (dn0 - up0)[-1])
    return rms + 0.01 * (toa + sfc)


def choose(path: str, source: str, cases, margin: float = 0.01):
    """Return (changes, table): changes = {band: new block 4 order as gas names}
    for bands whose best first gas beats the file's by more than ``margin``;
    table = {band: {gas name: score}} for every band with two or more gases."""
    types = read_spectral_file(path).gases            # block 0: index -> gas type
    name = {i + 1: GAS_NAME.get(t, f"gas{t}") for i, t in enumerate(types)}
    bands = [(b, idx) for b, n, _, idx, _ in read_block4(path)[4] if n > 1]
    candidates = sorted({g for _, idx in bands for g in idx})
    ref = {c: band_fluxes(path, source, c, "random") for c in cases}
    scores = {}                                       # gas index -> [n_band] worst score
    with tempfile.TemporaryDirectory() as tmp:
        for g in candidates:
            var = os.path.join(tmp, f"first_{g}")
            write_reordered(path, var, lambda b, idx, g=g:
                            [g] + [x for x in idx if x != g] if g in idx else idx)
            scores[g] = np.max([band_score(ref[c], band_fluxes(var, source, c, "k_eqv_scl"))
                                for c in cases], axis=0)
    changes, table = {}, {}
    for b, idx in bands:
        s = {g: float(scores[g][b - 1]) for g in idx}
        table[b] = {name[g]: v for g, v in s.items()}
        best = min(idx, key=lambda g: s[g])
        if best != idx[0] and s[best] < s[idx[0]] - margin:
            changes[b] = [name[best]] + [name[x] for x in idx if x != best]
    return changes, table


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("file")
    ap.add_argument("source", choices=["lw", "sw"])
    ap.add_argument("--columns", choices=sorted(COLUMNS), required=True)
    ap.add_argument("--margin", type=float, default=0.01)
    ap.add_argument("--out", help="write {band: order} of the changed bands as JSON")
    a = ap.parse_args(argv)
    changes, table = choose(a.file, a.source, COLUMNS[a.columns], a.margin)
    for b, s in table.items():
        print(f"band {b:3d}  " + "  ".join(f"{g}-first {v:8.3f}" for g, v in s.items())
              + ("  -> " + changes[b][0] if b in changes else ""))
    print("[socrates.gas_order]" + ("" if changes else "   # no change"))
    for b, order in changes.items():
        print(f"{b} = {json.dumps(order)}")
    if a.out:
        with open(a.out, "w") as f:
            json.dump({str(b): o for b, o in changes.items()}, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
