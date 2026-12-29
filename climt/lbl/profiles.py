"""Standard atmospheres to try the line-by-line code on."""
from pathlib import Path

import numpy as np

_DATA = Path(__file__).resolve().parents[1] / "_data" / "lbl"


def mls():
    """The mid-latitude summer atmosphere of McClatchey et al. (1972).

    A dictionary, surface first: ``p`` (Pa), ``T`` (K), ``q`` (specific
    humidity), ``o3_vmr`` (mole fraction), and ``T_surface`` and ``p_surface``.
    Made by ``scripts/lbl/make_mls_profile.py``.
    """
    with np.load(_DATA / "mls.npz") as f:
        out = {name: f[name] for name in ("p", "T", "q", "o3_vmr")}
        return {**out, "T_surface": float(f["T_surface"]), "p_surface": float(f["p_surface"])}
