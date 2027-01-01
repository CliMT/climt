"""Write climt/_data/lbl/mls.npz, the mid-latitude summer atmosphere of
McClatchey et al. (1972), from the copy in the SOCRATES source tree.

    SOCRATES_SRC=... python scripts/lbl/make_mls_profile.py

SOCRATES stores temperature and mass mixing ratios (kg per kg of air).
"""
import os
import re
from pathlib import Path

import numpy as np

SOURCE = "SOCRATES 25.11, data/mcc_profiles/one_km/mls.{t,q,o3}"
OUT = Path(__file__).resolve().parents[2] / "climt" / "_data" / "lbl" / "mls.npz"
# g/mol, SOCRATES's own, which its mass mixing ratios of ozone were made with
M_AIR, M_O3 = 28.966, 47.9982


def read_cdl(path, name):
    """(plev, variable) of a SOCRATES profile, a netCDF file written as text."""
    data = path.read_text().split("data:")[1]

    def grab(var):
        m = re.search(rf"\b{var}\s*=\s*([^;]*);", data)
        return np.array([float(x) for x in m.group(1).replace(",", " ").split()])
    return grab("plev"), grab(name)


def main():
    d = Path(os.environ["SOCRATES_SRC"]) / "data" / "mcc_profiles" / "one_km"
    p, T = read_cdl(d / "mls.t", "t")
    p_q, q = read_cdl(d / "mls.q", "q")
    p_o3, o3 = read_cdl(d / "mls.o3", "o3")
    assert np.array_equal(p, p_q) and np.array_equal(p, p_o3)
    OUT.parent.mkdir(exist_ok=True)
    np.savez(OUT, p=p[::-1], T=T[::-1], q=q[::-1], o3_vmr=o3[::-1] * M_AIR / M_O3,
             T_surface=294.0, p_surface=101300.0, source=SOURCE)
    print(f"wrote {OUT}, {OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
