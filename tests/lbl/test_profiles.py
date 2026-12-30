import numpy as np
import pytest

pytest.importorskip("hapi")

from climt.lbl import profiles  # noqa: E402


def test_mid_latitude_summer():
    d = profiles.mls()
    assert d["T_surface"] == 294.0 and d["p_surface"] == 101300.0
    assert np.all(np.diff(d["p"]) < 0)                   # surface first
    assert d["p"].shape == d["T"].shape == d["q"].shape == d["o3_vmr"].shape
    # McClatchey et al. (1972): 14 g/m3 of vapour at the ground, tropopause near 216 K
    assert d["q"][0] == pytest.approx(0.0117, rel=0.05)
    assert d["T"][(d["p"] > 5e3) & (d["p"] < 2e4)].min() == pytest.approx(215.8, abs=1.0)
    assert 5e-6 < d["o3_vmr"].max() < 1.2e-5
    # its ozone column is about 330 Dobson units
    kg = np.trapezoid(d["o3_vmr"][::-1] * 47.998 / 28.97, d["p"][::-1]) / 9.81
    assert kg / 2.1415e-5 == pytest.approx(330.0, rel=0.05)
