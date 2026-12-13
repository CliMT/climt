"""End-to-end build of a toy spectral file (build.py), checked in SOCRATES."""
import json
import os
import textwrap

import numpy as np
import pytest

pytest.importorskip("linepyline")

from scripts.socrates_spectral.build import build  # noqa: E402
from scripts.socrates_spectral.harness import harness  # noqa: E402
from scripts.socrates_spectral.recipe import Recipe  # noqa: E402
from scripts.socrates_spectral.specfile import read_spectral_file  # noqa: E402
from tests.socrates_spectral.conftest import R_AIR, standard_column  # noqa: E402

TOY = """
name = "sp_lw_toy_co2"
source = "thermal"
[bands]
edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]
[grid]
pressures_pa = [1.0e2, 1.0e4, 1.0e5]
temperatures_k = [200.0, 280.0]
[weighting]
kind = "planck"
[lines.CO2]
max_path_kg_m2 = 1.0e5
cutoff_cm1 = 25.0
resolution_cm1 = 0.01
tolerance = 1.0e-3
self_broadening_fractions = [0.0, 1.0]
line_profile = "co2_perrin_hartmann_1989"
[planck_table]
t_min = 1.0
t_max = 500.0
n = 500
"""


@pytest.mark.socrates_harness
def test_build_two_band_toy(tmp_path):
    rpath = tmp_path / "toy.toml"
    rpath.write_text(textwrap.dedent(TOY))
    recipe = Recipe.load(str(rpath))
    out = str(tmp_path / "out")
    path = build(recipe, out)
    assert os.path.exists(path) and os.path.exists(path + "_k")

    spec = read_spectral_file(path)
    assert spec.n_band == 2
    assert spec.gases == [2]
    assert spec.band_gases == [[1], [1]]
    assert spec.lookup_t.shape == (3, 2)
    for g in spec.gas_k:
        assert len(g.k) >= 1
        assert g.lookup.shape == (len(g.k), 3, 2, 2)
        assert np.all(np.isfinite(g.lookup)) and np.all(g.lookup >= 0.0)

    p, t, gases = standard_column()
    with_co2 = harness.column_fluxes("lw", path, p, t, gases, r_gas=R_AIR)
    no_co2 = harness.column_fluxes("lw", path, p, t, {"co2": 0.0}, r_gas=R_AIR)
    olr, olr0 = with_co2["flux_up"][0], no_co2["flux_up"][0]
    print(f"toy OLR with CO2 {olr:.3f}, without {olr0:.3f} W m-2")
    assert np.isfinite(olr) and np.isfinite(olr0)
    assert olr0 - olr > 1.0

    log = json.load(open(os.path.join(out, "sp_lw_toy_co2.build.json")))
    assert [b["band"] for b in log["bands"]] == [1, 2]
    assert os.path.exists(os.path.join(out, "cache", "CO2_b1.npz"))

    # A rebuild reuses the cache and writes the same file.
    text = open(path).read() + open(path + "_k").read()
    build(recipe, out)
    log = json.load(open(os.path.join(out, "sp_lw_toy_co2.build.json")))
    assert all(a["cached"] for b in log["bands"] for a in b["absorbers"])
    assert open(path).read() + open(path + "_k").read() == text
