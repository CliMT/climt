import copy
import os

import numpy as np
import pytest

from scripts.spectral.data import continua, mtckd
from scripts.spectral.recipe import load

from ..conftest import SyntheticFetch

EARTH5 = """
format = "cork"
kind = "lw"
name = "earth5"
[bands]
edges_cm1 = [10.0, 600.0, 800.0, 3250.0]
[lines.H2O]
cutoff_cm1 = 25.0
[lines.CO2]
cutoff_cm1 = 100.0
[lines.O3]
cutoff_cm1 = 100.0
[lines.CH4]
cutoff_cm1 = 100.0
[lines.N2O]
cutoff_cm1 = 100.0
[cork]
ngpt = 4
dnu_cm1 = 0.1
background_gas = "air"
composition = {}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [1e3, 1e5]
h2o_vmr_grid = [1e-6, 1e-2]
co2_vmr_grid = [1e-5, 1e-2]
[optimize]
profiles_search = ["profiles/a.npz", "/data/b.npz"]
profiles_held_out = ["profiles/c.npz"]
"""

TITAN = """
format = "cork"
kind = "lw"
name = "titan"
[bands]
edges_cm1 = [10.0, 600.0, 3250.0]
[lines.CH4]
cutoff_cm1 = 100.0
[cork]
ngpt = 2
dnu_cm1 = 0.5
background_gas = "N2"
composition = {}
T_grid_K = [70.0, 200.0]
p_grid_Pa = [1e3, 1e5]
[optimize]
profiles_search = ["titan.npz"]
"""


def write_spectrum(path, wavenumber, absorption):
    """A cloud spectrum file (optimize/clouds.py); returns its path."""
    nu = np.asarray(wavenumber, dtype=float)
    np.savez(path, wavenumber_cm1=nu,
             mass_absorption_coefficient_m2_kg1=np.broadcast_to(np.asarray(absorption, float),
                                                                nu.shape))
    return path


def recipe_from(tmp_path, text):
    path = tmp_path / "recipe.toml"
    path.write_text(text)
    return load(str(path))


@pytest.fixture
def earth5_recipe(tmp_path):
    return recipe_from(tmp_path, EARTH5)


@pytest.fixture
def titan_recipe(tmp_path):
    return recipe_from(tmp_path, TITAN)


@pytest.fixture
def titan_recipe_ch4_in_composition(tmp_path):
    return recipe_from(tmp_path, TITAN.replace("composition = {}", "composition = {CH4 = 0.05}"))


@pytest.fixture(scope="session")
def _default_state():
    import climt

    grid = climt.get_grid(nx=1, ny=1, nz=12)
    return climt.get_default_state([climt.RRTMGLongwave()], grid_state=grid)


@pytest.fixture
def one_column_state(_default_state):
    """A climt state on a 1 x 1 grid, surface first, with varying T, q and O3."""
    state = copy.deepcopy(_default_state)
    p = state["air_pressure"].values
    assert p.ravel()[0] > p.ravel()[-1]
    state["air_temperature"].values[:] = 200.0 + 90.0 * p / p.max()
    state["specific_humidity"].values[:] = 0.015 * (p / p.max()) ** 3
    state["mole_fraction_of_ozone_in_air"].values[:] = 1e-6 * np.linspace(0.01, 5, p.size).reshape(p.shape)
    return state


@pytest.fixture
def synthetic_absorption(tmp_path, monkeypatch):
    """Synthetic lines for every molecule but O2 (7), which has none, and
    MT_CKD coefficients of a realistic size. No network, no shared cache."""
    hapi = pytest.importorskip("hapi")
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "hitran_cache"))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)      # the fetch is faked
    fetch = SyntheticFetch()

    def fetch_by_ids(table, ids, numin, numax, **kw):
        if hapi.ISO[(7, 1)][0] in ids:
            open(os.path.join(hapi.VARIABLES["BACKEND_DATABASE_NAME"], table + ".data"),
                 "w").close()
        else:
            fetch(table, ids, numin, numax)
    monkeypatch.setattr(hapi, "fetch_by_ids", fetch_by_ids)
    monkeypatch.setattr(mtckd, "mtckd_path", lambda offline=None: tmp_path / "unused.nc")
    monkeypatch.setattr(continua, "mtckd_self_k",
                        lambda nu, T, **kw: 0.5 * (300.0 / T) ** 4 * (700.0 / np.asarray(nu)))
    monkeypatch.setattr(continua, "mtckd_foreign_k",
                        lambda nu, p, T, **kw: 1e-8 * p / T * np.asarray(nu))
