"""Does CORK, with a table built from a written recipe, give the fluxes the optimizer
predicted for the layout? One synthetic column whose layers lie on the table's nodes, so
that interpolation has no part in it.

The band edges are a multiple of 2 cm-1 apart, the spacing of the coarse grid of the line sum
(data/lbl.py). The builder samples a separate gas band by band, the optimizer over the whole
range, so other edges move that grid and with it k in the line wings: 0.003 W m-2 at most on a
real column with 14 bands."""
from pathlib import Path

import numpy as np
import pytest
from sympl import get_constant, set_constant

import climt
from climt import get_default_state, get_grid
from climt._components.cork import CorkLongwaveRadiation
from climt._components.cork.common import MOLAR_MASS_NAMES, molar_mass_ratio
from climt._components.cork.optics.correlated_k import load_k_table
from climt._components.cork.optics.minor_gases import (MINOR_GAS_STATE_NAME, band_mask,
                                                       minor_gas_names)
from scripts.spectral.cork.build import build
from scripts.spectral.cork.planck_fraction import build_uniform_planck_fraction
from scripts.spectral.data import continua
from scripts.spectral.data.kappa import MOLAR_MASS_G
from scripts.spectral.optimize.absorption import load_absorption, resolve_recipe
from scripts.spectral.optimize.intervals import (interval_error, interval_errors, layout_error,
                                                 prepare_column)
from scripts.spectral.optimize.profiles import Profile
from scripts.spectral.optimize.recipes import write_recipe
from scripts.spectral.optimize.settings import OptimizeSettings
from scripts.spectral.recipe import load

from .conftest import recipe_from

T = [215.0, 238.0, 262.0, 288.0]            # top of the atmosphere first
P = [1.5e4, 3.5e4, 6.5e4, 9.0e4]
WATER = [1e-7, 1e-6, 1e-5, 4e-5]            # volume mixing ratios
RECIPE = f"""
format = "cork"
kind = "lw"
name = "five"
[bands]
edges_cm1 = [600.0, 700.0]
[lines.H2O]
cutoff_cm1 = 25.0
[lines.CO2]
cutoff_cm1 = 50.0
[lines.N2O]
cutoff_cm1 = 50.0
[lines.O3]
cutoff_cm1 = 50.0
[lines.CH4]
cutoff_cm1 = 50.0
[cork]
ngpt = 2
dnu_cm1 = 0.1
background_gas = "air"
composition = {{}}
T_grid_K = {T + [297.0]}
p_grid_Pa = {P}
h2o_vmr_grid = {WATER}
co2_vmr_grid = [1e-6, 4e-6]
[optimize]
profiles_search = ["a.npz"]
quadratures = [4, [3, 0.9, 2]]
"""
SEPARATE = ("N2O", "O3", "CH4")             # in the order of the [lines] tables
EDGES = np.array([600.0, 630.0, 666.0, 700.0])
# in which bands: N2O in the last, O3 in the first two, CH4 in the last two
STORED = np.array([[0, 1, 0], [0, 1, 1], [1, 0, 1]], bool)


def profile_on_nodes():
    vmr = {"H2O": np.array(WATER), "CO2": np.full(4, 4e-6), "O3": np.array([8e-6, 2e-6, 1e-6, 1e-6]),
           "CH4": np.full(4, 6e-6), "N2O": np.full(4, 3e-6)}
    return Profile(name="nodes", p_mid=np.array(P), p_int=np.array([5e3, 2.5e4, 5e4, 8e4, 1e5]),
                   T_mid=np.array(T), T_surface=297.0, vmr=vmr,
                   gravity=get_constant("gravitational_acceleration", "m/s^2"),
                   heat_capacity=1004.0, zenith_angle=None, surface_albedo=None)


def runtime_net_flux(table, p, separate=SEPARATE):
    """Up minus down of CORK on ``p``, top of the atmosphere first. The builder's molar mass
    of N2O is 44.0128, the runtime's 44.013: the state holds the same mass of gas."""
    comp = CorkLongwaveRadiation(optics="correlated_k", table=table)
    state = get_default_state([comp], grid_state=get_grid(nx=1, ny=1, nz=4))
    values = {"air_pressure": p.p_mid, "air_pressure_on_interface_levels": p.p_int,
              "air_temperature": p.T_mid,
              **{MINOR_GAS_STATE_NAME[g]: p.vmr[g] * MOLAR_MASS_G[g]
                 / get_constant(MOLAR_MASS_NAMES[g.lower()], "g/mol")
                 for g in separate}}
    if "H2O" in p.vmr:
        x, r = p.vmr["H2O"], molar_mass_ratio("h2o")
        values["specific_humidity"] = x * r / (x * r + 1.0 - x)
        values["mole_fraction_of_carbon_dioxide_in_air"] = p.vmr["CO2"]
    assert set(values) | {"surface_temperature"} == {
        n for n in comp.input_properties if "longwave" not in n}
    for name, v in values.items():
        state[name].values[:] = v[::-1, None, None]
    state["surface_temperature"].values[:] = p.T_surface
    d = comp(state)[1]
    return (d["upwelling_longwave_flux_in_air"].values
            - d["downwelling_longwave_flux_in_air"].values)[::-1, 0, 0]


@pytest.mark.parametrize("decoupled", [False, True])
@pytest.mark.parametrize("quadrature", [0, 1])
def test_a_built_table_gives_the_predicted_fluxes(tmp_path, synthetic_absorption, monkeypatch,
                                                  decoupled, quadrature):
    """Line-by-line plus the predicted error, at every interface. The optimizer sums the
    Planck function over the wavenumbers of a band, the builder integrates it between the
    band's edges; that is the only difference allowed here."""
    monkeypatch.setattr(continua, "mtckd_foreign_k",        # strong enough to matter
                        lambda nu, p, T, **kw: 1e-4 * p / T * np.asarray(nu))
    base = recipe_from(tmp_path, RECIPE.replace(
        "[cork]\n", f"[cork]\ndecouple_continuum = {str(decoupled).lower()}\n"))
    s, axes, p = OptimizeSettings.from_recipe(base), ("H2O", "CO2"), profile_on_nodes()
    ab = load_absorption(resolve_recipe(base), p, tmp_path / "cache")
    stored = np.zeros((3, 4, 3), bool)
    stored[np.arange(3), np.arange(1, 4)] = STORED
    layout = tuple((i, i + 1, quadrature) for i in range(3))
    errors = interval_errors([p], [ab], s, axes, EDGES, 1, stored=stored)
    predicted = (layout_error(errors, layout) + errors.lbl)[0, 0]

    write_recipe(base, layout, EDGES, s.quadratures[quadrature], axes, stored, tmp_path / "out.toml")
    r = load(str(tmp_path / "out.toml"))
    assert r.minor_gases == {"N2O": [2], "O3": [0, 1], "CH4": [1, 2]}
    table = build(r, str(tmp_path / "built"))
    t = load_k_table(table)
    assert minor_gas_names(t) == list(SEPARATE)
    np.testing.assert_array_equal(band_mask(t), STORED.T)
    got = runtime_net_flux(table, p)

    column = prepare_column(p, ab, s, axes, EDGES, removals=False)
    ref, sigma = column.reference, get_constant("stefan_boltzmann_constant", "W/m^2/K^4")

    def integral(T):                        # (T, band), W m-2
        T = np.atleast_1d(T)
        return (build_uniform_planck_fraction(EDGES, 1, T)[:, 0] * sigma * T ** 4).T

    source, surface = integral(p.T_mid), integral(p.T_surface)[0]
    # no interface can differ by more than the bands' largest sources do, up and down
    apart = 2 * np.abs(np.vstack([ref.source - source, ref.surface - surface])).max(0).sum()
    assert np.abs(predicted - errors.lbl[0, 0]).max() > 100 * apart
    np.testing.assert_allclose(got, predicted, atol=apart)
    ref.source, ref.surface = source, surface
    ref.lbl[:] = 0.0                        # so an error is the correlated-k flux itself
    same_source = sum(interval_error(column, i, i + 1, STORED[i])[quadrature, 0] for i in range(3))
    np.testing.assert_allclose(got, same_source, atol=2e-5)


DRY = f"""
format = "cork"
kind = "lw"
name = "dry"
[bands]
edges_cm1 = [300.0, 400.0]
[lines.CH4]
cutoff_cm1 = 50.0
[lines.O3]
cutoff_cm1 = 50.0
[cork]
ngpt = 2
dnu_cm1 = 0.1
background_gas = "N2"
composition = {{}}
T_grid_K = [94.0, 120.0, 150.0, 175.0]
p_grid_Pa = {P}
[optimize]
profiles_search = ["a.npz"]
quadratures = [4, [3, 0.9, 2]]
"""
N2_CIA = f"""
[continua.N2-N2]
source = "hitran_cia"
file = "{Path(climt.__file__).parent / '_data/cork/cia/N2-N2_2021.cia'}"
[continua.N2-N2.cork]
vmr = [1.0, 1.0]
"""
DRY_STORED = np.array([[1, 0], [1, 1], [0, 1]], bool)       # CH4 in the first two bands


@pytest.mark.parametrize("air", ["transparent", "collision-induced absorption"])
@pytest.mark.parametrize("quadrature", [0, 1])
def test_a_table_without_a_water_axis_gives_the_predicted_fluxes(tmp_path, synthetic_absorption,
                                                                 air, quadrature):
    """As above for nitrogen air and no water: prediction, builder and CORK. The state has no
    humidity, and the gas masses follow the molar mass of nitrogen."""
    cia = N2_CIA if air != "transparent" else ""
    base = recipe_from(tmp_path, DRY.replace("[cork]\n", cia + "[cork]\n"))
    s, axes, edges = OptimizeSettings.from_recipe(base), (), np.array([300.0, 330.0, 366.0, 400.0])
    assert s.axis_sets == [()]
    p = Profile(name="dry", p_mid=np.array(P), p_int=np.array([5e3, 2.5e4, 5e4, 8e4, 1e5]),
                T_mid=np.array([175.0, 150.0, 120.0, 94.0]), T_surface=94.0,
                vmr={"CH4": np.array([1e-7, 3e-7, 1e-6, 1e-6]), "O3": np.array([1e-6, 3e-7, 1e-7, 1e-7])},
                gravity=1.352, heat_capacity=1040.0, zenith_angle=None, surface_albedo=None)
    ab = load_absorption(resolve_recipe(base), p, tmp_path / "cache")
    assert ab.background.any() == bool(cia)
    stored = np.zeros((3, 4, 2), bool)
    stored[np.arange(3), np.arange(1, 4)] = DRY_STORED
    layout = tuple((i, i + 1, quadrature) for i in range(3))

    write_recipe(base, layout, edges, s.quadratures[quadrature], axes, stored, tmp_path / "out.toml")
    r = load(str(tmp_path / "out.toml"))
    assert r.minor_gases == {"CH4": [0, 1], "O3": [1, 2]} and r.h2o_vmr_grid is None
    table = build(r, str(tmp_path / "built"))
    t = load_k_table(table)
    assert t["k_coefficients"].ndim == 5 and t["k_coefficients"].any() == bool(cia)

    column = prepare_column(p, ab, s, axes, edges, removals=False)
    ref, sigma = column.reference, get_constant("stefan_boltzmann_constant", "W/m^2/K^4")
    for name, T_ in (("source", p.T_mid), ("surface", np.array([p.T_surface]))):    # the builder's
        x = (build_uniform_planck_fraction(edges, 1, T_)[:, 0] * sigma * T_ ** 4).T
        setattr(ref, name, x if name == "source" else x[0])
    ref.lbl[:] = 0.0                        # so an error is the correlated-k flux itself
    predicted = sum(interval_error(column, i, i + 1, DRY_STORED[i])[quadrature, 0] for i in range(3))

    set_constant("gravitational_acceleration", 1.352, "m/s^2")
    earth_air = runtime_net_flux(table, p, ("CH4", "O3"))
    set_constant("molar_mass_of_dry_air", 28.014, "g/mol")
    got = runtime_net_flux(table, p, ("CH4", "O3"))
    np.testing.assert_allclose(got, predicted, atol=1e-5)
    assert np.abs(earth_air - predicted).max() > 1e-2       # so the molar mass is seen here
