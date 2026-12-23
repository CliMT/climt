"""Does CORK, with a table built from a written recipe, give the fluxes the optimizer
predicted for the layout? One synthetic column whose layers lie on the table's nodes, so
that interpolation has no part in it.

The band edges are a multiple of 2 cm-1 apart, the spacing of the coarse grid of the line sum
(data/lbl.py). The builder samples a separate gas band by band, the optimizer over the whole
range, so other edges move that grid and with it k in the line wings: 0.003 W m-2 at most on a
real column with 14 bands."""
import numpy as np
import pytest
from sympl import get_constant

from climt import get_default_state, get_grid
from climt._components.cork import CorkLongwaveRadiation
from climt._components.cork.optics.correlated_k import load_k_table
from climt._components.cork.optics.minor_gases import (MINOR_GAS_STATE_NAME, band_mask, mass_ratio,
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


def runtime_net_flux(table, p):
    """Up minus down of CORK on ``p``, top of the atmosphere first. The builder's molar
    mass of CH4 is 16.04, the runtime's 16.043: the state holds the same mass of gas."""
    comp = CorkLongwaveRadiation(optics="correlated_k", table=table)
    state = get_default_state([comp], grid_state=get_grid(nx=1, ny=1, nz=4))
    x, r = p.vmr["H2O"], mass_ratio("H2O")
    values = {"air_pressure": p.p_mid, "air_pressure_on_interface_levels": p.p_int,
              "air_temperature": p.T_mid, "specific_humidity": x * r / (x * r + 1.0 - x),
              "mole_fraction_of_carbon_dioxide_in_air": p.vmr["CO2"],
              **{MINOR_GAS_STATE_NAME[g]: p.vmr[g] * MOLAR_MASS_G[g] / MOLAR_MASS_G["air"]
                 / mass_ratio(g) for g in SEPARATE}}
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
