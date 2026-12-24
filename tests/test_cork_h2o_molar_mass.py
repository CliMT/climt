"""CORK's H2O axis takes a mole fraction, and turns specific humidity into one with
the planet's dry-air molar mass M_dry, read at each call:

    x = q / (q + (1 - q) M_H2O / M_dry).

So the same q in heavier air is a larger mole fraction. The test: under a planet's
M_dry, humidity q must give the fluxes that Earth's 28.97 g/mol gives for the
humidity q' of the same mole fraction, q' = x r / (1 - x + x r) with r = M_H2O / 28.97.
The k tables are per kg of air, so nothing else depends on q.
"""
import numpy as np
import pytest
from sympl import set_constant

from climt import (CorkLongwaveRadiation, CorkShortwaveRadiation, get_default_state,
                   get_grid)
from climt._core.constants import CLIMT_CONSTANTS

NLEV, NCOL = 20, 2
M_H2O = CLIMT_CONSTANTS["molar_mass_of_water_vapor"][0]
FLUXES = {
    "lw": ("upwelling_longwave_flux_in_air", "downwelling_longwave_flux_in_air"),
    "sw": ("upwelling_shortwave_flux_in_air", "downwelling_shortwave_flux_in_air"),
}


def mars_air():
    set_constant("molar_mass_of_dry_air", 43.34, "g/mol")
    set_constant("gas_constant_of_dry_air", 191.8, "J/kg/K")


def earth_humidity_of_the_same_mole_fraction(q, m_dry):
    x = q / (q + (1.0 - q) * M_H2O / m_dry)
    r = M_H2O / 28.97
    return x * r / (1.0 - x + x * r)


def make(kind):
    if kind == "lw":
        comp = CorkLongwaveRadiation(optics="correlated_k", table="earth_low_res_lw")
    else:
        # Water is this table's only runtime gas: the mass of O3, O2 or CH4 follows M_dry too.
        comp = CorkShortwaveRadiation(optics="correlated_k", table="trappist1e_hab1_sw_g2")
    state = get_default_state([comp], grid_state=get_grid(nx=NCOL, ny=1, nz=NLEV))
    q = np.logspace(-2, -6, NLEV)[:, None, None] * np.ones((1, 1, NCOL))
    state["specific_humidity"].values[:] = q
    if kind == "sw":
        state["solar_zenith_angle"].values[:] = 0.6
    return comp, state


def numpy_fluxes(kind, comp, state):
    _, diags = comp(state)
    return {name: diags[name].values.copy() for name in FLUXES[kind]}


def jax_fluxes(kind, comp, state):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    from climt._core.util import numpy_version_of
    raw = numpy_version_of(state)
    _, diags = comp.array_call({p.get("alias", name): jax.numpy.asarray(raw[name])
                                for name, p in comp.input_properties.items()})
    return {name: np.asarray(diags[name]) for name in FLUXES[kind]}


@pytest.mark.parametrize("kind, path", [("lw", "numpy"), ("lw", "jax"), ("sw", "numpy"), ("sw", "jax")])
def test_the_h2o_mole_fraction_follows_the_planets_air(kind, path):
    run = jax_fluxes if path == "jax" else numpy_fluxes
    comp, state = make(kind)
    q = state["specific_humidity"].values.copy()
    earth = run(kind, comp, state)

    state["specific_humidity"].values[:] = earth_humidity_of_the_same_mole_fraction(q, 43.34)
    want = run(kind, comp, state)
    state["specific_humidity"].values[:] = q
    mars_air()
    got = run(kind, comp, state)        # the same component: M_dry is read at the call

    for name in FLUXES[kind]:
        np.testing.assert_allclose(got[name].reshape(want[name].shape), want[name],
                                   rtol=1e-9, atol=1e-9, err_msg=name)
    change = max(np.abs(got[n].reshape(earth[n].shape) - earth[n]).max() for n in FLUXES[kind])
    assert change > 0.05                # the test can tell the two conversions apart
