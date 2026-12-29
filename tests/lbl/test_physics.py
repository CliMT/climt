"""The whole chain, from lines to OLR, on cases whose answer is known."""
import numpy as np
import pytest

pytest.importorskip("hapi")

from climt import LineByLineLongwaveRadiation  # noqa: E402
from climt.lbl import mls_state, planck  # noqa: E402

pytestmark = pytest.mark.usefixtures("synthetic_hitran", "synthetic_mtckd")

GRID = dict(nu_min=500.0, nu_max=900.0, resolution=0.1)
OLR = "outgoing_longwave_radiation_lbl"


def black_body(comp, T):
    nu = comp._optics.nu
    return np.pi * planck(nu, T).sum() * (nu[1] - nu[0])


def test_doubling_co2_lowers_the_olr(synthetic_hitran):
    # weak enough to emit from the troposphere: from the stratosphere, more CO2
    # would mean emission from warmer air above, and a higher OLR
    synthetic_hitran.s_range = (1e-24, 1e-21)
    comp = LineByLineLongwaveRadiation(gases=("CO2",), **GRID)
    olr = [comp(mls_state(comp, n_layers=20, co2=co2))[OLR].values.item()
           for co2 in (4e-4, 8e-4)]
    assert olr[1] < olr[0] - 0.1


def test_isothermal_air_and_ground_emit_as_a_black_body():
    comp = LineByLineLongwaveRadiation(**GRID)
    state = mls_state(comp, n_layers=20)
    state["air_temperature"].values[:] = 260.0
    state["surface_temperature"].values[:] = 260.0
    d = comp(state)
    assert d[OLR].values.item() == pytest.approx(black_body(comp, 260.0), rel=1e-6)
    np.testing.assert_allclose(d["toa_brightness_temperature_spectrum"].values, 260.0, atol=1e-3)


def test_without_absorbers_the_ground_is_seen():
    comp = LineByLineLongwaveRadiation(gases=(), surface_emissivity=0.9, **GRID)
    olr = comp(mls_state(comp, n_layers=20))[OLR].values.item()
    assert olr == pytest.approx(0.9 * black_body(comp, 294.0), rel=1e-12)
