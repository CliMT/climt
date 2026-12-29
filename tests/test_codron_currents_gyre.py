"""The mixed layer's own currents make a wind-driven gyre with a western boundary current."""
import numpy as np
import pytest

from climt._components.codron_ocean.kernels import OceanParameters, wind_mass_fluxes
from tests.codron_basin import basin, spin_up, stommel
from tests.jax_cases import planet


def _rms_error(value, exact):
    return np.sqrt(np.mean((value - exact)**2) / np.mean(exact**2))


@pytest.fixture(scope="module")
def gyre():
    b = basin(friction=1e-5)
    return b, spin_up(b, years=8)


def test_western_boundary_current_spins_up_to_stommels_solution(gyre):
    b, history = gyre
    exact, final = stommel(b), history.north[-1]
    middle = b.distance.size // 2
    # The middle of the basin waits for the Rossby wave from the east: year 1 is too early for it.
    assert abs(history.north[0][middle]) < 0.35 * abs(exact[middle])
    # The current is on the western side, against the interior's flow, and carries what the interior does.
    assert np.argmax(np.abs(final)) == 0 and final[0] > 0 > final[middle]
    assert abs(final.sum()) < 0.01 * np.abs(final).sum()
    assert _rms_error(final, exact) < 0.02


def test_a_weaker_friction_makes_the_current_narrower():
    b = basin(friction=3e-6)
    final = spin_up(b, years=8).north[-1]
    assert _rms_error(final, stommel(b)) < 0.05


def test_spin_up_keeps_the_heat(gyre):
    b, history = gyre

    def heat(ts, td):
        p = b.params
        return np.sum(b.grid.area * b.grid.sea * (p.mixed_layer_depth * ts + p.deep_layer_depth * td))

    assert abs(heat(history.ts[0], history.td[0]) / heat(b.ts, b.td) - 1) < 1e-12


def test_codrons_own_flux_has_no_gyre():
    b = basin(friction=1e-5)
    north, _ = wind_mass_fluxes(b.tau_x, 0 * b.tau_x, b.grid, b.params)
    assert np.abs(north[b.row]).max() < 0.01 * np.abs(stommel(b)).max()


def test_shallow_water_refuses_other_condensibles():
    with planet("titan"), pytest.raises(ValueError, match="sea water"):
        OceanParameters(shallow_water=True)


def test_shallow_water_refuses_a_switched_off_wind():
    with pytest.raises(ValueError, match="ekman"):
        OceanParameters(shallow_water=True, ekman=False)
