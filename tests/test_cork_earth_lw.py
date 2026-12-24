"""The Earth longwave tables against line-by-line on one moist tropical column.

``data/earth_tropical_column_lw.npz`` holds the column (30 levels, 300 K at the ground, ground first)
and the line-by-line answers in W m^-2, each a pair: the outgoing flux at the top and the downward
flux at the ground, today and what doubling one gas adds. They are ``kfit_gases.py``'s
monochromatic column (scripts/experiments/spectral), which had no part in choosing the tables' bands.
"""
from pathlib import Path

import numpy as np
import pytest

import climt
from climt._components.cork.optics import minor_gases as mg

COLUMN = np.load(Path(__file__).parent / "data" / "earth_tropical_column_lw.npz")
GASES = ("CO2", "O3", "CH4", "N2O")


@pytest.fixture(scope="module")
def fluxes():
    lw = climt.CorkLongwaveRadiation(optics="correlated_k")      # the default table, earth_lw
    state = climt.get_default_state([lw], grid_state=climt.get_grid(
        nx=1, ny=1, nz=COLUMN["air_pressure"].size))
    for name in ("air_pressure", "air_pressure_on_interface_levels", "air_temperature",
                 "specific_humidity"):
        state[name].values[:, 0, 0] = COLUMN[name]
    state["surface_temperature"].values[:] = COLUMN["surface_temperature"]
    state["surface_longwave_emissivity"].values[:] = 1.0

    def run(doubled=None):
        for gas in GASES:
            state[mg.MINOR_GAS_STATE_NAME[gas]].values[:, 0, 0] = COLUMN[gas] * (1 + (gas == doubled))
        _, d = lw(state)
        return np.array([d["upwelling_longwave_flux_in_air"].values[-1, 0, 0],
                         d["downwelling_longwave_flux_in_air"].values[0, 0, 0]])
    return run


def test_fluxes_today(fluxes):
    np.testing.assert_allclose(fluxes(), COLUMN["line_by_line_today"], atol=0.7)


@pytest.mark.parametrize("gas, ground_error", [("CO2", 0.2), ("O3", 0.1), ("CH4", 0.1), ("N2O", 0.1)])
def test_doubling_a_gas(fluxes, gas, ground_error):
    """Until 24 Dec 2026 the band 1080-1250 cm^-1, where CH4 absorbs only at the top, made doubled
    CH4 add 0.40 W m^-2 at the ground of this column instead of 0.21. Doubled CO2 adds 1.47."""
    top, ground = fluxes(gas) - fluxes() - COLUMN[f"line_by_line_{gas}"]
    assert abs(top) < 0.3
    assert abs(ground) < ground_error
