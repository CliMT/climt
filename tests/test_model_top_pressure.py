"""The model top's pressure is part of the grid, not a constant."""
import numpy as np
import pytest
import sympl

import climt
from climt._core.initialization import (
    HybridSigmaPressureDiagnosticComponent, top_of_model_pressure)


@pytest.mark.parametrize("p_top", [20.0, 500.0])
def test_grid_carries_the_top_pressure(p_top):
    grid = climt.get_grid(nz=10, p_toa_in_Pa=p_top)
    a = grid["atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels"].values
    b = grid["atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels"].values
    assert top_of_model_pressure(a, b) == p_top
    p_int = grid["air_pressure_on_interface_levels"].values
    np.testing.assert_allclose(p_int[-1], p_top, rtol=1e-12)
    np.testing.assert_allclose(p_int[0], grid["surface_air_pressure"].values, rtol=1e-12)


def test_one_grid_does_not_change_another():
    # The top pressure used to be a global constant that get_grid overwrote.
    first = climt.get_grid(nz=10, p_toa_in_Pa=500.0)
    climt.get_grid(nz=10, p_toa_in_Pa=20.0)
    diagnosed = HybridSigmaPressureDiagnosticComponent()(first)
    np.testing.assert_allclose(
        diagnosed["air_pressure_on_interface_levels"].values[-1], 500.0, rtol=1e-12)


def test_top_pressure_is_not_a_constant():
    with pytest.raises(Exception):
        sympl.get_constant("top_of_model_pressure", "Pa")


def test_nonzero_top_b_is_refused():
    with pytest.raises(ValueError, match="b coordinate"):
        top_of_model_pressure(np.array([0.0, 20.0]), np.array([1.0, 0.1]))
