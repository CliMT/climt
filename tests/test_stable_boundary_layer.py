"""climt.StableBoundaryLayer: Louis (1979) with a long stable tail.

Stability functions (Louis 1979 eqs. 14, 15, 20, 22, 24) and the component's
surface-flux modes, budgets and behaviour under strong stability.
"""
import numpy as np
import pytest

from climt._components.stable_boundary_layer.stability import (
    interior_c, mixing_length, stability_function, surface_c)

B = 9.4


# ------------------------------------------------------ stability functions

@pytest.mark.parametrize("long_tail", [True, False])
def test_F_is_one_at_neutral(long_tail):
    assert stability_function(0.0, 1.0, B, long_tail) == pytest.approx(1.0)


@pytest.mark.parametrize("long_tail", [True, False])
def test_F_slope_is_continuous_at_zero(long_tail):
    eps = 1e-6
    c = 0.0   # c * sqrt(|Ri|) -> 0 at neutral, so the unstable slope is -b
    stable = (stability_function(eps, c, B, long_tail) - 1.0) / eps
    unstable = (1.0 - stability_function(-eps, c, B, long_tail)) / eps
    assert stable == pytest.approx(-B, rel=1e-3)
    assert unstable == pytest.approx(-B, rel=1e-3)


def test_louis1979_tail_matches_eq_15():
    assert stability_function(1.0, 1.0, B, False) == pytest.approx(1.0 / (1.0 + 4.7) ** 2)


def _flux_proxy(dtheta, long_tail, z=100.0, U=5.0, theta=250.0, g=9.80665):
    Ri = g * z * dtheta / (theta * U * U)
    return stability_function(Ri, 1.0, B, long_tail) * dtheta


def test_long_tail_flux_grows_with_inversion():
    dtheta = np.linspace(1.0, 80.0, 200)
    long_tail = np.array([_flux_proxy(d, True) for d in dtheta])
    assert np.all(np.diff(long_tail) > 0)
    louis = np.array([_flux_proxy(d, False) for d in dtheta])
    assert np.all(np.diff(louis[dtheta > 1.5]) < 0)


def test_free_convection_limit_keeps_the_flux_finite():
    # F ~ sqrt(|Ri|) for Ri -> -inf, and Ri ~ 1/U^2, so F * U tends to a constant.
    c = surface_c(3.35e-3, 100.0, 0.1, B, 7.4)
    values = []
    for U in (1e-1, 1e-2, 1e-3):
        Ri = -9.80665 * 100.0 * 5.0 / (300.0 * U * U)
        values.append(stability_function(Ri, c, B, True) * U)
    assert values[2] == pytest.approx(values[1], rel=1e-2)
    assert np.isfinite(values[2])


def test_interior_c_uses_corrected_eq_24():
    c = interior_c(80.0, 1000.0, 500.0, B, 7.4)
    assert c == pytest.approx(0.0693, rel=1e-2)


def test_mixing_length_is_blackadar():
    assert mixing_length(1000.0, 0.4, 100.0) == pytest.approx(400.0 / 5.0)
    assert mixing_length(1.0, 0.4, 100.0) == pytest.approx(0.4, rel=1e-2)
