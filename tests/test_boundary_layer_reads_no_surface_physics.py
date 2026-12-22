"""The boundary layers know the surface only through the fluxes it applied.

AGENTS.md, "What crosses a component boundary": a boundary layer does not compute the
surface's humidity or evaporation efficiency, and does not take a flux correction.
"""
import inspect

import pytest

import climt
from climt._components.land_ice.surface import LandIceSurface
from climt._components.second_best.component import SecondBEST
from climt._components.simple_boundary_layer import component as simple_module
from climt._components.stable_boundary_layer import component as stable_module
from climt._components.stable_boundary_layer import kernels_jax

FORBIDDEN = ("huang_q_sat", "surface_evaporation_efficiency", "_correction",
             "_with_response")


@pytest.mark.parametrize("module", [simple_module, stable_module, kernels_jax])
def test_boundary_layer_reads_no_surface_physics(module):
    source = inspect.getsource(module)
    for word in FORBIDDEN:
        assert word not in source, "{} mentions {}".format(module.__name__, word)


@pytest.mark.parametrize("layer", [climt.SimpleBoundaryLayer, climt.StableBoundaryLayer])
def test_no_coupled_flux_mode(layer):
    with pytest.raises(ValueError):
        layer(surface_fluxes="coupled")


def test_surfaces_have_no_state_flux_mode():
    with pytest.raises(TypeError):
        SecondBEST(surface_fluxes="state")
    with pytest.raises(ValueError):
        LandIceSurface(implicit_fluxes="state")
