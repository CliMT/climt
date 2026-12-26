"""The boundary layers know the surface only through the fluxes it applied.

AGENTS.md, "What crosses a component boundary": a boundary layer does not compute the
surface's humidity or evaporation efficiency, and does not take a flux correction.
"""
import inspect
from pathlib import Path

import pytest

import climt
from climt._components.land_ice.surface import LandIceSurface
from climt._components.second_best.component import SecondBEST
from climt._components.simple_boundary_layer import component as simple_module
from climt._components.stable_boundary_layer import component as stable_module
from climt._components.ysu_boundary_layer import component as ysu_module

FORBIDDEN = ("huang_q_sat", "surface_evaporation_efficiency", "_correction",
             "_with_response")


# The JAX twin is read from its file, so that the check runs without JAX too.
SOURCES = [Path(inspect.getfile(simple_module)), Path(inspect.getfile(stable_module)),
           Path(inspect.getfile(stable_module)).with_name("kernels_jax.py"),
           Path(inspect.getfile(stable_module)).with_name("diffusivity.py"),
           *(Path(inspect.getfile(ysu_module)).with_name(name) for name in (
               "component.py", "mixing.py", "closure.py", "fortran.py", "interface.py"))]


@pytest.mark.parametrize("path", SOURCES, ids=lambda p: "/".join(p.parts[-2:]))
def test_boundary_layer_reads_no_surface_physics(path):
    source = path.read_text()
    for word in FORBIDDEN:
        assert word not in source, "{} mentions {}".format(path, word)


@pytest.mark.parametrize("layer", [climt.SimpleBoundaryLayer, climt.StableBoundaryLayer])
def test_no_coupled_flux_mode(layer):
    with pytest.raises(ValueError):
        layer(surface_fluxes="coupled")


def test_surfaces_have_no_state_flux_mode():
    with pytest.raises(TypeError):
        SecondBEST(surface_fluxes="state")
    with pytest.raises(ValueError):
        LandIceSurface(implicit_fluxes="state")
