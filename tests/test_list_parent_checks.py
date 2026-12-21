"""The consumers of a ``diagnostics=`` drag list make the same checks as the other list parents:
a member may not write a field the parent writes or an input the list does not supply, and a list
given in a mode that does not use it is refused. ``CoupledSurface``'s drag list is checked too."""

import numpy as np
import pytest
import sympl
from sympl import DiagnosticComponent

from climt import BucketHydrology, ConstantDrag, CoupledSurface, DataOcean, LandIceSurface, Surface
from climt._components.sea_ice_itd.component import ThicknessDistributionSeaIce

from .test_surfaces import Recorder, earth_state, sst_dataset


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def writer(name, units="dimensionless"):
    """A list member that writes ``name``."""
    class Writer(DiagnosticComponent):
        input_properties = {}
        diagnostic_properties = {name: {"dims": ["*"], "units": units}}

        def array_call(self, state):
            return {name: np.zeros(1)}
    return Writer()


def _bucket(diagnostics):
    return BucketHydrology(diagnostics=diagnostics)


def _ocean(diagnostics):
    return DataOcean(sst_dataset(), compute_fluxes=True, diagnostics=diagnostics)


def _land_ice(diagnostics):
    return LandIceSurface(implicit_fluxes=True, diagnostics=diagnostics)


def _ice(diagnostics):
    return ThicknessDistributionSeaIce(diagnostics=diagnostics)


PARENTS = [("BucketHydrology", _bucket), ("DataOcean", _ocean), ("LandIceSurface", _land_ice),
           ("ThicknessDistributionSeaIce", _ice)]


@pytest.mark.parametrize("name,build", PARENTS)
def test_member_writing_a_parent_input_is_refused(name, build):
    with pytest.raises(ValueError, match="air_temperature.*{}".format(name)):
        build([ConstantDrag(), writer("air_temperature", "degK")])


@pytest.mark.parametrize("name,build", PARENTS)
def test_member_writing_a_parent_output_is_refused(name, build):
    output = {"BucketHydrology": "precipitation_rate", "DataOcean": "surface_temperature",
              "LandIceSurface": "land_ice_ground_heat_flux",
              "ThicknessDistributionSeaIce": "sea_ice_energy_residual"}[name]
    with pytest.raises(ValueError, match="{}.*{}".format(output, name)):
        build([ConstantDrag(), writer(output, "W m^-2")])


@pytest.mark.parametrize("name,build", PARENTS)
def test_the_default_list_and_a_drag_member_are_accepted(name, build):
    build(None)
    build([ConstantDrag(0.002)])


def test_list_in_a_mode_that_does_not_use_it_is_refused():
    with pytest.raises(ValueError, match="DataOcean.*ignored"):
        DataOcean(sst_dataset(), diagnostics=[ConstantDrag()])
    for implicit in (False, "state"):
        with pytest.raises(ValueError, match="LandIceSurface.*ignored"):
            LandIceSurface(implicit_fluxes=implicit, diagnostics=[ConstantDrag()])
    with pytest.raises(ValueError, match="ThicknessDistributionSeaIce.*ignored"):
        ThicknessDistributionSeaIce(implicit_surface_flux=True, diagnostics=[ConstantDrag()])


def test_coupled_surface_drag_list_is_checked_at_construction():
    for name in ("evaporation_rate", "surface_upward_latent_heat_flux", "surface_temperature"):
        with pytest.raises(ValueError, match="{}.*CoupledSurface".format(name)):
            CoupledSurface([Surface(Recorder(), "sea")], diagnostics=[writer(name, "W m^-2")])
    CoupledSurface([Surface(Recorder(), "sea")], diagnostics=[ConstantDrag(0.002)])


def test_coupled_surface_without_a_drag_names_it():
    state, sea, land, ice = earth_state()
    state.pop("surface_drag_coefficient_for_heat_in_air", None)
    surface = CoupledSurface([Surface(Recorder(), "sea"), Surface(Recorder(), "land"),
                              Surface(Recorder(), "land_ice")], diagnostics=[])
    with pytest.raises(ValueError, match="surface_drag_coefficient_for_heat_in_air"):
        surface.prime(state, recompute=True)
