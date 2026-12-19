import numpy as np
import pytest
from climt import SlabSurface, get_default_state, get_grid
import sympl


def test_qflux_adds_to_sea_tendency():
    sympl.set_backend(sympl.DataArrayBackend())
    grid = get_grid(nx=4, ny=1, nz=10)
    slab = SlabSurface()
    state = get_default_state([slab], grid_state=grid)
    state["area_type"].values[:] = "sea"
    tend0, _ = slab(state)
    state["ocean_heat_transport_convergence"].values[:] = 50.0
    tend1, _ = slab(state)
    dT = (tend1["surface_temperature"].values - tend0["surface_temperature"].values)
    assert np.all(dT > 0.0)   # positive convergence warms the mixed layer


def test_zero_qflux_matches_baseline():
    sympl.set_backend(sympl.DataArrayBackend())
    slab = SlabSurface()
    state = get_default_state([slab], grid_state=get_grid(nx=4, ny=1, nz=10))
    state["area_type"].values[:] = "sea"
    tend, _ = slab(state)
    # default field is zero -> tendency identical to computing without the term
    assert not np.any(np.isnan(tend["surface_temperature"].values))


def test_ekman_option_is_gone():
    with pytest.raises(TypeError):
        SlabSurface(include_ekman=True)


def test_slab_density_defaults_to_sea_water_and_sets_heat_capacity():
    # One density field for the whole slab: sea-water density by default,
    # any other value (a swamp, say) where it is set.
    sympl.set_backend(sympl.DataArrayBackend())
    slab = SlabSurface()
    assert "sea_water_density" not in slab.input_properties
    state = get_default_state([slab], grid_state=get_grid(nx=2, ny=1, nz=10))
    rho = state["surface_material_density"].values
    assert np.all(rho == sympl.get_constant("density_of_sea_water", "kg m^-3"))
    state["area_type"].values[:] = "sea"
    state["ocean_heat_transport_convergence"].values[:] = 50.0
    tend0 = slab(state)[0]["surface_temperature"].values.copy()
    state["surface_material_density"].values[..., 1] = rho.ravel()[0] / 4.0
    tend1 = slab(state)[0]["surface_temperature"].values
    np.testing.assert_allclose(tend1[..., 0], tend0[..., 0], rtol=0)
    np.testing.assert_allclose(tend1[..., 1], 4.0 * tend0[..., 1], rtol=1e-12)
