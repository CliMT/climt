"""LandIceSurface: the Earth driver's LandIceColumns as a climt component."""
import copy
import os
from datetime import datetime

import numpy as np
import pytest
import sympl
from sympl import DataArray

REFERENCE = os.path.join(os.path.dirname(__file__), 'data', 'land_ice_columns_reference.npz')
FLUXES = ('downwelling_shortwave_flux_in_air', 'upwelling_shortwave_flux_in_air',
          'downwelling_longwave_flux_in_air', 'upwelling_longwave_flux_in_air')
TURBULENT = ('surface_upward_sensible_heat_flux', 'surface_upward_latent_heat_flux')
ALBEDOS = ('surface_albedo_for_direct_shortwave', 'surface_albedo_for_diffuse_shortwave',
           'surface_albedo_for_direct_near_infrared', 'surface_albedo_for_diffuse_near_infrared')
NLAT, NLON, NLEV = 16, 32, 4
TIMESTEP_SECONDS = 600.0
NSTEPS = 6


@pytest.fixture(autouse=True)
def numpy_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _area_type():
    area = np.full((NLAT, NLON), 'sea', dtype='<U8')
    area[4:8, 3:12] = 'land'
    area[0, 0:4] = 'land_ice'      # a few land-ice cells keep the reference small
    area[15, 20:22] = 'land_ice'
    return area


def _fluxes(rng):
    """Seeded radiative and turbulent fluxes (W m^-2) for one step."""
    out = {}
    for name, scale in zip(FLUXES, (300.0, 150.0, 250.0, 300.0)):
        out[name] = scale * rng.uniform(0.5, 1.0, (NLEV, NLAT, NLON))
    out['surface_upward_sensible_heat_flux'] = rng.normal(5.0, 10.0, (NLAT, NLON))
    out['surface_upward_latent_heat_flux'] = rng.uniform(0.0, 20.0, (NLAT, NLON))
    # two land-ice cells in strong sunshine, so they melt and the thickness changes
    out['downwelling_shortwave_flux_in_air'][:, 0, 0:2] *= 20.0
    out['downwelling_longwave_flux_in_air'][:, 0, 0:2] *= 3.0
    return out


def _base_arrays():
    rng = np.random.default_rng(7)
    return {
        'surface_temperature': rng.uniform(240.0, 300.0, (NLAT, NLON)),
        **{name: rng.uniform(0.05, 0.8, (NLAT, NLON)) for name in ALBEDOS},
    }


def _state(arrays, fluxes):
    state = {'time': datetime(2000, 1, 1),
             'area_type': DataArray(_area_type(), dims=('lat', 'lon'), attrs={'units': ''})}
    for name in ('surface_temperature',):
        state[name] = DataArray(arrays[name].copy(), dims=('lat', 'lon'), attrs={'units': 'K'})
    for name in ALBEDOS:
        state[name] = DataArray(arrays[name].copy(), dims=('lat', 'lon'), attrs={'units': 'dimensionless'})
    for name in FLUXES:
        state[name] = DataArray(fluxes[name].copy(), dims=('interface_levels', 'lat', 'lon'),
                                attrs={'units': 'W m^-2'})
    for name in TURBULENT:
        state[name] = DataArray(fluxes[name].copy(), dims=('lat', 'lon'), attrs={'units': 'W m^-2'})
    return state


def _make_reference():
    """Step the driver's LandIceColumns 6 times at 10 min; save inputs and outputs per step.

    How the reference file was made. LandIceColumns has left the driver since: run this
    with the amip_runs.py of commit 3e20ed5e, and with ``LAND_ICE_LEVELS - 1`` in place of
    ``LAND_ICE_LEVELS`` in the ``dz`` of its LandIceColumns: the layers are that thick.
    """
    import sys
    from datetime import timedelta
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'examples', 'simcloud_test'))
    import amip_runs
    sympl.set_backend(sympl.DataArrayBackend())
    arrays = _base_arrays()
    rng = np.random.default_rng(11)
    fluxes = _fluxes(rng)
    state = _state(arrays, fluxes)
    columns = amip_runs.LandIceColumns(state)
    saved = {'initial_' + name: state[name].values.copy()
             for name in ('surface_temperature', 'land_ice_column_temperature') + ALBEDOS}
    for step in range(NSTEPS):
        if step > 0:
            fluxes = _fluxes(rng)
            for name in FLUXES + TURBULENT:
                state[name].values[...] = fluxes[name]
        for name in FLUXES + TURBULENT:
            saved['step%d_in_%s' % (step, name)] = fluxes[name].copy()
        columns.step(state, timedelta(seconds=TIMESTEP_SECONDS))
        for name in ('surface_temperature', 'land_ice_column_temperature',
                     'land_ice_ground_heat_flux') + ALBEDOS:
            saved['step%d_out_%s' % (step, name)] = state[name].values.copy()
        saved['step%d_out_land_ice_thickness' % step] = np.asarray(columns.thickness).copy()
    np.savez_compressed(REFERENCE, **saved)


def _land_ice_state(reference=None):
    from climt import LandIceSurface
    arrays = _base_arrays()
    fluxes = _fluxes(np.random.default_rng(11))
    state = _state(arrays, fluxes)
    surface = LandIceSurface()
    state.update(surface.initial_fields(state))
    return surface, state


def _assert_matches_reference(actual, expected, where=None):
    # The reference was written on one machine; another platform's libm and
    # compiler can move the last bits, so compare to round-off, not bit for bit.
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=0.0, err_msg=str(where))


def test_matches_land_ice_columns_reference():
    from datetime import timedelta
    # The reference was made when the registry's melting point was sympl's 273.0 K;
    # climt now registers 273.15 K. Pin the reference's value (conftest restores it).
    sympl.set_constant("freezing_temperature_of_liquid_phase", 273.0, "degK")
    reference = np.load(REFERENCE)
    surface, state = _land_ice_state()
    for name in ('surface_temperature', 'land_ice_column_temperature'):
        _assert_matches_reference(state[name].values, reference['initial_' + name])
    for step in range(NSTEPS):
        for name in FLUXES + TURBULENT:
            state[name] = DataArray(reference['step%d_in_%s' % (step, name)], dims=state[name].dims,
                                    attrs={'units': 'W m^-2'})
        diagnostics, new_state = surface(state, timedelta(seconds=TIMESTEP_SECONDS))
        for name in ('surface_temperature', 'land_ice_column_temperature', 'land_ice_thickness'):
            _assert_matches_reference(new_state[name].values, reference['step%d_out_%s' % (step, name)], (step, name))
        for name in ('land_ice_ground_heat_flux',) + ALBEDOS:
            _assert_matches_reference(diagnostics[name].values, reference['step%d_out_%s' % (step, name)], (step, name))
        state.update(new_state)
        state.update({name: diagnostics[name] for name in ALBEDOS})


def test_other_columns_returned_as_given():
    from datetime import timedelta
    surface, state = _land_ice_state()
    others = _area_type() != 'land_ice'
    diagnostics, new_state = surface(state, timedelta(seconds=TIMESTEP_SECONDS))
    assert np.array_equal(new_state['surface_temperature'].values[others],
                          state['surface_temperature'].values[others])
    assert new_state['surface_temperature'].values is not state['surface_temperature'].values
    for name in ALBEDOS:
        assert np.array_equal(diagnostics[name].values[others], state[name].values[others])
        assert diagnostics[name].values is not state[name].values
    assert np.all(diagnostics['land_ice_ground_heat_flux'].values[others] == 0.0)


def _assert_unchanged(state, before, arrays):
    assert set(state) == set(before)
    for name in before:
        if name == 'time':
            assert state[name] == before[name]
            continue
        assert state[name].values is arrays[name], name          # same object, not replaced
        assert np.array_equal(state[name].values, before[name].values), name
        assert state[name].dims == before[name].dims, name
        assert state[name].attrs == before[name].attrs, name


def test_does_not_mutate_inputs():
    from datetime import timedelta
    from climt import LandIceSurface
    surface = LandIceSurface()
    state = _state(_base_arrays(), _fluxes(np.random.default_rng(11)))
    before = copy.deepcopy(state)
    arrays = {name: state[name].values for name in state if name != 'time'}
    fields = surface.initial_fields(state)
    _assert_unchanged(state, before, arrays)
    state.update(fields)
    for step in range(NSTEPS):
        before = copy.deepcopy(state)
        arrays = {name: state[name].values for name in state if name != 'time'}
        diagnostics, new_state = surface(state, timedelta(seconds=TIMESTEP_SECONDS))
        _assert_unchanged(state, before, arrays)
        for name, value in list(new_state.items()) + list(diagnostics.items()):
            if name in arrays:
                assert not np.shares_memory(value.values, arrays[name]), (step, name)
        state.update(new_state)
        state.update({name: diagnostics[name] for name in ALBEDOS})


def test_initial_fields_match_land_ice_columns():
    from climt import LandIceSurface
    state = _state(_base_arrays(), _fluxes(np.random.default_rng(11)))
    fields = LandIceSurface().initial_fields(state)
    ice = _area_type() == 'land_ice'
    assert np.all(fields['surface_temperature'].values[ice] == 250.0)
    assert np.array_equal(fields['surface_temperature'].values[~ice], state['surface_temperature'].values[~ice])
    assert fields['land_ice_column_temperature'].values.shape == (2000, ice.sum())
    assert np.all(fields['land_ice_column_temperature'].values == 250.0)
    assert np.all(fields['land_ice_thickness'].values == 100.0)


def test_grey_run_has_no_albedos():
    from datetime import timedelta
    from climt import LandIceSurface
    surface = LandIceSurface(albedo_names=())
    state = _state(_base_arrays(), _fluxes(np.random.default_rng(11)))
    for name in ALBEDOS:
        del state[name]
    state.update(surface.initial_fields(state))
    diagnostics, new_state = surface(state, timedelta(seconds=TIMESTEP_SECONDS))
    assert not any(name in diagnostics for name in ALBEDOS)


if __name__ == '__main__':
    _make_reference()
