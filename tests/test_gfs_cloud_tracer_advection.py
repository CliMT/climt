"""The GFS dynamical core advects registered cloud-condensate tracers and
conserves their mass.

Ported from CliMT/climt#211 (``test_simcloud_gfs_tracer.py``). Prognostic
cloud schemes such as ``SundqvistCondensation`` rely on this: they register
``cloud_liquid_water_mixing_ratio`` and ``cloud_ice_mixing_ratio`` as tracers
and leave their transport to the dycore.
"""
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import DataArray, register_tracer
from sympl._core.tracers import reset_packers, reset_tracers

import climt

TRACERS = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")


def _global_mass(mixing_ratio, state, g):
    """Area-weighted column mass, sum over cells of q * cos(lat) * dp / g."""
    dp = np.abs(np.diff(state["air_pressure_on_interface_levels"].values, axis=0))
    cos_lat = np.cos(np.deg2rad(state["latitude"].values))
    return np.sum(mixing_ratio * cos_lat[np.newaxis] * dp) / g


def test_gfs_advects_and_conserves_cloud_tracers():
    gfs_mod = pytest.importorskip("gfs_dynamical_core")
    # The GFS core works on DataArray states; conftest restores the backend.
    sympl.set_backend(sympl.DataArrayBackend())

    reset_tracers()
    reset_packers()
    try:
        for name in TRACERS:
            register_tracer(name, "kg/kg")

        dycore = gfs_mod.GFSDynamicalCore()
        state = climt.get_default_state(
            [dycore], grid_state=climt.get_grid(nx=32, ny=16, nz=28)
        )

        # Solid-body eastward flow, and tracers with a zonal wave, so that the
        # flow has a gradient to carry: q = A cos(lat) (1 + 0.5 cos(lon)).
        cos_lat = np.cos(np.deg2rad(state["latitude"].values))[np.newaxis]
        lon = np.deg2rad(state["longitude"].values)[np.newaxis]
        state["eastward_wind"].values[:] = 25.0 * cos_lat
        state["northward_wind"].values[:] = 0.0
        shape = state["air_pressure"].values.shape
        wave = cos_lat * (1.0 + 0.5 * np.cos(lon)) * np.ones(shape)
        amplitudes = dict(zip(TRACERS, (1e-5, 5e-6)))
        for name, amplitude in amplitudes.items():
            state[name] = DataArray(
                amplitude * wave,
                dims=state["air_pressure"].dims,
                attrs={"units": "kg/kg"},
            )

        g = dycore._g
        radius = sympl.get_constant("planetary_radius", "m")
        mass_before = {n: _global_mass(state[n].values, state, g) for n in TRACERS}
        q_before = {n: state[n].values.copy() for n in TRACERS}

        dt = timedelta(minutes=15)
        n_steps = 2
        for _ in range(n_steps):
            diagnostics, state = dycore(state, timestep=dt)
            state.update(diagnostics)

        for name in TRACERS:
            q = state[name].values
            mass_after = _global_mass(q, state, g)
            rel_error = abs(mass_after - mass_before[name]) / mass_before[name]
            assert rel_error < 0.01, f"{name}: mass changed by {rel_error:.2%}"
            assert np.all(np.isfinite(q))
            assert q.min() >= 0.0, f"{name}: negative values after advection"
            # Advection by u = u0 cos(lat) changes q at the rate
            #   -u/(a cos(lat)) dq/dlon = 0.5 A u0 cos(lat) sin(lon) / a,
            # so the sin(lon) part of the change, mean over longitude of
            # change * sin(lon), is 0.25 A u0 cos(lat) t / a. The rest of the
            # change (zonal mean, from the unbalanced start spinning up a
            # meridional wind) is left out of the check.
            change = q - q_before[name]
            sin_part = (change * np.sin(lon)).mean(axis=-1)
            expected = (0.25 * amplitudes[name] * 25.0 * cos_lat[..., 0]
                        * n_steps * dt.total_seconds() / radius) * np.ones(sin_part.shape)
            np.testing.assert_allclose(sin_part, expected, rtol=0.05,
                                       err_msg=f"{name}: not carried east at the wind speed")
    finally:
        reset_tracers()
        reset_packers()
