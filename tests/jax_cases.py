"""Shared input builders for Emanuel JAX parity, differentiation, and budget tests."""

from contextlib import contextmanager
from datetime import timedelta

import numpy as np

from climt import (
    EmanuelConvectionPython,
    get_default_state,
    get_grid,
    load_atmospheric_properties,
    reset_atmospheric_properties,
)
from climt._core.util import numpy_version_of

PLANETS = ("earth", "trappist1e", "titan")

CORK_TABLES = {
    "earth": ("earth_low_res_lw", "earth_low_res_sw"),
    "trappist1e": ("trappist1e_hab1_lw", "trappist1e_hab1_sw"),
    "titan": ("titan_lw", "titan_sw"),
}

_PLANET_PROFILES = {
    "earth": dict(ps=101325.0, Ts=288.0, exp=0.19, T_floor=200.0, q0=0.012, q_exp=3.0),
    "trappist1e": dict(ps=1e5, Ts=240.0, exp=0.19, T_floor=170.0, q0=2e-3, q_exp=3.0),
    "titan": dict(ps=1.467e5, Ts=93.5, exp=0.11, T_floor=70.0, q0=0.03, q_exp=2.0),
}


@contextmanager
def planet(name):
    """Load atmospheric properties for ``name`` (Earth = default) and reset on exit."""
    if name != "earth":
        load_atmospheric_properties(name)
    try:
        yield
    finally:
        if name != "earth":
            reset_atmospheric_properties()


def planet_column(name, nlev=20, ncol=3, seed=0):
    """Build synthetic multi-column profiles for Earth, TRAPPIST-1e or Titan.

    Call inside :func:`planet(name)`. Returns plain float64 NumPy arrays in Pa,
    K, kg/kg and m/s with shapes ``(nlev, ncol)``, ``(nlev + 1, ncol)`` and
    ``(ncol,)``.
    """
    cfg = _PLANET_PROFILES[name]
    ps = cfg["ps"]
    Ts = cfg["Ts"]
    grid = get_grid(nx=ncol, ny=1, nz=nlev, p_surf_in_Pa=ps)
    raw = numpy_version_of(grid)

    p = np.asarray(raw["air_pressure"], dtype=np.float64).reshape(nlev, ncol)
    p_int = np.asarray(
        raw["air_pressure_on_interface_levels"], dtype=np.float64
    ).reshape(nlev + 1, ncol)
    x = p / ps

    rng = np.random.default_rng(seed)
    T_offset = rng.uniform(-1.0, 1.0, size=(1, ncol))
    T = np.maximum(Ts * (x ** cfg["exp"]), cfg["T_floor"]) + T_offset
    q = cfg["q0"] * (x ** cfg["q_exp"])
    u = 5.0 + 10.0 * (1.0 - x)
    v = 2.0 * (1.0 - x)

    ts_offsets = np.array([0.0, -3.0, 3.0], dtype=np.float64)
    ts = Ts + ts_offsets[np.arange(ncol) % 3]

    return {
        "air_temperature": T,
        "specific_humidity": q,
        "air_pressure": p,
        "air_pressure_on_interface_levels": p_int,
        "surface_air_pressure": np.full((ncol,), ps, dtype=np.float64),
        "surface_temperature": ts,
        "surface_specific_humidity": 1.2 * q[0],
        "eastward_wind": u,
        "northward_wind": v,
    }


def emanuel_case(nlev=30, ncol=1, profile="unstable", as_jax=True, p_surf_in_Pa=101325.0):
    """Return (component, state, timestep): an EmanuelConvectionPython, the
    array_call state dictionary (pressures in hPa, arrays (nlev, ncol)), and
    timedelta(minutes=15). profile is 'moist', 'dry', 'unstable' (as in
    tests/test_emanuel_jax_parity.py), 'stable' (isothermal 250 K, specific
    humidity 1e-6) or 'titan' (for use inside ``planet('titan')``)."""
    component = EmanuelConvectionPython()
    grid = get_grid(nx=ncol, ny=1, nz=nlev, p_surf_in_Pa=p_surf_in_Pa)
    sympl_state = get_default_state([component], grid_state=grid)

    if profile == "moist":
        sympl_state["air_temperature"].values[:] = 300.0
        q = np.zeros_like(sympl_state["specific_humidity"].values)
        q[0:5, :, :] = 0.020
    elif profile == "dry":
        sympl_state["air_temperature"].values[:] = 300.0
        q = np.full_like(sympl_state["specific_humidity"].values, 1e-6)
    elif profile == "unstable":
        for i in range(nlev):
            sympl_state["air_temperature"].values[i, :, :] = 310.0 - (i * 2.0)
        q = np.zeros_like(sympl_state["specific_humidity"].values)
        q[0:10, :, :] = 0.015
    elif profile == "stable":
        sympl_state["air_temperature"].values[:] = 250.0
        q = np.full_like(sympl_state["specific_humidity"].values, 1e-6)
    elif profile == "titan":
        for i in range(nlev):
            sympl_state["air_temperature"].values[i, :, :] = max(93.5 - 1.2 * i, 70.0)
        q = np.full_like(sympl_state["specific_humidity"].values, 1e-4)
        q[0:8, :, :] = 0.03
    else:
        raise ValueError(f"Unknown Emanuel test profile: {profile!r}")

    sympl_state["specific_humidity"].values[:] = q
    raw = numpy_version_of(sympl_state)

    if as_jax:
        import jax.numpy as jnp

        xp = jnp
    else:
        xp = np

    state = {
        "air_temperature": xp.array(raw["air_temperature"].reshape(nlev, ncol), dtype=np.float64),
        "specific_humidity": xp.array(raw["specific_humidity"].reshape(nlev, ncol), dtype=np.float64),
        "air_pressure": xp.array(raw["air_pressure"].reshape(nlev, ncol) / 100.0, dtype=np.float64),
        "air_pressure_on_interface_levels": xp.array(
            raw["air_pressure_on_interface_levels"].reshape(nlev + 1, ncol) / 100.0,
            dtype=np.float64,
        ),
        "eastward_wind": xp.zeros((nlev, ncol), dtype=np.float64),
        "northward_wind": xp.zeros((nlev, ncol), dtype=np.float64),
    }
    return component, state, timedelta(minutes=15)


def emanuel_forward(component, state, timestep):
    """Function of air_temperature returning the temperature tendency array."""

    def forward(air_temperature):
        current = {**state, "air_temperature": air_temperature}
        tendencies, _ = component.array_call(current, timestep)
        return tendencies["air_temperature"]

    return forward


def emanuel_loss(component, state, timestep):
    """Function of air_temperature returning sum(tendency**2); for jax.grad."""
    import jax.numpy as jnp

    forward = emanuel_forward(component, state, timestep)

    def loss(air_temperature):
        tendency = forward(air_temperature)
        return jnp.sum(tendency ** 2)

    return loss


def directional_fd_check(loss, x, h, rtol=1e-5, seed=0):
    """Assert jax.grad(loss)(x) . v matches central finite difference along a random direction v."""
    import jax
    import jax.numpy as jnp

    x_arr = jnp.asarray(x, dtype=jnp.float64)
    rng = np.random.default_rng(seed)
    v = jnp.asarray(rng.standard_normal(x_arr.shape), dtype=jnp.float64)
    grad = jax.grad(loss)(x_arr)
    directional = float(jnp.sum(grad * v))
    fd = float((loss(x_arr + h * v) - loss(x_arr - h * v)) / (2.0 * h))
    np.testing.assert_allclose(directional, fd, rtol=rtol)
