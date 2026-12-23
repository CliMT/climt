"""JAX kernels of the Codron (2012) ocean: parity with the NumPy oracle,
gradients and component dispatch."""
from datetime import timedelta

import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
import numpy as np  # noqa: E402
import sympl  # noqa: E402
from sympl import get_constant  # noqa: E402

import climt  # noqa: E402
from climt import CodronOcean  # noqa: E402
from climt._components.codron_ocean import kernels  # noqa: E402
from climt._core.unyt_backend import UnytTimeDelta  # noqa: E402
from climt._components.codron_ocean.geometry import build_ocean_grid  # noqa: E402
from climt._components.codron_ocean.kernels import (  # noqa: E402
    OceanParameters, ocean_step)

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")
CASE_7B = OceanParameters()
PURE_SLAB = CASE_7B._replace(ekman=False, gent_mcwilliams=False, diffusion=False,
                             convective_adjustment=False)
DIAGNOSTICS = ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux")


def _grid(nx=32, ny=16):
    """32 x 16 Gaussian grid (north-first, so flipped) with a 3 x 3 land block."""
    g = climt.get_grid(nx=nx, ny=ny)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    area_type = np.full(lat.shape, "sea", dtype=object)
    area_type[5:8, 10:13] = "land"
    return build_ocean_grid(lat, lon, area_type, A, OMEGA)


def _random_fields(grid, seed):
    """Random Ts, Td and forcing in ocean order.

    Td sometimes exceeds Ts, so convective adjustment acts, and two adjacent
    sea cells have zero stress, so one open zonal face has exactly zero flow.
    """
    rng = np.random.default_rng(seed)
    shape = grid.area.shape
    ts = 275 + 20 * rng.random(shape)
    td = 270 + 15 * rng.random(shape)
    forcing = {"net_downward_heat_flux": 100 * rng.standard_normal(shape),
               "tau_x": 0.1 * rng.standard_normal(shape),
               "tau_y": 0.1 * rng.standard_normal(shape)}
    for name in ("tau_x", "tau_y"):
        forcing[name][2, 20:22] = 0.0
    assert grid.open_z[2, 20] == 1.0
    return ts, td, forcing


def _jax_forcing(forcing):
    return {k: jnp.asarray(v) for k, v in forcing.items()}


HEAT_CONVERGENCE = ("ekman", "gent_mcwilliams", "diffusion")
COMPONENT_HEAT_CONVERGENCE = tuple("ocean_heat_convergence_from_" + k
                                   for k in HEAT_CONVERGENCE)


def _jit_parity_atol(ref, heat_convergence):
    """atol for jit-vs-NumPy parity: 1e-12, or 1e-12 * max|ref| for a heat
    convergence (see _assert_steps_match)."""
    return 1e-12 * np.nanmax(np.abs(ref)) if heat_convergence else 1e-12


def _assert_steps_match(grid, params, ts, td, forcing, dt=3 * 3600.0, nsteps=3,
                        field_scaled_atol=True):
    """Step the oracle and the JAX kernel side by side and compare every field.

    Ts, Td and upward_mass_flux use rtol = atol = 1e-12. The three heat
    convergences (W m^-2) are differences of face fluxes of order 1e3 W m^-2,
    so jit compilation (XLA fusion / FMA contraction) leaves round-off of about
    1e-12 times the field's magnitude; with ``field_scaled_atol`` their atol is
    1e-12 * max|NumPy reference| of that field.
    """
    from climt._components.codron_ocean.kernels_jax import grid_to_jax, ocean_step_jax
    jgrid = grid_to_jax(grid)
    jts, jtd, jforcing = jnp.asarray(ts), jnp.asarray(td), _jax_forcing(forcing)
    for _ in range(nsteps):
        ts, td, diags = ocean_step(ts, td, forcing, grid, params, dt)
        jts, jtd, jdiags = ocean_step_jax(jts, jtd, jforcing, jgrid, params, dt)
        assert isinstance(jts, jax.Array)
        pairs = [("Ts", jts, ts), ("Td", jtd, td)]
        pairs += [(k, jdiags[k], diags[k]) for k in DIAGNOSTICS]
        assert set(jdiags) == set(diags)
        for name, got, ref in pairs:
            atol = _jit_parity_atol(ref, field_scaled_atol and name in HEAT_CONVERGENCE)
            np.testing.assert_allclose(np.asarray(got), ref, rtol=1e-12, atol=atol,
                                       equal_nan=True, err_msg=name)
    return ts, td, diags


def test_grid_to_jax_keeps_flipped_a_python_bool():
    from climt._components.codron_ocean.kernels_jax import grid_to_jax
    grid = _grid()
    jgrid = grid_to_jax(grid)
    assert type(jgrid) is type(grid)
    assert jgrid.flipped is True and isinstance(jgrid.flipped, bool)
    for name in grid._fields[:-1]:
        assert isinstance(getattr(jgrid, name), jax.Array), name
        np.testing.assert_array_equal(np.asarray(getattr(jgrid, name)), getattr(grid, name))


def test_face_values_match_numpy_including_zero_flow_tie():
    from climt._components.codron_ocean import kernels_jax
    a, b = np.array([1.0, 2.0, 3.0]), np.array([4.0, 5.0, 6.0])
    flux = np.array([-1.0, 0.0, 1.0])
    np.testing.assert_array_equal(
        np.asarray(kernels_jax.face_value_upstream(jnp.asarray(a), jnp.asarray(b),
                                                   jnp.asarray(flux))),
        kernels.face_value_upstream(a, b, flux))
    assert float(kernels_jax.face_value_upstream(jnp.asarray(1.0), jnp.asarray(2.0),
                                                 jnp.asarray(0.0))) == 1.0
    np.testing.assert_array_equal(
        np.asarray(kernels_jax.face_value_centred(jnp.asarray(a), jnp.asarray(b))),
        kernels.face_value_centred(a, b))


def test_step_parity_with_numpy():
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=1)
    ts1, td1, diags = _assert_steps_match(grid, CASE_7B, ts, td, forcing)
    # Every process is exercised.
    for k in DIAGNOSTICS:
        assert np.abs(diags[k]).max() > 0, k


def test_step_parity_with_numpy_eager():
    """Without jit (no XLA fusion) the port follows NumPy op for op. The heat
    convergences are still differences of face fluxes of order 1e2-1e3 W m^-2
    and can disagree by a few 1e-12 W m^-2 at a single point (backend
    differences in, e.g., ``exp``), so they get the field-scaled atol too."""
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=1)
    with jax.disable_jit():
        _assert_steps_match(grid, CASE_7B, ts, td, forcing)


def test_pure_slab_parity():
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=2)
    ts1, td1, diags = _assert_steps_match(grid, PURE_SLAB, ts, td, forcing)
    assert np.abs(ts1 - ts).max() > 1e-3
    for k in DIAGNOSTICS:
        assert np.all(diags[k] == 0), k


def test_freezing_floor_parity():
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=3)
    # 4 x 4 sea block (land is at rows 5..7, cols 10..12 in north-first -> rows 8..10 in ocean order).
    ts[0:4, 0:4] = 265.0
    td[0:4, 0:4] = 265.0
    assert np.all(grid.sea[0:4, 0:4] == 1.0)
    _, _, diags = _assert_steps_match(
        grid, PURE_SLAB._replace(minimum_temperature=271.35), ts, td, forcing
    )
    assert diags["floor"].max() > 0.0


def test_non_finite_land_values_do_not_leak():
    """NaN on land in every input: land keeps its NaN, sea and diagnostics stay finite."""
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=3)
    land = grid.sea == 0
    for x in (ts, td, *forcing.values()):
        x[land] = np.nan
    _assert_steps_match(grid, CASE_7B, ts, td, forcing)
    from climt._components.codron_ocean.kernels_jax import ocean_step_jax
    # Only test of ocean_step_jax with a NumPy OceanGrid, and of finite sea values.
    jts, jtd, jdiags = ocean_step_jax(jnp.asarray(ts), jnp.asarray(td),
                                      _jax_forcing(forcing), grid, CASE_7B, 3 * 3600.0)
    for x in (jts, jtd):
        x = np.asarray(x)
        assert np.all(np.isnan(x[land]))
        assert np.all(np.isfinite(x[~land]))
    for k in DIAGNOSTICS:
        assert np.all(np.isfinite(np.asarray(jdiags[k]))), k


# --- gradient -----------------------------------------------------------------

STEP = 3600.0
NSTEPS = 4
H = 1e-4


def _gradient_fields(grid):
    """Smooth fields that keep every switch of the scheme away from s = 1.

    * Zonal flux of definite sign: tau_x > 0 everywhere and tau_y has the sign
      of the row latitude (no row sits on the equator), so both terms of
      M_z = (1 - w) tau_y / f + w tau_x / eps are positive on every open face.
    * Ts - Td is 9-11 K, so neither the convective adjustment nor the 0.25 K
      floor on the GM stratification can act.
    * Adjacent-row differences of (Ts + Td)/2 are 1-2 K, so the GM slope
      ~ (2 K / 1.2e6 m) * 500 m / 9 K ~ 1e-4 is far below gm_max_slope = 2e-3.
    * W_ek + W_gm (whose sign picks t_hat) takes both signs, but no sea cell
      sits near zero for these fields.
    _assert_switches_away_from checks all of this numerically along the whole
    trajectory rather than trusting the estimates above.
    """
    lat = grid.lat[:, None]
    nlon = grid.area.shape[1]
    lon = (2 * np.pi * np.arange(nlon) / nlon)[None, :]
    ts = 285 + 12 * np.cos(lat) + 0.5 * np.sin(2 * lon)
    td = ts - 10 + np.sin(lon + 3 * lat)
    tau_x = 0.08 * (1.2 + np.cos(2 * lat) * np.cos(lon))
    tau_y = 0.03 * np.sign(lat) * (1.5 + np.sin(lon))
    heat = 40 * np.cos(lat) - 20 + 5 * np.cos(lon)
    return ts, td, {"net_downward_heat_flux": heat, "tau_x": tau_x, "tau_y": tau_y}


def _switch_state(ts, td, tau_x, tau_y, grid, params):
    """Oracle internals that decide each switch, at the start of one sub-step."""
    sea = grid.sea > 0
    ts, td = np.where(sea, ts, 0.0), np.where(sea, td, 0.0)
    tau_x, tau_y = np.where(sea, tau_x, 0.0), np.where(sea, tau_y, 0.0)
    m_m, m_z = kernels.wind_mass_fluxes(tau_x, tau_y, grid, params)
    open_m = grid.open_m[1:-1] > 0
    dz = ts - td
    dzt = (0.5 * (dz[:-1] + dz[1:]))[open_m]
    tbar = 0.5 * (ts + td)
    dtbar_dy = ((tbar[1:] - tbar[:-1]) / grid.dy_m[1:-1, None])[open_m]
    m_gm = kernels.gm_mass_flux(ts, td, grid, params)
    _, _, w_ek = kernels._horizontal(ts, td, m_m, m_z, grid)
    _, _, w_gm = kernels._horizontal(ts, td, m_gm, np.zeros_like(ts), grid)
    return {"m_zonal": m_z[grid.open_z > 0], "dzt": dzt,
            "slope": dtbar_dy * params.gm_vertical_scale / dzt,
            "w": (w_ek + w_gm)[sea]}


def _assert_switches_away_from(s, grid, ts, td, forcing, params):
    """Run the oracle at s - H, s, s + H and check every switch along the way.

    Upstream choices (sign of M_z on open zonal faces, sign of W_ek + W_gm
    on sea cells): at every sub-step and every element, |x(s)| exceeds 10
    times its change |x(s + H) - x(s - H)| across the finite-difference
    stencil. x is close to linear in s over the stencil, so a factor above 1
    already rules out a flip; 10 leaves room. (Measured: >= 7900 for M_z,
    >= 37 for W over the four steps.) The GM stratification floor,
    the GM slope clip and convective adjustment must be inactive outright.
    """
    states = {}
    sea = grid.sea > 0
    for si in (s - H, s, s + H):
        x, y = ts, td
        f = dict(forcing, tau_x=si * forcing["tau_x"])
        states[si] = []
        for _ in range(NSTEPS):
            states[si].append(_switch_state(x, y, f["tau_x"], f["tau_y"], grid, params))
            x, y, _ = ocean_step(x, y, f, grid, params, STEP)
            # Ts - Td >= 2 K after every step: convective adjustment never acted.
            assert (x - y)[sea].min() >= 2.0
    for k in range(NSTEPS):
        for si in (s - H, s, s + H):
            st = states[si][k]
            assert st["m_zonal"].min() > 0.0             # one sign on every open face
            assert st["dzt"].min() >= 2.0                # floor is 0.25 K
            assert np.abs(st["slope"]).max() < 0.2 * params.gm_max_slope
        for name in ("m_zonal", "w"):
            centre = np.abs(states[s][k][name])
            spread = np.abs(states[s + H][k][name] - states[s - H][k][name])
            assert np.all(centre > 10 * spread), name


def test_gradient_matches_finite_difference():
    from climt._components.codron_ocean.kernels_jax import grid_to_jax, ocean_step_jax
    grid = _grid()
    ts, td, forcing = _gradient_fields(grid)
    _assert_switches_away_from(1.0, grid, ts, td, forcing, CASE_7B)

    jgrid = grid_to_jax(grid)
    area = jnp.asarray(grid.area)
    jforcing = _jax_forcing(forcing)

    def g(s):
        f = dict(jforcing, tau_x=s * jforcing["tau_x"])
        x, y = jnp.asarray(ts), jnp.asarray(td)
        for _ in range(NSTEPS):
            x, y, _ = ocean_step_jax(x, y, f, jgrid, CASE_7B, STEP)
        return jnp.sum(area * x) / jnp.sum(area)

    grad = float(jax.grad(g)(1.0))
    fd = (float(g(1.0 + H)) - float(g(1.0 - H))) / (2 * H)
    assert abs(grad) > 1e-6  # the wind matters to the mean Ts
    np.testing.assert_allclose(grad, fd, rtol=1e-5)


# --- component dispatch ----------------------------------------------------------

@pytest.fixture(params=["xarray", "unyt"])
def backend(request):
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend() if request.param == "xarray"
                      else climt.UnytBackend())
    yield request.param
    sympl.set_backend(previous)


NUMPY_INPUTS = ("latitude", "longitude", "area_type")


def _raw_state(ocean, nx=16, ny=8, mixed=True):
    state = climt.get_default_state([ocean], grid_state=climt.get_grid(nx=nx, ny=ny))
    raw = {name: np.array(state[name].transpose("lat", "lon").values)
           for name in ocean.input_properties}
    if mixed:
        lat, lon = raw["latitude"], raw["longitude"]
        area = np.full(lat.shape, "sea", dtype="S100")
        area[2:4, 3:7] = "land"
        area[0, :5] = "sea_ice"
        raw["area_type"] = area
        raw["surface_temperature"] = 300.0 - 0.3 * np.abs(lat) + np.cos(np.deg2rad(lon))
        raw["deep_ocean_temperature"] = 285.0 - 0.1 * np.abs(lat)
        raw["surface_downward_eastward_stress"] = 0.1 * np.sin(np.deg2rad(3 * lat))
        raw["surface_downward_northward_stress"] = 0.02 * np.cos(np.deg2rad(lon))
        raw["surface_net_downward_heat_flux"] = 50.0 * np.cos(np.deg2rad(lat)) - 20.0
        raw["surface_specific_humidity"] = np.full(lat.shape, 0.0123)
        raw["surface_air_pressure"] = 1.0e5 + 500 * np.cos(np.deg2rad(lon))
    return raw


def _to_jax(raw):
    return {k: (v if k in NUMPY_INPUTS else jnp.asarray(v)) for k, v in raw.items()}


def test_component_dispatches_to_jax(backend):
    """Under UnytBackend, sympl's __call__ hands array_call a UnytTimeDelta,
    whose total_seconds() is a unyt quantity; pass the same here."""
    ocean = CodronOcean()
    raw = _raw_state(ocean)
    assert raw["latitude"][0, 0] > raw["latitude"][-1, 0]  # north-first: flipped
    timestep = timedelta(hours=6)
    if backend == "unyt":
        timestep = UnytTimeDelta(timestep)
        assert not isinstance(timestep.total_seconds(), float)
    diagnostics, outputs = ocean.array_call(_to_jax(raw), timestep)
    ref_diagnostics, ref_outputs = CodronOcean().array_call(raw, timestep)
    assert set(diagnostics) == set(ref_diagnostics)
    assert set(outputs) == set(ref_outputs)
    for got, ref in ((diagnostics, ref_diagnostics), (outputs, ref_outputs)):
        for name in ref:
            assert isinstance(got[name], jax.Array), name
            atol = _jit_parity_atol(ref[name], name in COMPONENT_HEAT_CONVERGENCE)
            np.testing.assert_allclose(np.asarray(got[name]), ref[name],
                                       rtol=1e-12, atol=atol, err_msg=name)
    sea = raw["area_type"] == b"sea"
    q = np.asarray(diagnostics["surface_specific_humidity"])
    assert np.all(q[sea] != 0.0123) and np.all(q[~sea] == 0.0123)


def test_component_jax_dispatch_hourly():
    ocean = CodronOcean()
    raw = _raw_state(ocean, mixed=False)
    diagnostics, outputs = ocean.array_call(_to_jax(raw), timedelta(hours=1))
    for values in (*diagnostics.values(), *outputs.values()):
        assert isinstance(values, jax.Array)


def test_component_under_jit_then_eager_and_grad():
    """The cached JAX grid must not hold tracers from a first call under jit."""
    ocean = CodronOcean()
    state = _to_jax(_raw_state(ocean))

    def total(ts):
        diagnostics, outputs = ocean.array_call(dict(state, surface_temperature=ts),
                                                timedelta(hours=6))
        return (jnp.sum(outputs["surface_temperature"])
                + jnp.sum(diagnostics["surface_specific_humidity"]))

    ts = state["surface_temperature"]
    jitted = float(jax.jit(total)(ts))
    assert isinstance(ocean._jax_grid.area, jax.Array)
    assert not isinstance(ocean._jax_grid.area, jax.core.Tracer)
    np.testing.assert_allclose(float(total(ts)), jitted, rtol=1e-14)
    grad = np.asarray(jax.grad(total)(ts))
    assert np.all(np.isfinite(grad))


def test_component_jax_dispatch_refuses_unstable_substep():
    ocean = CodronOcean()
    raw = _raw_state(ocean, nx=256, ny=128, mixed=False)
    with pytest.raises(ValueError, match="CodronOcean.*256.*128"):
        ocean.array_call(_to_jax(raw), timedelta(hours=1))


# --- traced numeric parameters ------------------------------------------------

def _one_hour_loss(grid, ts, td, forcing):
    from climt._components.codron_ocean.kernels_jax import (
        _ocean_step, split_parameters)
    jgrid = grid_to_jax_arrays(grid)
    switches, numbers = split_parameters(CASE_7B)
    area = jnp.asarray(grid.area)
    args = (jnp.asarray(ts), jnp.asarray(td), jnp.asarray(forcing["tau_x"]),
            jnp.asarray(forcing["tau_y"]),
            jnp.asarray(forcing["net_downward_heat_flux"]))

    def loss(name, value):
        nums = numbers._replace(**{name: value})
        x, _, _ = _ocean_step(*args, None, jgrid, nums, switches, 3600.0)
        # sum(area * ts_new**2) is ~4e19, so its round-off swamps a central
        # difference; the one-step change keeps the same gradient structure.
        return jnp.sum(area * (x - args[0])**2)

    return numbers, loss


def grid_to_jax_arrays(grid):
    from climt._components.codron_ocean.kernels_jax import _GridArrays, grid_to_jax
    jgrid = grid_to_jax(grid)
    return _GridArrays(**{n: getattr(jgrid, n) for n in _GridArrays._fields})


@pytest.mark.parametrize("name", ["ekman_friction", "gm_diffusivity",
                                  "horizontal_diffusivity"])
def test_grad_wrt_numbers_matches_finite_difference(name):
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=7)
    numbers, loss = _one_hour_loss(grid, ts, td, forcing)
    p = float(getattr(numbers, name))
    g = float(jax.grad(lambda v: loss(name, v))(p))
    h = 1e-4 * p
    fd = (float(loss(name, p + h)) - float(loss(name, p - h))) / (2 * h)
    assert abs(g - fd) <= 1e-5 * abs(fd), (g, fd)


def test_no_recompile_when_numbers_change():
    from climt._components.codron_ocean.kernels_jax import _ocean_step
    grid = _grid()
    ts, td, forcing = _random_fields(grid, seed=3)
    _, loss = _one_hour_loss(grid, ts, td, forcing)
    loss("gm_diffusivity", 2000.0).block_until_ready()
    before = _ocean_step._cache_size()
    loss("gm_diffusivity", 1500.0).block_until_ready()
    assert _ocean_step._cache_size() == before


def test_numbers_hold_minimum_temperature_and_switches_hash():
    from climt._components.codron_ocean.kernels_jax import split_parameters
    switches, numbers = split_parameters(CASE_7B)
    hash(switches)
    assert numbers.minimum_temperature == float("-inf")
    assert set(switches._fields) == {"ekman", "sverdrup", "gent_mcwilliams",
                                     "diffusion", "convective_adjustment",
                                     "substep_seconds"}
    assert set(switches._fields) | set(numbers._fields) == set(CASE_7B._fields)
