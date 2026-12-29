import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

from climt import CorkShortwaveRadiation  # noqa: E402
from climt._components.cork.sw.kernels import sw_two_stream  # noqa: E402
from climt._components.cork.sw.kernels_jax import sw_two_stream_jax  # noqa: E402
from tests.jax_cases import (  # noqa: E402
    CORK_TABLES,
    PLANETS,
    directional_fd_check,
    planet,
    planet_column,
)


GASES = {"O3": 1e-6, "O2": 0.2095, "CH4": 1.8e-6}      # those a table may store apart


def _make_sw_state(planet_name, as_jax, zenith=None):
    comp = CorkShortwaveRadiation(optics="correlated_k", table=CORK_TABLES[planet_name][1])
    col = planet_column(planet_name)
    nlev, ncol = col["air_temperature"].shape
    nband = comp.num_shortwave_bands
    xp = jnp if as_jax else np

    if zenith is None:
        zenith = np.array([0.3, 1.2, 2.0], dtype=np.float64)
    else:
        zenith = np.asarray(zenith, dtype=np.float64)

    state = {
        "T": xp.asarray(col["air_temperature"]),
        "p": xp.asarray(col["air_pressure"]),
        "p_int": xp.asarray(col["air_pressure_on_interface_levels"]),
        "T_surf": xp.asarray(col["surface_temperature"]),
        "zenith": xp.asarray(zenith),
        "albedo": xp.full((ncol,), 0.06, dtype=np.float64),
        "earth_sun_factor": xp.full((ncol,), 0.5, dtype=np.float64),
        "tau_cloud_sw": xp.zeros((nlev, ncol, nband), dtype=np.float64),
        "ssa_cloud": xp.zeros((nlev, ncol, nband), dtype=np.float64),
        "g_cloud": xp.zeros((nlev, ncol, nband), dtype=np.float64),
    }
    if comp._premixed_bg:
        state["h2o"] = xp.asarray(col["specific_humidity"])
    if comp._has_co2_axis:
        state["co2"] = xp.full((nlev, ncol), 4e-4, dtype=np.float64)
    for gas in comp._minor_gases:
        state[f"minor_{gas}"] = xp.full((nlev, ncol), GASES[gas], dtype=np.float64)
    return comp, state


def test_two_stream_parity_random():
    rng = np.random.default_rng(0)
    nband, ngpt, nlev, ncol = 3, 4, 20, 4
    tau = rng.uniform(0.0, 5.0, size=(nband, ngpt, nlev, ncol))
    ssa = rng.uniform(0.0, 0.99, size=(nband, ngpt, nlev, ncol))
    g = rng.uniform(0.0, 0.9, size=(nband, ngpt, nlev, ncol))
    zenith = np.array([0.2, 1.0, 1.5, 2.0], dtype=np.float64)
    albedo = rng.uniform(0.0, 0.5, size=(ncol,))
    solar_flux = rng.uniform(50.0, 400.0, size=(nband, ngpt))
    weights = rng.uniform(0.1, 0.4, size=(nband, ngpt))
    weights = weights / weights.sum(axis=1, keepdims=True)

    ref = sw_two_stream(tau, ssa, g, zenith, albedo, solar_flux, weights)
    solar_flux_col = np.broadcast_to(solar_flux[:, :, None], (nband, ngpt, ncol))
    got = sw_two_stream_jax(
        jnp.asarray(tau),
        jnp.asarray(ssa),
        jnp.asarray(g),
        jnp.asarray(zenith),
        jnp.asarray(albedo),
        jnp.asarray(solar_flux_col),
        jnp.asarray(weights),
    )
    for actual, expected in zip(got, ref):
        np.testing.assert_allclose(np.asarray(actual), expected, rtol=1e-10, atol=1e-12)


def test_conservative_scattering_is_finite():
    rng = np.random.default_rng(1)
    nband, ngpt, nlev, ncol = 2, 3, 15, 3
    tau = rng.uniform(0.0, 3.0, size=(nband, ngpt, nlev, ncol))
    ssa = np.ones((nband, ngpt, nlev, ncol), dtype=np.float64)
    g = np.zeros((nband, ngpt, nlev, ncol), dtype=np.float64)
    zenith = np.array([0.2, 0.9, 1.4], dtype=np.float64)
    albedo = np.array([0.0, 0.3, 0.8], dtype=np.float64)
    solar_flux = np.full((nband, ngpt), 200.0, dtype=np.float64)
    weights = np.full((nband, ngpt), 1.0 / ngpt, dtype=np.float64)

    ref = sw_two_stream(tau, ssa, g, zenith, albedo, solar_flux, weights)
    solar_flux_col = np.broadcast_to(solar_flux[:, :, None], (nband, ngpt, ncol))
    got = sw_two_stream_jax(
        jnp.asarray(tau),
        jnp.asarray(ssa),
        jnp.asarray(g),
        jnp.asarray(zenith),
        jnp.asarray(albedo),
        jnp.asarray(solar_flux_col),
        jnp.asarray(weights),
    )
    for actual, expected in zip(got, ref):
        arr = np.asarray(actual)
        assert np.all(np.isfinite(arr))
        np.testing.assert_allclose(arr, expected, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_array_call_parity(planet_name):
    with planet(planet_name):
        comp, s_np = _make_sw_state(planet_name, as_jax=False)
        _, s_jx = _make_sw_state(planet_name, as_jax=True)
        tend_np, diag_np = comp.array_call(s_np)
        tend_jx, diag_jx = comp.array_call(s_jx)

        np.testing.assert_allclose(
            np.asarray(tend_jx["T"]), tend_np["T"], rtol=1e-6, atol=1e-9
        )
        assert set(diag_jx.keys()) == set(diag_np.keys())
        for key in diag_np:
            np.testing.assert_allclose(
                np.asarray(diag_jx[key]),
                diag_np[key],
                rtol=1e-6,
                atol=1e-6,
                err_msg=f"{planet_name}: diagnostic {key!r}",
            )


@pytest.mark.parametrize("planet_name", PLANETS)
def test_log_interpolation_parity(planet_name):
    """A table with ``k_interpolation = "log"`` is read by the same rule on JAX
    as on NumPy, with and without H2O and CO2 axes."""
    with planet(planet_name):
        comp, s_np = _make_sw_state(planet_name, as_jax=False)
        _, s_jx = _make_sw_state(planet_name, as_jax=True)
        comp._table = dict(comp._table, k_interpolation=np.array("linear"))
        linear = comp.array_call(s_np)[0]["T"]
        comp._table = dict(comp._table, k_interpolation=np.array("log"))
        comp._jax_table = None
        tend_np, _ = comp.array_call(s_np)
        tend_jx, _ = comp.array_call(s_jx)
        assert np.abs(tend_np["T"] - linear).max() > 1e-3 * np.abs(linear).max()
        np.testing.assert_allclose(
            np.asarray(tend_jx["T"]), tend_np["T"], rtol=1e-6, atol=1e-9)


def test_night_column_is_zero_with_finite_gradient():
    with planet("earth"):
        comp, s_jx = _make_sw_state("earth", as_jax=True)
        tend, diag = comp.array_call(s_jx)

        for key in (
            "upwelling_shortwave_flux_in_air",
            "downwelling_shortwave_flux_in_air",
            "upwelling_shortwave_flux_in_air_per_band",
            "downwelling_shortwave_flux_in_air_per_band",
        ):
            np.testing.assert_array_equal(np.asarray(diag[key])[:, 2], 0.0)
        np.testing.assert_array_equal(np.asarray(tend["T"])[:, 2], 0.0)

        def loss(T):
            t, _ = comp.array_call({**s_jx, "T": T})
            return jnp.sum(t["T"] ** 2)

        grad_T = np.asarray(jax.grad(loss)(s_jx["T"]))
        assert np.all(np.isfinite(grad_T))
        np.testing.assert_array_equal(grad_T[:, 2], 0.0)


def test_gradient_matches_finite_difference():
    with planet("earth"):
        comp, s_jx = _make_sw_state("earth", as_jax=True, zenith=[0.3, 0.7, 1.1])

        def loss(T):
            t, _ = comp.array_call({**s_jx, "T": T})
            return jnp.sum(t["T"] ** 2)

        directional_fd_check(loss, s_jx["T"], h=1e-4, rtol=1e-5, seed=0)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_jit_matches_eager(planet_name):
    with planet(planet_name):
        comp, s_jx = _make_sw_state(planet_name, as_jax=True)
        eager_tend, eager_diag = comp.array_call(s_jx)
        jitted_tend, jitted_diag = jax.jit(comp.array_call)(s_jx)
        np.testing.assert_allclose(
            np.asarray(jitted_tend["T"]), np.asarray(eager_tend["T"]), rtol=1e-9, atol=1e-12
        )
        for key in eager_diag:
            np.testing.assert_allclose(
                np.asarray(jitted_diag[key]),
                np.asarray(eager_diag[key]),
                rtol=1e-9,
                atol=1e-9,
                err_msg=f"{planet_name} jit diagnostic {key!r}",
            )


@pytest.mark.parametrize(
    "case,word",
    [
        ("parmentier", "optics"),
        ("diag1", "diagnostics_level"),
        ("non_premixed", "pre-mixed"),
        ("multi_gas", "single-gas"),
        ("esft", "additive"),
        ("seven_d", "co2_vmr_grid=False"),
        ("missing_h2o_grid", "H2O"),
        ("continuum", "continuum_kappa"),
    ],
)
def test_refusals(case, word):
    if case == "parmentier":
        comp = CorkShortwaveRadiation(optics="parmentier")
    elif case == "diag1":
        comp = CorkShortwaveRadiation(
            optics="correlated_k", table="earth_low_res_sw", diagnostics_level=1
        )
    else:
        comp = CorkShortwaveRadiation(optics="correlated_k", table="earth_low_res_sw")
        if case == "non_premixed":
            comp._premixed_bg = False
            comp._fully_premixed = False
        elif case == "multi_gas":
            comp._table = dict(comp._table, k_coefficients=np.zeros((2, 2, 2, 2, 2, 2)))
        elif case == "esft":
            comp._table = dict(comp._table, overlap_method=np.array("esft"))
        elif case == "seven_d":
            comp._table = dict(comp._table, k_coefficients=np.zeros((1, 2, 2, 2, 2, 2, 2)))
            comp._has_co2_axis = False
        elif case == "missing_h2o_grid":
            table = dict(comp._table)
            del table["h2o_vmr_grid"]
            comp._table = table
        elif case == "continuum":
            comp._table = dict(comp._table, continuum_kappa=np.ones((3, 2, 2, 2)))

    with pytest.raises(NotImplementedError, match=word) as info:
        comp.array_call({"T": jnp.ones((10, 2))})
    assert "CorkShortwaveRadiation" in str(info.value)
