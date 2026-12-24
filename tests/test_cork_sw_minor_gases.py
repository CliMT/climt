"""Gases stored apart (CO2, O3, O2, CH4) in a CORK shortwave table, at runtime amounts."""
import numpy as np
import pytest

from climt._components.cork.optics import minor_gases as mg
from climt._components.cork.optics.correlated_k import load_k_table

GASES = ("CO2", "O3", "O2", "CH4")
BASE = "trappist1e_hab1_sw_g2"          # a table with an H2O axis and no gases apart
AMOUNTS = {"CO2": 4e-4, "O3": 1e-6, "O2": 0.2095, "CH4": 1.8e-6}


@pytest.fixture(scope="module")
def table_path(tmp_path_factory):
    """``BASE`` plus synthetic gases: k ~ the main k in another
    order of g, scaled so that each gas's optical depth is of order 0.1 to 1."""
    t = dict(load_k_table(BASE))
    k = np.asarray(t["k_coefficients"], dtype=np.float64)[0, ..., 3]
    k = k / k.max(axis=1, keepdims=True).clip(1e-30)
    nb = k.shape[0]
    mask = np.ones((len(GASES), nb), dtype=np.int8)
    mask[1, 0] = 0
    mask[3, 1:] = 0
    mk = np.stack([np.roll(k, s, axis=1) * 1e-4 / AMOUNTS[g] for s, g in enumerate(GASES)])
    t["minor_k_coefficients"] = (mk * mask[:, :, None, None, None]).astype(np.float32)
    t["minor_gas_band_mask"] = mask
    t["minor_gas_names"] = np.asarray(",".join(GASES))
    path = tmp_path_factory.mktemp("sw_minor") / "t.npz"
    np.savez(path, **t)
    return str(path)


def _run(table, amounts, as_jax=False, cloud=0.0):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkShortwaveRadiation
    comp = CorkShortwaveRadiation(optics="correlated_k", table=table)
    state = get_default_state([comp], grid_state=get_grid(nx=3, ny=1, nz=20))
    state["solar_zenith_angle"].values[:] = [[0.0, 0.8, 1.3]]
    state["specific_humidity"].values[:] = 1e-3
    state["shortwave_optical_thickness_due_to_cloud"].values[5] = cloud
    state["single_scattering_albedo_due_to_cloud"].values[5] = 0.99
    state["cloud_asymmetry_parameter"].values[5] = 0.85
    for gas, a in amounts.items():
        state[mg.MINOR_GAS_STATE_NAME[gas]].values[:] = a
    if as_jax:
        import jax.numpy as jnp
        from climt._core.util import numpy_version_of
        raw = numpy_version_of(state)
        tend, diag = comp.array_call({
            prop.get("alias", name): jnp.asarray(raw[name])
            for name, prop in comp.input_properties.items()})
        q = np.asarray(tend["T"]) * 86400.0
        return tuple(np.asarray(diag[f"{d}welling_shortwave_flux_in_air"])
                     for d in ("up", "down")) + (q,)
    _, diag = comp(state)
    return tuple(diag[n].values for n in (
        "upwelling_shortwave_flux_in_air", "downwelling_shortwave_flux_in_air",
        "air_temperature_tendency_from_shortwave"))


def test_input_properties(table_path):
    from climt._components.cork import CorkShortwaveRadiation
    old = CorkShortwaveRadiation(optics="correlated_k", table=BASE)
    assert not set(mg.MINOR_GAS_STATE_NAME.values()) & set(old.input_properties)
    new = CorkShortwaveRadiation(optics="correlated_k", table=table_path)
    for gas in GASES:
        assert new.input_properties[mg.MINOR_GAS_STATE_NAME[gas]]["units"] == "mole/mole"


def test_zero_amounts_give_the_fluxes_of_the_table_without(table_path):
    for a, b in zip(_run(table_path, {g: 0.0 for g in GASES}), _run(BASE, {})):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("gas", GASES)
def test_more_gas_lowers_the_surface_flux(table_path, gas):
    less = _run(table_path, AMOUNTS)[1][0]
    more = _run(table_path, {**AMOUNTS, gas: 2 * AMOUNTS[gas]})[1][0]
    assert np.all(more < less)


@pytest.mark.parametrize("cloud", [0.0, 10.0])
def test_jax_matches_numpy(table_path, cloud):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    ref = _run(table_path, AMOUNTS, cloud=cloud)
    out = _run(table_path, AMOUNTS, as_jax=True, cloud=cloud)
    for a, b in zip(out, ref):
        np.testing.assert_allclose(a.reshape(b.shape), b, rtol=1e-9, atol=1e-9)
