"""Separate gases (O3, CH4, N2O) in CORK longwave tables without a water axis."""
import numpy as np
import pytest
from sympl import get_constant, set_constant

from climt import get_default_state, get_grid, load_atmospheric_properties, reset_atmospheric_properties
from climt._components.cork import CorkLongwaveRadiation
from climt._components.cork.common import MOLAR_MASS
from climt._components.cork.optics import minor_gases as mg
from climt._components.cork.optics.correlated_k import load_k_table
from climt._core.constants import dry_air_molar_mass

GASES = ("CH4", "O3")
ALWAYS = {"air_temperature", "air_pressure", "air_pressure_on_interface_levels",
          "surface_temperature", "surface_longwave_emissivity",
          "longwave_optical_thickness_due_to_cloud"}
CH4 = mg.MINOR_GAS_STATE_NAME["CH4"]
O3 = mg.MINOR_GAS_STATE_NAME["O3"]
NLEV, NCOL = 12, 3


def dry_table(k_main=1.0, minor=True, rule="log", dtype=np.float32):
    """3 bands of 4 g-points on 5 temperatures and 6 pressures, like the shipped Titan table:
    k per kg of air, no amount axis, nodes below 1 Pa that single precision rounds."""
    rng = np.random.default_rng(0)
    T = np.linspace(80.0, 320.0, 5)
    lnp = np.log(np.logspace(-1.7, 5.3, 6))
    shape = (3, 4, 5, 6)

    def k(scale):           # sorted in g, varying in T and p
        a = np.sort(rng.lognormal(0.0, 2.0, (3, 4)), axis=1)[:, :, None, None]
        return scale * a * (T[:, None] / 200.0) ** rng.uniform(-1, 2) * np.exp(0.4 * (lnp - 11.0))

    t = {"k_coefficients": (k_main * k(1e-5))[None], "gpoint_weights": np.tile([0.3, 0.4, 0.2, 0.1], (3, 1)),
         "temperature_grid": T, "pressure_grid_log": lnp,
         "band_wavenumber_limits": np.array([[10.0, 300.0], [300.0, 700.0], [700.0, 1500.0]]),
         "planck_fraction": np.full(shape[:3], 1 / 3)}
    if minor:
        mask = np.array([[0, 1, 1], [1, 1, 0]])
        t["minor_k_coefficients"] = np.stack([k(3e-3), k(3e-1)]) * mask[:, :, None, None, None]
        t["minor_gas_band_mask"] = mask.astype(np.int8)
    t = {name: v.astype(dtype) if v.dtype.kind == "f" else v for name, v in t.items()}
    t.update(gas_names=np.array(["effective"]), overlap_method=np.array("additive"),
             k_interpolation=np.array(rule))
    if minor:
        t["minor_gas_names"] = np.array(",".join(GASES))
    return t


def component(tmp_path, table, name="t"):
    path = tmp_path / f"{name}.npz"
    np.savez(path, **table)
    return CorkLongwaveRadiation(optics="correlated_k", table=str(path))


def make_state(comp, ch4=0.02, o3=1e-5):
    state = get_default_state([comp], grid_state=get_grid(nx=NCOL, ny=1, nz=NLEV))
    rng = np.random.default_rng(1)
    state["air_temperature"].values[:] = 90.0 + 150.0 * rng.random((NLEV, 1, NCOL))
    for name, x in ((CH4, ch4), (O3, o3)):
        if name in state:
            state[name].values[:] = x * (0.5 + rng.random((NLEV, 1, NCOL)))
    return state


def fluxes(comp, state):
    tend, d = comp(state)
    out = {name: d[name].values for name in (
        "upwelling_longwave_flux_in_air", "downwelling_longwave_flux_in_air",
        "longwave_optical_depth_per_band")}
    return {**out, "tendency": tend["air_temperature"].values}


def jax_fluxes(comp, state):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    from climt._core.util import numpy_version_of
    raw = numpy_version_of(state)
    tend, d = comp.array_call({p.get("alias", name): jax.numpy.asarray(raw[name])
                               for name, p in comp.input_properties.items()})
    assert isinstance(tend["T"], jax.Array)
    return {**{k: np.asarray(d[k]) for k in ("upwelling_longwave_flux_in_air",
                                             "downwelling_longwave_flux_in_air",
                                             "longwave_optical_depth_per_band")},
            "tendency": np.asarray(tend["T"])}


def assert_same(got, want, rtol=1e-12):
    assert set(got) == set(want)
    for name, x in want.items():
        assert np.all(np.isfinite(x))
        # a heating rate is a small difference of fluxes: judge it against the largest one
        np.testing.assert_allclose(got[name].reshape(x.shape), x, rtol=rtol,
                                   atol=rtol * np.abs(x).max(), err_msg=name)


def test_the_state_needs_only_what_the_table_has(tmp_path):
    comp = component(tmp_path, dry_table())
    assert set(comp.input_properties) == ALWAYS | {CH4, O3}
    assert comp.input_properties[CH4]["units"] == "mole/mole"
    assert set(component(tmp_path, dry_table(minor=False)).input_properties) == ALWAYS


def test_a_table_flagged_as_premixed_but_without_the_axis_needs_no_humidity(tmp_path):
    t = dry_table()
    t.update(gas_names=np.array(["n2"]), background_is_premixed=np.array("true"))
    comp = component(tmp_path, t)
    assert set(comp.input_properties) == ALWAYS | {CH4, O3}
    plain = component(tmp_path, dry_table(), "plain")
    assert_same(fluxes(comp, make_state(comp)), fluxes(plain, make_state(plain)), rtol=0)


@pytest.mark.parametrize("rule", ["linear", "log"])
def test_without_the_gases_the_fluxes_are_those_of_the_main_table(tmp_path, rule):
    comp = component(tmp_path, dry_table(rule=rule))
    plain = component(tmp_path, dry_table(rule=rule, minor=False), "plain")
    got = fluxes(comp, make_state(comp, ch4=0.0, o3=0.0))
    assert_same(got, fluxes(plain, make_state(plain)), rtol=0)
    changed = fluxes(comp, make_state(comp))["upwelling_longwave_flux_in_air"]
    assert np.abs(changed - got["upwelling_longwave_flux_in_air"]).max() > 1.0


@pytest.mark.parametrize("rule", ["linear", "log"])
def test_over_air_that_absorbs_nothing_a_gas_acts_alone(tmp_path, rule):
    """The same fluxes as a table that holds the gas in its main k, at a fixed mass
    fraction: that one has no separate gas, no overlap and no molar mass."""
    x = 0.02
    t = dry_table(k_main=0.0, rule=rule, dtype=np.float64)
    comp = component(tmp_path, t)
    state = make_state(comp, o3=0.0)
    state[CH4].values[:] = x
    alone = dry_table(minor=False, rule=rule, dtype=np.float64)
    q = x * MOLAR_MASS["ch4"] / dry_air_molar_mass()
    alone["k_coefficients"] = q * t["minor_k_coefficients"][:1]
    main = component(tmp_path, alone, "alone")
    want = fluxes(main, make_state(main))
    assert_same(fluxes(comp, state), want)
    assert want["longwave_optical_depth_per_band"].max() > 0.1

    state[CH4].values[:] = 0.0              # nothing absorbs at all
    clear = fluxes(comp, state)
    assert not clear["tendency"].any() and not clear["downwelling_longwave_flux_in_air"].any()


@pytest.mark.parametrize("rule", ["linear", "log"])
@pytest.mark.parametrize("k_main", [0.0, 1.0])
def test_all_three_paths_agree(tmp_path, monkeypatch, k_main, rule):
    comp = component(tmp_path, dry_table(k_main=k_main, rule=rule))
    state = make_state(comp)
    numba = fluxes(comp, state)
    assert_same(jax_fluxes(comp, state), numba)
    monkeypatch.setattr(mg, "_use_kernel", lambda xp: False)
    assert_same(fluxes(comp, state), numba)


@pytest.mark.parametrize("table", ["titan_lw", "trappist1e_hab2_lw"])
def test_jax_runs_the_shipped_tables_without_axes(table):
    comp = CorkLongwaveRadiation(optics="correlated_k", table=table)
    state = make_state(comp)
    assert_same(jax_fluxes(comp, state), fluxes(comp, state))


def test_jax_gradient_and_jit(tmp_path):
    jax = pytest.importorskip("jax")
    comp = component(tmp_path, dry_table(k_main=0.0))
    state = make_state(comp)
    jax_fluxes(comp, state)
    from climt._core.util import numpy_version_of
    raw = numpy_version_of(state)
    args = {p.get("alias", name): jax.numpy.asarray(raw[name])
            for name, p in comp.input_properties.items()}

    def olr(x):
        return comp.array_call({**args, "minor_CH4": x})[1]["upwelling_longwave_flux_in_air"][-1].sum()

    x = args["minor_CH4"]
    np.testing.assert_allclose(jax.jit(olr)(x), olr(x), rtol=1e-12)
    g = np.asarray(jax.grad(olr)(x))
    assert np.all(np.isfinite(g)) and np.any(g != 0)
    d = 1e-6
    np.testing.assert_allclose((olr(x + d) - olr(x - d)) / (2 * d), g.sum(), rtol=1e-5)


@pytest.fixture
def heavy_air():
    """A planet whose air is 43.34 g/mol (Mars), with Earth's gravity and heat capacity."""
    set_constant("molar_mass_of_dry_air", 43.34, "g/mol")
    set_constant("gas_constant_of_dry_air", 191.8, "J/kg/K")


@pytest.mark.parametrize("as_jax", [False, True])
def test_the_mass_of_a_gas_follows_the_planets_air(tmp_path, as_jax, request):
    """In heavier air a mole fraction is less mass: like 28.97 / 43.34 times the
    amount in Earth's air."""
    run = jax_fluxes if as_jax else fluxes
    comp = component(tmp_path, dry_table())
    state = make_state(comp)
    scaled = make_state(comp)
    for name in (CH4, O3):
        scaled[name].values[:] *= 28.97 / 43.34
    earth, want = run(comp, state), run(comp, scaled)
    request.getfixturevalue("heavy_air")
    got = run(comp, state)                  # the same component: constants are read at the call
    assert_same(got, want)
    d = np.abs(got["upwelling_longwave_flux_in_air"] - earth["upwelling_longwave_flux_in_air"])
    assert d.max() > 0.5


def test_dry_air_molar_mass():
    assert dry_air_molar_mass() == 28.97                            # exact: Earth's results
    set_constant("gas_constant_of_dry_air", 296.8, "J/kg/K")        # nitrogen
    assert dry_air_molar_mass() == pytest.approx(28.014, abs=1e-3)
    set_constant("molar_mass_of_dry_air", 0.0274, "kg/mol")         # a planet's own value
    assert dry_air_molar_mass() == pytest.approx(27.4, rel=1e-14)


def test_a_planet_leaves_no_molar_mass_behind():
    before = dry_air_molar_mass()
    load_atmospheric_properties("titan")
    assert dry_air_molar_mass() == 27.4
    reset_atmospheric_properties()
    assert dry_air_molar_mass() == before
    with pytest.raises(KeyError):
        get_constant("molar_mass_of_dry_air", "g/mol")


@pytest.mark.parametrize("names, axis", [(["co2"], False), (["h2o"], True)])
def test_a_main_k_per_kg_of_one_gas_is_refused(tmp_path, names, axis):
    """The random overlap needs the band's whole main optical depth, one k per kg of air."""
    t = dry_table()
    t["gas_names"] = np.array(names)
    if axis:
        t["h2o_vmr_grid"] = np.array([1e-6, 1e-2])
        t["k_coefficients"] = np.stack([t["k_coefficients"]] * 2, axis=-1)
    with pytest.raises(ValueError, match="pre-mixed background"):
        component(tmp_path, t)


def test_an_unknown_gas_is_refused(tmp_path):
    t = dry_table()
    t["minor_gas_names"] = np.array("CH4,CO2")
    with pytest.raises(ValueError, match="'CO2' is not one of"):
        component(tmp_path, t)


def test_the_builder_takes_the_runtimes_list():
    from scripts.spectral.cork.recipe import MINOR_GASES
    from scripts.spectral.data.kappa import MOLAR_MASS_G
    assert MINOR_GASES == tuple(mg.MINOR_GAS_STATE_NAME)
    assert MOLAR_MASS_G["CH4"] == MOLAR_MASS["ch4"] == 16.043
    assert load_k_table("titan_lw")["k_coefficients"].ndim == 5     # as dry_table
