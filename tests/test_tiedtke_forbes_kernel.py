"""TiedtkeForbesClouds's kernel against ECMWF's own code (data/tiedtke_forbes, made by
scripts/experiments/tiedtke_forbes/make_reference.py), and its budgets."""
import functools
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from climt._components.tiedtke_forbes.kernel import Convection, tiedtke_forbes, excess_vapour, tidy
from climt._components.tiedtke_forbes.params import TiedtkeForbesParams, tiedtke_forbes_constants, huang_curves

ROOT = Path(__file__).resolve().parents[1]
BOUNDS = {"T": 1e-10, "water": 1e-13, "cover": 1e-11, "flux": 1e-13}     # K, kg/kg, 1, kg m-2 s-1
SPECIES = ("liquid", "ice", "rain", "snow")


# ---- ECMWF's constants, curves and columns ------------------------------------------------------------------------

def script(name):
    """A script of scripts/experiments/tiedtke_forbes as a module."""
    spec = importlib.util.spec_from_file_location(f"tiedtke_forbes_{name}", ROOT / f"scripts/experiments/tiedtke_forbes/{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ECMWF = script("lifted_column").ECMWF
random_columns = script("make_reference").random_columns


@functools.lru_cache(maxsize=None)
def reference(name):
    with np.load(ROOT / "tests/data/tiedtke_forbes" / f"{name}.npz") as data:
        return {key: data[key] for key in data.files}


def arguments(fields, dt):
    """The arguments of ``tiedtke_forbes`` from ECMWF's inputs, whose first level is the top."""
    given = lambda name: fields[name][::-1]                                                      # noqa: E731
    before = lambda name, tendency: given(name) + dt * fields.get(tendency, np.zeros(1))[::-1]   # noqa: E731
    water = (fields["pclv"] + dt * fields.get("tendency_tmp_cld", 0.))[:, ::-1]
    mass_flux = given("pmfu") + given("pmfd")
    convection = Convection(active=fields["ldcum"], kind=fields["ktype"], detrained=given("plude"),
                            detrained_snow=given("psnde"), updraught_liquid=given("plu"),
                            mass_flux=np.concatenate([np.full((1, mass_flux.shape[1]), np.nan), mass_flux]))
    return dict(T=before("pt", "tendency_tmp_t"), q=before("pq", "tendency_tmp_q"), liquid=water[0], ice=water[1],
                rain=water[2], snow=water[3], cover=before("pa", "tendency_tmp_a"), p=given("pap"), p_int=given("paph"),
                omega=given("pvervel"), heating=given("phrsw") + given("phrlw"), land=fields["plsm"] > .5, dt=dt,
                convection=convection, clipped=given("psupsat"))


def case(name, dt=None):
    """The arguments and ECMWF's outputs of a reference file. A step of ``random.npz`` is chosen with ``dt``."""
    data = reference(name)
    prefix = "out_" if dt is None else f"out{dt}_"
    dt = float(data["dt"]) if dt is None else float(dt)
    return (arguments({key[3:]: value for key, value in data.items() if key.startswith("in_")}, dt),
            {key[len(prefix):]: value for key, value in data.items() if key.startswith(prefix)})


def load_jax():
    """JAX with 64 bits; the test is skipped without JAX."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return jax


@functools.lru_cache(maxsize=None)
def compiled():
    return load_jax().jit(tiedtke_forbes, static_argnames="constants")


def run(xp, given, constants=ECMWF, params=TiedtkeForbesParams()):
    if xp == "numpy":
        return tiedtke_forbes(**given, constants=constants, params=params)
    return load_jax().tree.map(np.asarray, compiled()(**given, constants=constants, params=params))


def differences(step, given, theirs):
    """The largest difference from ECMWF's code of each kind, for condensate and cover below 100 Pa, see
    ``test_condensate_above_the_scheme_is_not_lost``."""
    dt = given["dt"]
    change = {name: dt * theirs[f"tendency_loc_{name}"][..., ::-1, :] for name in ("t", "q", "a", "cld")}
    largest = lambda ours, reference: float(np.max(np.abs(ours - reference)))                    # noqa: E731
    below = given["p"] > 100.
    return {
        "T": largest(step.temperature_change, change["t"]),
        "water": max(
            [largest(step.vapour_change, change["q"])]
            + [largest(getattr(step, name)[below], (given[name] + change["cld"][n])[below])
               for n, name in enumerate(SPECIES)]),
        "cover": largest(step.cover[below], (given["cover"] + change["a"])[below]),
        "flux": max(largest(step.rain_flux, theirs["pfplsl"][::-1]),
                    largest(step.snow_flux, theirs["pfplsn"][::-1]))}


def within(found):
    return all(found[kind] <= bound for kind, bound in BOUNDS.items())


both = pytest.mark.parametrize("xp", ("numpy", pytest.param("jax", marks=pytest.mark.jax)))


# ---- against ECMWF's code -----------------------------------------------------------------------------------------

def test_the_constants_are_ecmwfs():
    names = dict(gravity="rg", r_dry="rd", r_vap="rv", cp_dry="rcpd", latent_vapour="rlvtt", latent_fusion="rlmlt", melting="rtt")
    for field, name in names.items():
        assert getattr(ECMWF, field) == reference("ecmwf")[f"const_{name}"], field


@both
def test_ecmwfs_case(xp):
    given, theirs = case("ecmwf")
    found = differences(run(xp, given), given, theirs)
    assert within(found), found


@both
@pytest.mark.parametrize("dt", (60, 600, 7200))
def test_warm_rainy_and_freezing_columns(xp, dt):
    given, theirs = case("random", dt)
    found = differences(run(xp, given), given, theirs)
    assert within(found), found


@both
def test_condensate_above_the_scheme_is_not_lost(xp):
    """ECMWF's code turns condensate below the limit into vapour there too, but does not report that the condensate went."""
    given, theirs = case("random", 600)
    step = run(xp, given)
    assert np.all(theirs["tendency_loc_cld"][:4, 0] == 0) and np.abs(theirs["tendency_loc_q"][0]).max() * 600 > 1e-9
    change = step.vapour_change[-1] + sum(getattr(step, name)[-1] - given[name][-1] for name in SPECIES)
    assert np.abs(change).max() < 1e-18


OFF = {
    "melting": dict(melting_time=1e30),
    "rain that freezes slowly": dict(rain_freezing_factor=0.),
    "rain that freezes fast": dict(refreezing_time=1e30),
    "evaporation of rain": dict(rain_evaporation_factor=0.),
    "evaporation of snow": dict(snow_evaporation_factor=0.),
    "riming": dict(riming_factor=0.),
    "rain formed by cloud": dict(autoconversion_factor=0.),
    "rain formed by falling rain": dict(accretion_factor=0.),
    "snow formation": dict(snow_rate=0.),
    "growth of ice": dict(ice_growth_factor=0.),
    "erosion": dict(erosion_rate=0.),
    "faster erosion by convection": dict(convective_erosion_factor=1.),
    "supersaturation over ice": dict(supersaturation_intercept=1., supersaturation_slope=0.),
    "new cloud": dict(critical_humidity=1.),
    "instant freezing": dict(instant_freezing_depth=1000.),
    "slower growth at the cloud top": dict(cloud_top_growth=1.),
}


@both
@pytest.mark.parametrize("process", OFF)
def test_every_process_matters(xp, process):
    given, theirs = case("random", 600)
    assert not within(differences(run(xp, given, params=TiedtkeForbesParams()._replace(**OFF[process])), given, theirs))


@both
@pytest.mark.parametrize("name", ("omega", "heating", "clipped", "mass_flux", "detrained", "detrained_snow",
                                  "updraught_liquid", "kind"))
def test_every_input_matters(xp, name):
    given, theirs = case("random", 600)
    if name in Convection._fields:
        off = given["convection"]._replace(**{name: 0 * np.nan_to_num(getattr(given["convection"], name))})
        changed = dict(given, convection=off)
    else:
        changed = dict(given, **{name: 0 * given[name]})
    assert not within(differences(run(xp, changed), given, theirs))


@both
@pytest.mark.parametrize("name", ("mass_flux", "detrained", "detrained_snow", "updraught_liquid"))
@pytest.mark.parametrize("by", (1, -1))
def test_convection_belongs_to_its_layer(xp, name, by):
    given, theirs = case("random", 600)
    moved = np.roll(np.nan_to_num(getattr(given["convection"], name)), by, axis=0)
    changed = dict(given, convection=given["convection"]._replace(**{name: moved}))
    assert not within(differences(run(xp, changed), given, theirs))


# ---- budgets ------------------------------------------------------------------------------------------------------

def many_columns(dt, **parts):
    """500 random columns. Of the convective fields only those named in ``parts`` are kept."""
    given = arguments(random_columns(500, seed=21), dt)
    given["convection"] = given["convection"]._replace(**{
        name: 0. * np.nan_to_num(getattr(given["convection"], name))
        for name in ("detrained", "detrained_snow", "mass_flux") if not parts.get(name)})
    return dict(given, clipped=None)


def leftovers(given, step, constants=ECMWF):
    """What the budgets of water (kg/m2) and heat (J/m2) leave over in each column, before detrainment is counted."""
    c, dt = constants, given["dt"]
    mass = (given["p_int"][:-1] - given["p_int"][1:]) / c.gravity
    change = {name: getattr(step, name) - given[name] for name in SPECIES}
    water = (mass * (step.vapour_change + sum(change.values()))).sum(0) + dt * (step.rain_flux[0] + step.snow_flux[0])
    heat = (mass * (c.cp_dry * step.temperature_change + c.latent_vapour * step.vapour_change
                    - c.latent_fusion * (change["ice"] + change["snow"]))).sum(0) - c.latent_fusion * dt * step.snow_flux[0]
    return water, heat


def detrained(given, constants=ECMWF, params=TiedtkeForbesParams()):
    """The condensate that the scheme accepts from convection, kg/m2 of a layer, and the frozen part of it."""
    convection, dt = given["convection"], given["dt"]
    mass = (given["p_int"][:-1] - given["p_int"][1:]) / constants.gravity
    amount = dt * convection.detrained
    below = np.concatenate([np.zeros((1, amount.shape[1])), convection.updraught_liquid[:-1]])
    accepted = convection.active & (amount / mass > params.least_condensate) & (below > 1e-14) & (given["p"] > 100.)
    accepted[0] = False
    warm = np.clip((given["T"] - 250.16) / 23, 0, 1)**2
    return amount * accepted, amount * accepted * (1 - warm)


def without_excess(given, constants=ECMWF, params=TiedtkeForbesParams()):
    """The columns after their excess vapour has condensed, with the amount as ``clipped``."""
    state = tidy(*(given[name] for name in ("T", "q", *SPECIES, "cover", "p")), constants, params)
    excess = excess_vapour(state.T, state.q, state.cover, given["p"], constants, params)
    cold = state.T <= constants.melting - params.instant_freezing_depth
    warming = (constants.latent_vapour + cold * constants.latent_fusion) / constants.cp_dry * excess
    stays = ~(cold & (state.T + warming > constants.melting - params.instant_freezing_depth))
    changed = state._replace(T=state.T + stays * warming, q=state.q - stays * excess)._asdict()
    return dict(given, **changed, clipped=stays * excess), stays * excess * (1 - cold), stays * excess * cold


def check(step):
    for name in SPECIES:
        assert getattr(step, name).min() >= 0
    assert step.cover.min() >= 0 and step.cover.max() <= 1


@both
@pytest.mark.parametrize("dt", (1., 600., 7200.))
@pytest.mark.parametrize("columns", ("no convection", "subsidence", "detrained cloud", "excess removed first",
                                     "low limit"))
def test_heat_and_water_close(xp, dt, columns):
    params = TiedtkeForbesParams(least_condensate=1e-13) if columns == "low limit" else TiedtkeForbesParams()
    given = many_columns(dt, mass_flux=columns == "subsidence", detrained=columns == "detrained cloud")
    mass = (given["p_int"][:-1] - given["p_int"][1:]) / ECMWF.gravity
    # Water that comes into the layers from outside, and the ice in it, kg/m2.
    if columns == "excess removed first":
        given, liquid, ice = without_excess(given)
        assert (liquid > 0).mean() > .05 and (ice > 0).mean() > .01
        water_in, ice_in = mass * (liquid + ice), mass * ice
    else:
        water_in, ice_in = detrained(given)
        assert (water_in > 0).any() == (columns == "detrained cloud")
    step = run(xp, given, params=params)
    water, heat = leftovers(given, step)
    assert np.abs(water - water_in.sum(0)).max() < 1e-9
    assert np.abs(heat + ECMWF.latent_fusion * ice_in.sum(0)).max() < 1e-2
    check(step)


@both
def test_detrained_snow_heats_the_air(xp):
    """ECMWF's code adds its water, and heats the air by L_v per kg of it, because its energy sum leaves it out."""
    given = many_columns(600., detrained_snow=True)
    step = run(xp, given)
    convection = given["convection"]
    added = 600. * (convection.active * convection.detrained_snow * (given["p"] > 100.))[1:].sum(0)
    water, heat = leftovers(given, step)
    assert np.abs(water - added).max() < 1e-9
    snowed = added > 0
    np.testing.assert_allclose((heat / np.where(snowed, added, 1.))[snowed], ECMWF.latent_vapour, rtol=1e-6)
    check(step)


@both
def test_tidying_twice_changes_nothing(xp):
    given = many_columns(600.)
    once = tidy(*(given[name] for name in ("T", "q", *SPECIES, "cover", "p")), ECMWF, TiedtkeForbesParams())
    if xp == "jax":
        once = load_jax().tree.map(load_jax().numpy.asarray, once)
    for first, second in zip(once, tidy(*once, given["p"], ECMWF, TiedtkeForbesParams())):
        np.testing.assert_array_equal(first, second)


# ---- climt's constants and curves ---------------------------------------------------------------------------------

def test_huangs_slopes_are_those_of_his_curves():
    """To 1e-7 per K. The slope over liquid goes through 0 near 175 K, where the fit turns round."""
    T, h = np.linspace(175., 340., 500), .005
    after, before = huang_curves(T + h, np), huang_curves(T - h, np)
    for phase in (0, 1):
        measured = np.log(after[phase] / before[phase]) / (2 * h)
        np.testing.assert_allclose(huang_curves(T, np)[2 + phase], measured, rtol=0, atol=1e-7)


def test_the_pressures_are_climts():
    from climt._core.saturation import _es_ice, _es_liquid
    T = np.linspace(160., 345., 500)
    celsius = np.maximum(T - 273.15, -100.)
    liquid, ice, slope_liquid, slope_ice = huang_curves(T, np)
    np.testing.assert_array_equal(liquid, _es_liquid(celsius))
    np.testing.assert_array_equal(ice, _es_ice(celsius))
    cold = T < 173.15
    assert np.all(slope_liquid[cold] == 0) and np.all(slope_ice[cold] == 0)
    assert np.all(slope_liquid[T > 176.] > 0) and np.all(slope_ice[~cold] > 0)


@pytest.mark.jax
def test_huangs_curves_in_jax():
    jax = load_jax()
    T = np.linspace(160., 345., 500)
    for ours, twin in zip(huang_curves(T, np), huang_curves(jax.numpy.asarray(T), jax.numpy)):
        np.testing.assert_allclose(twin, ours, rtol=1e-14)


def test_the_constants_are_those_of_the_registry():
    from sympl import get_constant, reset_constants, set_constant
    assert tiedtke_forbes_constants().curves is huang_curves
    names = dict(gravity=("gravitational_acceleration", "m/s^2"), r_dry=("gas_constant_of_dry_air", "J/kg/K"),
                 r_vap=("gas_constant_of_vapor_phase", "J/kg/K"),
                 cp_dry=("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"),
                 latent_vapour=("latent_heat_of_condensation", "J/kg"), latent_fusion=("latent_heat_of_fusion", "J/kg"),
                 melting=("freezing_temperature_of_liquid_phase", "degK"))
    for field, (name, units) in names.items():
        assert getattr(tiedtke_forbes_constants(), field) == get_constant(name, units), field
    set_constant("gravitational_acceleration", 5., "m/s^2")
    try:
        assert tiedtke_forbes_constants().gravity == 5.
    finally:
        reset_constants()


@both
@pytest.mark.parametrize("dt", (1., 7200.))
def test_heat_and_water_close_with_climts_constants(xp, dt):
    constants = tiedtke_forbes_constants()
    given = many_columns(dt)
    step = run(xp, given, constants=constants)
    water, heat = leftovers(given, step, constants)
    assert np.abs(water).max() < 1e-9 and np.abs(heat).max() < 1e-2
    check(step)
