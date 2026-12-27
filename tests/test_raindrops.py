"""Single raindrops of any condensible, and sums over a spectrum of them (climt._core.raindrops)."""
import contextlib
import importlib.util
import io
from pathlib import Path

import numpy as np
import pytest

import climt
from climt._core import raindrops
from climt._core.exceptions import ConstantNotFoundError

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "rain_evaporation_physics.py"


def constants_of(profile):
    climt.load_atmospheric_properties(profile)
    try:
        return raindrops.drop_constants()
    finally:
        climt.reset_atmospheric_properties()


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("rain_evaporation_physics", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def golden():
    with np.load(ROOT / "tests" / "golden" / "rain_evaporation_physics.npz") as data:
        return dict(data)


def test_the_script_prints_what_it_did_before(script, golden):
    text = io.StringIO()
    with contextlib.redirect_stdout(text):
        script.main()
    assert text.getvalue() == str(golden["printed"])


@pytest.mark.parametrize("name", ("earth", "titan"))
def test_the_script_gives_what_it_did_before(script, golden, name):
    P = script.derived(getattr(script, name.upper()))
    for key in ("rho_a", "Rv", "D", "es", "qs", "F_k", "F_d", "l_cap", "Sc"):
        np.testing.assert_allclose(P[key], golden[f"{name}_{key}"], rtol=1e-12, err_msg=key)
    radius, speed = golden[f"{name}_radius"], golden[f"{name}_speed"]
    # brentq finds both, to its default xtol of 2e-12 and no closer: another platform's libm ends elsewhere within it
    root = dict(rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose([script.v_terminal(r, P) for r in radius], speed, **root)
    np.testing.assert_allclose([script.axis_ratio(r, P) for r in radius], golden[f"{name}_axis"], **root)
    np.testing.assert_allclose([script.ventilation(r, v, P) for r, v in zip(radius, speed)],
                               golden[f"{name}_ventilation"], rtol=1e-12)
    for key, value in script.bulk(P, 8e6, 10. / 3600).items():
        np.testing.assert_allclose(value, golden[f"{name}_10_{key}"], rtol=1e-10, err_msg=key)


def test_the_drag_is_written_once():
    """The number belongs to the fit of the drag; a second copy of the formula would have it too."""
    sources = [*(ROOT / "climt").rglob("*.py"), *(ROOT / "scripts" / "experiments").rglob("*.py")]
    assert [p.name for p in sources if "4.25e4" in p.read_text(encoding="utf-8")] == ["raindrops.py"]


@pytest.mark.parametrize("diameter, speed", ((.5, 2.06), (1., 4.03), (2., 6.49), (3., 8.06), (4., 8.83), (5., 9.09)))
def test_fall_speeds_measured_on_earth(diameter, speed):
    """Gunn and Kinzer (1949, J. Meteor. 6, 243-248), table 2: mm and m/s, in air of 20 degC and 1013 hPa.
    The drag formula gives 1 to 6 % less at every size."""
    c = constants_of("earth")
    assert -.065 < raindrops.terminal_speed(.5e-3 * diameter, 1.204, c) / speed - 1 < 0


def test_fall_speed_on_titan():
    """Graves et al. (2008), as in Loftus and Wordsworth (2021, JGR Planets 126, e2020JE006653), table S1: a drop of
    2.93 mm radius with 23 % (molar) of dissolved nitrogen falls at 1.5 m/s at the surface."""
    c = constants_of("titan")
    methane, nitrogen = .77 * 16.043, .23 * 28.013
    density = (methane + nitrogen) / (methane / c.liquid_density + nitrogen / 745.)     # liquid N2 at 90 K
    c = c._replace(liquid_density=density)
    assert raindrops.terminal_speed(2.93e-3, 5.3, c) == pytest.approx(1.5, rel=.065)


def test_the_size_of_methane_drops():
    """Loftus and Wordsworth (2021), table 3: under one gravity the largest drop of methane is 0.742 that of water.
    They take water's surface tension at 0 degC, 0.0754 N/m."""
    water, methane = constants_of("earth"), constants_of("titan")
    water = water._replace(surface_tension=.0754)
    methane = methane._replace(gravity=water.gravity)
    ratio = raindrops.capillary_length(0., methane) / raindrops.capillary_length(0., water)
    assert ratio == pytest.approx(.742, rel=.005)


def test_small_drops_follow_stokes():
    c = constants_of("earth")
    r = 5e-6
    stokes = 2 / 9 * (c.liquid_density - 1.2) * c.gravity * r**2 / c.viscosity
    assert raindrops.terminal_speed(r, 1.2, c) == pytest.approx(stokes, rel=.02)
    assert raindrops.axis_ratio(r, raindrops.capillary_length(1.2, c)) == pytest.approx(1., abs=1e-5)


@pytest.mark.parametrize("profile", ("earth", "titan"))
def test_sums_over_a_spectrum(profile):
    c = constants_of(profile)
    air = {"earth": (1.0, 2.5e-5), "titan": (5., 2e-6)}[profile]
    drops = raindrops.drops_of_all_sizes(*air, c)
    light, heavy = (raindrops.rain_sums(flux, 8e6, drops) for flux in (1 / 3600, 10 / 3600))
    for flux, s in ((1 / 3600, light), (10 / 3600, heavy)):
        assert s.content * s.fall_speed == pytest.approx(flux, rel=1e-9)
        assert drops.speed.min() < s.fall_speed < drops.speed.max()
        # Without ventilation an exponential spectrum gives 2 pi N0 / slope^2, but for the drops cut off.
        assert s.unventilated == pytest.approx(2 * np.pi * 8e6 / s.slope**2, rel=.05)
        assert s.evaporation > s.unventilated
    assert heavy.fall_speed > light.fall_speed and heavy.swept > light.swept


def test_the_diffusivity_of_vapour_in_air():
    """2.1e-5 m2/s at 0 degC and 1000 hPa (Pruppacher and Klett 1997, section 13.1), within 10 %."""
    D = raindrops.diffusivity(1e5, 273.15, constants_of("earth"))
    assert D == pytest.approx(2.11e-5, rel=.1)


@pytest.mark.parametrize("profile", ("mars", "hot_jupiter", "trappist1e"))
def test_a_planet_without_the_properties_is_refused(profile):
    with pytest.raises(ConstantNotFoundError, match="viscosity"):
        constants_of(profile)
