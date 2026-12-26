"""The YSU closure (depth, diffusivities, nonlocal fluxes) against the Fortran
of ccpp-physics, and what climt adds to it: the limit on entrained vapour, the
two switches and JAX.

The closure is compared through the tendencies it gives, mixed the way the
Fortran does: potential temperature, YSU's own diffusivity above the layer, and
the Fortran's drag.
"""
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pytest

from climt._components.ysu_boundary_layer.closure import (
    Closure,
    SurfaceLayer,
    root,
    ysu_closure,
)
from climt._components.ysu_boundary_layer.params import YSUParams
from climt._core.fortran import load_extension, unavailable_error

FIXTURES = np.load(
    Path(__file__).resolve().parents[1] / "fortran" / "tests" / "fixtures" / "ysu.npz")
CONVECTIVE_CASES = ("unstable", "cloudy", "ocean", "multitracer")
STEP = 600.0  # s: the June Fortran was given 300 s, and solves over twice that


class Constants(NamedTuple):
    g: float
    rd: float
    cp: float
    rv: float
    latent_heat: float
    karman: float

    @property
    def eps_v(self):
        return self.rv / self.rd - 1.0


EARTH = Constants(g=9.80665, rd=287.05, cp=1004.6, rv=461.5, latent_heat=2.5e6, karman=0.4)


class Columns(NamedTuple):
    """What the Fortran is given, with level 0 at the ground and columns last."""

    u: np.ndarray
    v: np.ndarray
    T: np.ndarray
    q: np.ndarray
    cloud: np.ndarray           # liquid and ice
    p: np.ndarray
    p_int: np.ndarray
    exner: np.ndarray
    z: np.ndarray
    z_int: np.ndarray
    ps: np.ndarray
    stress: np.ndarray          # u*^2
    psim: np.ndarray
    psih: np.ndarray
    heat_flux: np.ndarray       # K m s^-1
    moisture_flux: np.ndarray   # m s^-1
    wind: np.ndarray
    richardson: np.ndarray
    constants: Constants

    @property
    def theta(self):
        return self.T / self.exner

    @property
    def theta_v(self):
        return self.theta * (1.0 + self.constants.eps_v * self.q)

    @property
    def mass(self):
        return -np.diff(self.p_int, axis=0) / self.constants.g

    @property
    def rho_interface(self):
        return -np.diff(self.p, axis=0) / (self.constants.g * np.diff(self.z, axis=0))

    @property
    def rho_lowest(self):
        """The Fortran's ``rhox``: surface pressure with the lowest layer's temperature."""
        return self.ps / (self.constants.rd * self.T[0] * (1.0 + self.constants.eps_v * self.q[0]))


# ---------------------------------------------------------------- the two schemes

def ysu_free_diffusivity(columns):
    """YSU's own K of heat and momentum in the free air (``ysuvdif.F90``, lines
    752-800), on all interior interfaces, with its Ri in cloud."""
    c = columns.constants
    dz = np.diff(columns.z, axis=0)

    def mean(x):
        return 0.5 * (x[1:] + x[:-1])

    shear2 = (np.diff(columns.u, axis=0) ** 2 + np.diff(columns.v, axis=0) ** 2) / dz ** 2 + 1e-9
    ri = c.g / mean(columns.theta_v) * np.diff(columns.theta_v, axis=0) / (shear2 * dz)
    T, q, condensate = mean(columns.T), mean(columns.q), columns.cloud
    alpha = c.latent_heat * q / c.rd / T
    chi = c.latent_heat ** 2 * q / c.cp / c.rv / T ** 2
    moist = (1 + alpha) * (ri - c.g ** 2 / shear2 / T / c.cp * (chi - alpha) / (1 + chi))
    ri = np.where((condensate[1:] > 1e-5) & (condensate[:-1] > 1e-5), moist, ri)

    height = c.karman * columns.z_int[1:-1]
    longest = np.minimum(dz, np.clip(0.1 * dz, 30.0, 300.0))
    neutral = (height * longest / (longest + height)) ** 2 * np.sqrt(shear2)
    unstable = np.clip(-ri, 0.0, 100.0)
    stable = np.maximum(ri, 0.0)
    K_heat = neutral * np.where(
        ri < 0, 1 + 8 * unstable / (1 + 1.286 * np.sqrt(unstable)), 1 / (1 + 5 * stable) ** 2)
    K_momentum = np.where(
        ri < 0, neutral * (1 + 8 * unstable / (1 + 1.746 * np.sqrt(unstable))),
        K_heat * np.minimum(1 + 2.1 * stable, 4.0))
    return np.minimum(K_heat + 0.01, 1000.0), np.minimum(K_momentum + 0.1, 1000.0)


def port_arguments(columns, dt=STEP):
    """The arguments of ``ysu_closure`` that make it the Fortran's scheme."""
    c = columns.constants
    surface = SurfaceLayer(
        ustar=np.sqrt(columns.stress), wind=columns.wind, richardson=columns.richardson,
        psim=columns.psim, psih=columns.psih, heat_flux=columns.heat_flux,
        moisture_flux=columns.moisture_flux, rho=columns.rho_lowest)
    return (columns.theta, columns.theta, columns.theta_v, columns.q, columns.u, columns.v,
            columns.z, columns.z_int, surface, *ysu_free_diffusivity(columns),
            columns.mass, columns.rho_interface, dt, c.g, c.eps_v, c.karman, YSUParams())


def port_tendencies(columns, closure, dt=STEP):
    """Tendencies of T, q, u and v that the closure gives the columns."""
    column_diffusion = pytest.importorskip("climt_fv.diffusion").column_diffusion
    rho = columns.rho_interface
    nothing = np.zeros_like(columns.ps)
    speed = np.hypot(columns.u[0], columns.v[0]) + 1e-9
    drag = columns.rho_lowest * columns.stress * speed / columns.wind ** 2

    def tendency(value, K, nonlocal_flux, at_ground, exchange):
        flux = np.concatenate([at_ground[None], rho * nonlocal_flux, nothing[None]])
        new, _ = column_diffusion(value, columns.mass, rho * K / np.diff(columns.z, axis=0),
                                  flux, dt, first=(exchange, 0.0))
        return (new - value) / dt

    return (
        columns.exner * tendency(columns.theta, closure.K_heat, closure.heat,
                                 columns.rho_lowest * columns.heat_flux, nothing),
        tendency(columns.q, closure.K_scalar, closure.vapour,
                 columns.rho_lowest * columns.moisture_flux, nothing),
        tendency(columns.u, closure.K_momentum, closure.momentum_u, nothing, drag),
        tendency(columns.v, closure.K_momentum, closure.momentum_v, nothing, drag))


def june_columns(case):
    def given(name):
        return np.ascontiguousarray(FIXTURES["%s/in/%s" % (case, name)].T)

    constants = Constants(*(float(given(name)[0]) for name in ("g", "rd", "cp", "rv", "xlv", "karman")))
    tracers = given("qx")
    return Columns(
        *(given(name) for name in ("ux", "vx", "tx")), tracers[0], tracers[1] + tracers[2],
        *(given(name) for name in ("p2d", "p2di", "pi2d")),
        given("phil") / constants.g, given("phii") / constants.g,
        *(given(name) for name in ("psfcpa", "stress", "psim", "psih", "heat", "evap", "wspd", "br")),
        constants)


def largest_relative_difference(found, expected):
    """Largest difference in each column relative to the column's largest value."""
    return abs(found - expected).max(axis=0) / np.maximum(abs(expected).max(axis=0), 1e-300)


# ------------------------------------------------------------ against the Fortran

@pytest.mark.parametrize("case", CONVECTIVE_CASES)
def test_port_is_the_fortran(case):
    columns = june_columns(case)
    closure = ysu_closure(*port_arguments(columns))

    def expected(name):
        return FIXTURES["%s/off/%s" % (case, name)].T

    assert closure.convective.all()
    np.testing.assert_allclose(closure.height, expected("hpbl"), rtol=1e-10)
    pairs = zip(port_tendencies(columns, closure),
                (expected("ten_t"), expected("ten_q")[0], expected("ten_u"), expected("ten_v")))
    for new, reference in pairs:
        assert abs(new - reference).max() < 1e-10 * abs(reference).max()


@pytest.mark.parametrize("case", CONVECTIVE_CASES)
def test_the_parts_are_the_fortrans(case):
    """The Fortran's internal fields, so that no two errors can cancel."""
    closure = ysu_closure(*port_arguments(june_columns(case)))

    def expected(name):
        return FIXTURES["%s/off/%s" % (case, name)].T

    np.testing.assert_allclose(closure.entrainment_rate, -expected("we"), rtol=1e-10)
    np.testing.assert_allclose(closure.K_heat, expected("xkzh")[:-1], rtol=1e-10)
    np.testing.assert_allclose(closure.K_momentum, expected("xkzm")[:-1], rtol=1e-10)
    # recorded before the Fortran copies K of heat into it above the layer
    inside = np.arange(1, closure.K_scalar.shape[0] + 1)[:, None] < expected("kpbl")
    np.testing.assert_allclose(closure.K_scalar[inside], expected("xkzq")[:-1][inside], rtol=1e-10)
    np.testing.assert_array_equal(closure.K_scalar[~inside], closure.K_heat[~inside])


def random_columns(rng, nlev, ncol):
    """Heated columns over the whole range of the scheme's branches.

    The model top is anywhere from 0.9 to 0.02 of the surface pressure, so layers
    are from metres to hundreds of metres thick. Below the inversion (30 m to 6 km,
    at times above the model top) the air is mixed but for a superadiabatic lowest
    part and noise; a stable, sheared, usually drier atmosphere lies above. The
    June columns have psim = psih < 0, which turns off the similarity functions,
    so psim and psih are positive here and differ.
    """
    c = EARTH
    ps = rng.uniform(0.7e5, 1.05e5, ncol)
    lid = np.exp(rng.uniform(np.log(0.02), np.log(0.9), ncol))
    sigma = 1.0 - (1.0 - lid) * np.linspace(0.0, 1.0, nlev + 1)[:, None] ** rng.uniform(1.0, 1.5, ncol)
    p_int = ps * sigma
    p = 0.5 * (p_int[1:] + p_int[:-1])
    theta_mixed = rng.uniform(265.0, 315.0, ncol)
    scale_height = c.rd * theta_mixed / c.g
    z, z_int = scale_height * np.log(ps / p), scale_height * np.log(ps / p_int)

    top = np.exp(rng.uniform(np.log(30.0), np.log(6000.0), ncol))
    above = z > top
    theta = theta_mixed + 1.5 * rng.uniform(0, 1, ncol) * np.exp(-z / 100.0)
    theta = theta + rng.normal(0.0, 0.003, z.shape)
    theta = theta + above * (rng.uniform(0, 8, ncol) + rng.uniform(1e-3, 8e-3, ncol) * (z - top))
    q_mixed = np.exp(rng.uniform(np.log(1e-5), np.log(0.02), ncol))
    q = q_mixed * np.where(above, rng.uniform(0.0, 1.2, ncol) * np.exp(-(z - top) / 3000.0),
                           rng.uniform(0.9, 1.0, z.shape))
    speed = np.exp(rng.uniform(np.log(0.3), np.log(30.0), ncol))
    turning, veer = rng.uniform(0, 2 * np.pi, ncol), rng.uniform(-1, 1, ncol)
    direction = turning + veer * above
    speeds = speed * (z / z[0]) ** rng.uniform(0, 0.2, ncol) + rng.uniform(0, 5, ncol) * above
    drag = np.exp(rng.uniform(np.log(5e-4), np.log(1e-2), ncol))
    wind = np.sqrt(speeds[0] ** 2 + rng.choice([0.0, 1.0], ncol))
    heat_flux = 10 ** rng.uniform(-3.0, 0.0, ncol)
    moisture_flux = 10 ** rng.uniform(-7.0, -3.3, ncol)
    # a tenth of the columns lose sensible heat while evaporation keeps them buoyant, another take dew
    sign = rng.uniform(0, 1, ncol)
    buoyancy = moisture_flux * c.eps_v * theta[0]
    heat_flux = np.where(sign < 0.1, -0.8 * buoyancy, heat_flux)
    moisture_flux = np.where(sign > 0.9, -0.5 * heat_flux / (c.eps_v * theta[0]), moisture_flux)
    exner = (p / 1e5) ** (c.rd / c.cp)
    return Columns(
        u=speeds * np.cos(direction), v=speeds * np.sin(direction), T=theta * exner, q=q,
        cloud=np.zeros_like(q), p=p, p_int=p_int, exner=exner, z=z, z_int=z_int, ps=ps,
        stress=drag * wind ** 2, psim=c.karman / np.sqrt(drag),
        psih=c.karman / np.sqrt(drag) * rng.uniform(0.5, 1.5, ncol),
        heat_flux=heat_flux, moisture_flux=moisture_flux, wind=wind,
        richardson=-10 ** rng.uniform(-4.0, 2.0, ncol), constants=c)


def fortran_columns(columns, dt=STEP):
    """The compiled scheme, without its cloud-top term, on the same columns."""
    ysu = load_extension("_ysu")
    if ysu is None:
        raise unavailable_error("the YSU reference")
    c = columns.constants
    nothing = np.zeros_like(columns.q)
    result = ysu.run_ysu(
        columns.u, columns.v, columns.T, np.stack([columns.q, columns.cloud, nothing]),
        columns.p, columns.p_int, columns.exner, c.g * columns.z, c.g * columns.z_int, nothing, nothing,
        columns.ps, columns.stress, np.zeros_like(columns.ps), columns.psim, columns.psih,
        columns.heat_flux, columns.moisture_flux, columns.wind, columns.richardson,
        g=c.g, rd=c.rd, cp=c.cp, rv=c.rv, latent_heat=c.latent_heat, karman=c.karman, dt=0.5 * dt,
        cloud_top_mixing=False)
    return result.height, (result.dT, result.dtracers[0], result.du, result.dv)


@pytest.mark.parametrize("nlev", (20, 30, 45, 60))
def test_random_convective_columns_are_the_fortrans(nlev):
    columns = random_columns(np.random.default_rng(nlev), nlev, 300)
    arguments = port_arguments(columns)
    closure = ysu_closure(*arguments)
    unlimited = ysu_closure(*arguments[:13], 1e-6, *arguments[14:])  # too short a step for the limit to act
    same = closure.entrainment_rate == unlimited.entrainment_rate
    height, tendencies = fortran_columns(columns)
    # Most columns are convective and few are limited, so that this tests something.
    assert (closure.convective & same).sum() > 200
    assert (closure.convective & (closure.height == columns.z[-1])).any()

    convective = closure.convective
    np.testing.assert_allclose(closure.height[convective], height[convective], rtol=1e-9)
    before = (columns.T, columns.q, columns.u, columns.v)
    for value, new, reference in zip(before, port_tendencies(columns, closure), tendencies):
        found, expected = value + STEP * new, value + STEP * reference
        assert largest_relative_difference(found, expected)[same].max() < 1e-9
        assert largest_relative_difference(new, reference)[same].max() < 1e-7


@pytest.mark.parametrize("gradient", (9.8 / 1004.6, -0.02))
def test_only_the_jump_of_what_is_mixed_as_heat_depends_on_it(gradient):
    """The component mixes dry static energy, not theta. Depth, K and the other
    fluxes must not notice, and the heat flux must take the jump of what is mixed.
    With the negative gradient the floor of the jump acts."""
    columns = random_columns(np.random.default_rng(7), 40, 300)
    arguments = port_arguments(columns)
    of_theta = ysu_closure(*arguments)
    heat = columns.theta + gradient * columns.z
    of_heat = ysu_closure(heat, *arguments[1:])
    for name in Closure._fields:
        if name != "heat":
            np.testing.assert_array_equal(getattr(of_heat, name), getattr(of_theta, name), err_msg=name)

    convective, height = of_theta.convective, of_theta.height
    top = np.where(convective, (columns.z >= height).argmax(axis=0), 1)
    column = np.arange(height.size)

    def jump(field):
        return np.maximum(field[top, column] - field[top - 1, column], 0.01)

    z_lowest, interface = columns.z[0], np.arange(columns.z.shape[0] - 1)[:, None]
    depth = np.where(convective, height - z_lowest, 1.0)
    shape = np.clip((columns.z_int[1:-1] - z_lowest) / depth, 0.0, 1.0) ** 3 * (convective & (interface < top))
    change = -of_theta.entrainment_rate * (jump(heat) - jump(columns.theta)) * shape
    assert (abs(change).max(axis=0) > 1e-4).sum() > 100
    # the closure keeps 1 - z/h at 1e-8 or more
    np.testing.assert_allclose(of_heat.heat - of_theta.heat, change, rtol=0, atol=1e-7 * abs(change).max())


def test_the_cap_on_K_is_the_parameter():
    columns = random_columns(np.random.default_rng(7), 40, 300)
    arguments = list(port_arguments(columns))
    free = 1e4
    arguments[9] = arguments[10] = np.full_like(arguments[9], free)
    closure = ysu_closure(*arguments[:17], YSUParams(max_diffusivity=5.0))
    above = columns.z_int[1:-1] > closure.height
    for K in (closure.K_heat, closure.K_scalar, closure.K_momentum):
        capped = K != free          # the layer and its entrainment zone
        assert K[capped].max() == 5.0
        assert (K[capped & above] == 5.0).any() and (K[capped & ~above] == 5.0).any()


# ------------------------------------------------------- outside the convective layer

def test_stable_case_is_free_mixing_alone():
    columns = june_columns("stable")
    arguments = port_arguments(columns)
    K_free_heat, K_free_momentum = ysu_free_diffusivity(columns)
    closure = ysu_closure(*arguments)
    assert not closure.convective.any()
    np.testing.assert_array_equal(closure.K_heat, K_free_heat)
    np.testing.assert_array_equal(closure.K_scalar, K_free_heat)
    np.testing.assert_array_equal(closure.K_momentum, K_free_momentum)
    for name in ("entrainment_rate", "heat", "vapour", "momentum_u", "momentum_v"):
        assert (getattr(closure, name) == 0).all(), name
    np.testing.assert_allclose(closure.height, FIXTURES["stable/off/hpbl"], rtol=1e-10)


def test_free_diffusivity_has_no_floor_or_cap_outside_the_layer():
    """The Louis K can be under YSU's floor of 0.01 m^2 s^-1, and must stay so."""
    columns = june_columns("ocean")
    arguments = list(port_arguments(columns))
    arguments[9] = np.full_like(arguments[9], 1e-4)
    arguments[10] = np.full_like(arguments[10], 5e3)
    closure = ysu_closure(*arguments)
    far_above = columns.z_int[1:-1] > 2.0 * closure.height
    assert (closure.K_heat[far_above] == 1e-4).all()
    assert (closure.K_scalar[far_above] == 1e-4).all()
    assert (closure.K_momentum[far_above] == 5e3).all()


@pytest.mark.parametrize("critical, height", ((None, 500.0), (0.15, 250.0)))
def test_height_without_convection_is_where_ri_passes_its_critical_value(critical, height):
    """A layer whose Ri grows linearly with height, 0.05 at the ground."""
    z_int = np.linspace(0.0, 2000.0, 41)[:, None]
    z = 0.5 * (z_int[1:] + z_int[:-1])
    ones = np.ones_like(z)
    g, wind = 9.8, 5.0
    theta_v = 300.0 + 300.0 * wind ** 2 / (g * z) * np.maximum(0.05 + 4e-4 * z, 0.0)
    theta_v[0] = 300.0
    surface = SurfaceLayer(*(np.array([value]) for value in (0.2, wind, 0.05, 15.0, 15.0, -0.01, 0.0, 1.2)))
    closure = ysu_closure(
        theta_v, theta_v, theta_v, 0 * z, wind * ones, 0 * z, z, z_int, surface, 0.5 * ones[1:], 0.5 * ones[1:],
        60 * ones, 1.2 * ones[1:], STEP, g, 0.608, 0.4,
        YSUParams() if critical is None else YSUParams(stable_critical_richardson=critical))
    np.testing.assert_allclose(closure.height, height, rtol=1e-10)
    assert not closure.convective.any()


def test_a_stable_surface_layer_does_not_convect():
    """Heat may still go up where the surface layer's Ri is positive: a flux and
    a surface temperature that disagree. Free mixing alone, as in the Fortran's
    ``sfcflg``."""
    arguments = list(port_arguments(june_columns("unstable")))
    surface = arguments[8]
    arguments[2] = np.where(np.arange(30)[:, None] < 4, 300.0, arguments[2])    # neutral up to a top at layer 4
    for richardson, convective in ((0.0, True), (1e-6, False)):
        arguments[8] = surface._replace(richardson=np.full(4, richardson))
        closure = ysu_closure(*arguments)
        assert (closure.convective == convective).all()
    np.testing.assert_array_equal(closure.K_heat, arguments[9])


def test_heavy_vapour_makes_evaporation_stabilising():
    """Water vapour in hydrogen: evaporation alone cannot start convection."""
    columns = june_columns("unstable")
    arguments = list(port_arguments(columns))
    arguments[8] = arguments[8]._replace(heat_flux=np.zeros(4), moisture_flux=np.full(4, 1e-4))
    assert ysu_closure(*arguments).convective.all()
    eps_v = 461.5 / 4124.0 - 1.0
    arguments[2] = columns.theta * (1.0 + eps_v * columns.q)
    arguments[15] = eps_v
    closure = ysu_closure(*arguments)
    assert not closure.convective.any()
    assert (closure.vapour == 0).all()


# ------------------------------------------------------------------ the vapour limit

def dry_air_over_a_moist_layer(nlev, rng, ncol=20000):
    """Random mixed layers under strong or weak inversions with drier air above:
    ``(arguments of ysu_closure with dt left out, conductance per K, evaporation)``."""
    g, eps_v, cp, latent_heat = 9.12, 0.608, 1004.6, 2.5e6
    sigma = np.linspace(1.0, 0.02, nlev + 1) ** 1.4
    p_int = 1e5 * (sigma / sigma[0])[:, None] * np.ones(ncol)
    p = 0.5 * (p_int[1:] + p_int[:-1])
    top, theta_mixed = rng.uniform(300, 2500, ncol), rng.uniform(270, 310, ncol)
    scale_height = 8000 * theta_mixed / 280
    z, z_int = scale_height * np.log(1e5 / p), scale_height * np.log(1e5 / p_int)
    above = z > top
    theta = theta_mixed + np.where(
        above, rng.uniform(0.2, 8, ncol) + rng.uniform(1e-3, 6e-3, ncol) * (z - top), 0.0)
    q_mixed = 1e-3 * np.exp(rng.uniform(np.log(0.5), np.log(20), ncol))
    q = np.where(above, q_mixed * rng.uniform(0, 0.3, ncol), q_mixed)
    wind = rng.uniform(1, 25, ncol)
    u = np.ones_like(z) * wind
    rho = 1e5 / (287.05 * theta_mixed)
    drag = rng.uniform(1e-3, 4e-3, ncol)
    psi = 0.4 / np.sqrt(drag)
    heat_flux = 10 ** rng.uniform(0, 2.8, ncol) / (rho * cp)
    evaporation = 10 ** rng.uniform(0, 2.6, ncol) / latent_heat
    richardson = -g * z[0] * heat_flux / (drag * wind) / (theta_mixed * wind ** 2)
    surface = SurfaceLayer(np.sqrt(drag) * wind, wind, richardson, psi, psi, heat_flux, evaporation / rho, rho)
    heat = theta * (p / 1e5) ** (287.05 / cp) + g * z / cp
    dz = np.diff(z, axis=0)
    mass, rho_interface = -np.diff(p_int, axis=0) / g, -np.diff(p, axis=0) / (g * dz)

    def closure(dt, xp=np):
        arrays = (heat, theta, theta * (1 + eps_v * q), q, u, 0 * u, z, z_int,
                  surface, np.full_like(dz, 0.01), np.full_like(dz, 0.1), mass, rho_interface)
        arrays = [SurfaceLayer(*map(xp.asarray, a)) if isinstance(a, SurfaceLayer) else xp.asarray(a)
                  for a in arrays]
        return ysu_closure(*arrays, dt, g, eps_v, 0.4, YSUParams(), xp=xp)

    return closure, q, mass, rho_interface, dz, evaporation


@pytest.mark.parametrize("nlev", (25, 50))
def test_no_layer_gives_away_more_vapour_than_it_holds(nlev):
    column_diffusion = pytest.importorskip("climt_fv.diffusion").column_diffusion
    closure_at, q, mass, rho_interface, dz, evaporation = dry_air_over_a_moist_layer(
        nlev, np.random.default_rng(0))
    unlimited = closure_at(1e-6)

    def smallest_humidity(closure, dt):
        flux = np.concatenate([evaporation[None], rho_interface * closure.vapour, 0 * evaporation[None]])
        return column_diffusion(q, mass, rho_interface * closure.K_scalar / dz, flux, dt)[0].min()

    for dt in (300.0, 900.0, 1800.0, 3600.0):
        closure = closure_at(dt)
        assert smallest_humidity(closure, dt) >= -1e-15
        assert (closure.entrainment_rate <= unlimited.entrainment_rate).all()
    # The columns do need it at the longest step, and most are left alone.
    assert smallest_humidity(unlimited, 3600.0) < -1e-4
    assert 0 < (closure.entrainment_rate < unlimited.entrainment_rate).mean() < 0.3


def test_the_limit_takes_a_layer_to_zero_and_no_further():
    """The flux alone, before any mixing refills the layer."""
    closure_at, q, mass, rho_interface, *_ = dry_air_over_a_moist_layer(50, np.random.default_rng(0))
    dt = 3600.0
    limited, unlimited = closure_at(dt), closure_at(1e-6)
    flux = rho_interface * limited.vapour
    nothing = np.zeros_like(flux[:1])
    left = (q - dt * np.diff(np.concatenate([nothing, flux, nothing]), axis=0) / mass).min(axis=0)
    assert left.min() >= -1e-15
    acts = limited.entrainment_rate < unlimited.entrainment_rate
    assert acts.any() and abs(left[acts]).max() < 1e-15


def test_a_layer_that_is_already_below_zero_stops_entrainment():
    """Transport can leave a small negative humidity. The rate must not turn negative with it."""
    arguments = list(port_arguments(june_columns("unstable")))
    assert (ysu_closure(*arguments).entrainment_rate > 0).all()
    arguments[3] = arguments[3].copy()
    arguments[3][1] = -1e-9
    np.testing.assert_array_equal(ysu_closure(*arguments).entrainment_rate, 0.0)


def test_the_limited_rate_serves_heat_vapour_and_momentum():
    closure_at, *_ = dry_air_over_a_moist_layer(50, np.random.default_rng(0), ncol=5000)
    limited, unlimited = closure_at(3600.0), closure_at(1e-6)
    acts = limited.entrainment_rate < unlimited.entrainment_rate
    assert acts.any()
    ratio = (limited.entrainment_rate / np.where(acts, unlimited.entrainment_rate, 1.0))[acts]
    np.testing.assert_allclose(limited.vapour[:, acts], ratio * unlimited.vapour[:, acts], rtol=1e-12)
    change = unlimited.heat[:, acts] - limited.heat[:, acts]      # the counter-gradient part cancels
    assert (change <= 1e-12).all() and (change.min(axis=0) < 0).all()


@pytest.mark.parametrize("case", CONVECTIVE_CASES)
def test_the_limit_does_not_act_in_the_june_cases(case):
    columns = june_columns(case)
    np.testing.assert_array_equal(
        ysu_closure(*port_arguments(columns, dt=600.0)).entrainment_rate,
        ysu_closure(*port_arguments(columns, dt=1.0)).entrainment_rate)


# ------------------------------------------------------------------------ switches

def test_switches_remove_only_their_term():
    arguments = port_arguments(june_columns("unstable"))
    both = ysu_closure(*arguments)
    entrainment_only = ysu_closure(*arguments, counter_gradient=False)
    counter_gradient_only = ysu_closure(*arguments, entrainment=False)
    neither = ysu_closure(*arguments, counter_gradient=False, entrainment=False)

    for name in ("heat", "momentum_u", "momentum_v"):
        parts = [getattr(closure, name) for closure in (entrainment_only, counter_gradient_only)]
        np.testing.assert_allclose(sum(parts), getattr(both, name), rtol=1e-12, atol=1e-16, err_msg=name)
        assert (getattr(neither, name) == 0).all()
    # The two parts of the heat flux have opposite signs: up against the gradient, down through the top.
    assert (entrainment_only.heat <= 0).all() and (entrainment_only.heat < 0).any()
    assert (counter_gradient_only.heat >= 0).all() and (counter_gradient_only.heat > 0).any()
    np.testing.assert_array_equal(entrainment_only.vapour, both.vapour)
    assert (counter_gradient_only.vapour == 0).all()

    # Without its counter-gradient term everything else stays bit for bit.
    for name in ("height", "convective", "entrainment_rate", "K_heat", "K_scalar", "K_momentum"):
        np.testing.assert_array_equal(getattr(entrainment_only, name), getattr(both, name), err_msg=name)
    # Without entrainment K changes only above the layer, where it is the free air's.
    np.testing.assert_array_equal(counter_gradient_only.height, both.height)
    assert (counter_gradient_only.entrainment_rate == 0).all()
    columns = june_columns("unstable")
    free = ysu_free_diffusivity(columns)[0]
    inside = both.vapour != 0
    np.testing.assert_array_equal(
        counter_gradient_only.K_heat, np.where(inside, both.K_heat, free))


# ----------------------------------------------------------------------------- JAX

def assert_same_closure(found, expected, rtol=1e-12):
    for name, a, b in zip(Closure._fields, found, expected):
        a = np.asarray(a)
        if b.dtype == bool:
            np.testing.assert_array_equal(a, b, err_msg=name)
        else:
            assert abs(a - b).max() <= rtol * abs(b).max(), name


@pytest.fixture
def jax():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return jax


@pytest.mark.jax
@pytest.mark.parametrize("case", CONVECTIVE_CASES + ("stable",))
def test_jax_is_numpy_in_the_june_cases(case, jax):
    arguments = port_arguments(june_columns(case))
    arrays, constants = arguments[:13], arguments[13:]
    jitted = jax.jit(lambda *arrays: ysu_closure(*arrays, *constants, xp=jax.numpy))
    assert_same_closure(jitted(*arrays), ysu_closure(*arguments))


@pytest.mark.jax
def test_jax_is_numpy_in_random_columns(jax):
    arguments = port_arguments(random_columns(np.random.default_rng(1), 40, 300), dt=1800.0)
    arrays, constants = arguments[:13], arguments[13:]
    jitted = jax.jit(lambda *arrays: ysu_closure(*arrays, *constants, xp=jax.numpy))
    assert_same_closure(jitted(*arrays), ysu_closure(*arguments))


@pytest.mark.jax
def test_root_has_a_finite_derivative_everywhere(jax):
    x = np.array([-1.0, 0.0, 8.0])
    slope = jax.vmap(jax.grad(lambda x: root(x, 1.0 / 3.0, jax.numpy)))(x)
    np.testing.assert_allclose(slope, [0.0, 0.0, 1.0 / 12.0], rtol=1e-12)
    np.testing.assert_allclose(root(x, 1.0 / 3.0, np), [0.0, 0.0, 2.0], rtol=1e-12)
