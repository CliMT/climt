"""climt's cloud physics as climt-fv's box with cloud wants it (``climt_fv.benard``).

climt says how much condenses and how fast rain forms, evaporates and falls. climt-fv
owns the air: temperature, transport, weight and budgets. climt-fv is imported only when
``box_cloud`` is called.
"""
from typing import Any, NamedTuple

from sympl import get_constant

from .atmospheric_properties import reference_air
from .cloud_physics import (
    RainParams, condensation_constants, condensing_mass, kirchhoff_constants, rain_constants, rain_rates)


class BoxCloud(NamedTuple):
    """What the box needs of climt, under the names of
    ``climt_fv.benard.cases.compressible_box``::

        cases.compressible_box("cloudy", **box_cloud()._asdict(), ...)
    """
    planet: Any         # climt_fv.dycore.Planet
    e_ref: float        # saturation pressure at planet.t_ref, Pa
    cloud: Any          # climt_fv.benard.physics.Cloud
    cloud_params: Any   # RainConstants, or () without rain


def _constants(params):
    """``CondensationConstants`` from the box's own parameters. No copy of climt's, which
    would stay behind when the box's are changed. (The fits of the rain do: see ``box_cloud``.)"""
    p = params.planet
    return kirchhoff_constants(p.r_dry, p.cp_dry, p.r_vap, p.cp_vap, p.cp_cond, p.latent_ref, p.t_ref, params.e_ref)


def _condense(mass, vapour, cloud, rain, T, p, depth, hydrostatic, params):
    return condensing_mass(mass, vapour, cloud, rain, T, p, depth, hydrostatic, _constants(params))


def _rates(vapour, cloud, rain, T, p, density, params):
    own = params.cloud._replace(drops=params.cloud.drops._replace(r_vap=params.planet.r_vap))
    return rain_rates(vapour, cloud, rain, T, p, density, _constants(params), own)


def _no_rain(vapour, cloud, rain, T, p, density, params):
    return 0. * cloud, 0. * rain, 0. * rain


def box_cloud(rain_params=RainParams(), rain=True) -> BoxCloud:
    """The active planet and condensible for climt-fv's box with cloud.

    Args:
        rain_params: ``RainParams``: how readily cloud turns into rain, and the number
            of drops.
        rain: False leaves all cloud in the air.

    The rain is fitted here, once, to this planet's gravity and air. Change those in the
    box's parameters, or differentiate by them, and the fall speed does not follow: call
    ``box_cloud`` again. The thermodynamics, saturation included, do follow.

    Raises ``ConstantNotFoundError`` if the planet's profile does not state its pressure
    and temperature at the ground, or, with rain, lacks a property of its air (viscosity,
    conductivity, diffusion volume).
    """
    try:
        from climt_fv.benard.physics import Cloud
        from climt_fv.dycore import Planet
    except ImportError as err:
        raise ImportError("box_cloud needs climt-fv with its cloudy box: "
                          "pip install git+https://github.com/CliMT/climt-fv") from err
    c = condensation_constants()
    planet = Planet(
        radius=float(get_constant("planetary_radius", "m")),
        omega=float(get_constant("planetary_rotation_rate", "s^-1")),
        g0=float(get_constant("gravitational_acceleration", "m s^-2")),
        r_dry=c.r_dry, cp_dry=c.cp_dry, r_vap=c.r_vap, cp_vap=c.cp_vap, cp_cond=c.cp_cond,
        latent_ref=c.latent_heat, t_ref=c.t_ref,
        p_ref=reference_air()[0])
    return BoxCloud(planet, c.saturation.sat_p_ref, Cloud(_condense, _rates if rain else _no_rain),
                    rain_constants(rain_params) if rain else ())
