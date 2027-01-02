"""A column that is lifted for 12 h and left alone for 12 h, with TiedtkeForbesClouds and with SundqvistCondensation: the tables of
docs/user-guide/tiedtke_forbes_clouds.qmd. Takes about 20 s.

    python scripts/experiments/tiedtke_forbes/lifted_column.py

50 layers, 75 % humidity at the start, lifting of up to 0.15 Pa/s between 200 and 900 hPa, cooling of 1.5 K a day below
200 hPa. The vertical motion and the cooling act in steps of 30 s, whatever the step of the cloud scheme.
"""
from datetime import datetime, timedelta

import numpy as np

import climt
from climt import TiedtkeForbesClouds
from climt._components.tiedtke_forbes import component as tiedtke_forbes
from climt._components.tiedtke_forbes.params import TiedtkeForbesConstants, tiedtke_forbes_constants, huang_curves

HOUR = 3600.
LIFTING = 12 * HOUR
CLOUD = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")
FALLING = ("mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air")
LAYERS = (1.1e5, 9e4, 7.5e4, 6e4, 4.5e4, 3e4, 0.)                                       # Pa


def lift(component, seconds, surface=288., hours=24., omega=True, heating=True, layers=50):
    """Runs the column with steps of ``seconds``. ``omega`` and ``heating``: whether the scheme is told about them. ``taken``
    is the vapour, kg/m2, that the scheme took from the air between the pressures of LAYERS, ``left`` the water in cloud and
    precipitation that is still in the air at the end."""
    c = tiedtke_forbes_constants()
    p_int = np.linspace(1e5, 50., layers + 1)[:, None]
    p, dp = .5 * (p_int[1:] + p_int[:-1]), p_int[:-1] - p_int[1:]
    T = np.maximum(surface * (p / 1e5)**.19, 210.)
    e_liquid, e_ice = huang_curves(T, np)[:2]
    share = np.clip((T - c.melting + 23) / 23, 0, 1)**2
    ratio = (share * e_liquid + (1 - share) * e_ice) * c.r_dry / c.r_vap / p
    q = .75 * ratio / (1 - (c.r_vap / c.r_dry - 1) * ratio)
    cooling = np.where(p > 2e4, -1.5 / 86400, 0.)
    state = {name: np.zeros_like(p) for name in component.input_properties}
    state.update({"air_pressure": p, "air_pressure_on_interface_levels": p_int, "area_type": np.array([b"sea"]),
                  "air_temperature_tendency_from_longwave": cooling * heating})
    ground = snow = 0.
    taken = np.zeros_like(p)
    paths = []
    for n in range(round(hours * HOUR / seconds)):
        lifting = n * seconds < LIFTING
        w = -.15 * np.sin(np.pi * np.clip((p - 2e4) / 7e4, 0, 1)) * lifting
        T, q = _force(T, q, w, cooling, p, seconds, c)
        state.update({"air_temperature": T, "specific_humidity": q, "lagrangian_tendency_of_air_pressure": w * omega,
                      "time": datetime(2000, 1, 1) + timedelta(seconds=n * seconds)})
        taken += q * dp / c.gravity
        diagnostics, new = component.array_call(_as_jax(component, state), timedelta(seconds=seconds))
        state.update({name: np.asarray(value) for name, value in new.items()})
        T, q = state["air_temperature"], state["specific_humidity"]
        taken -= q * dp / c.gravity
        ground += float(diagnostics["precipitation_amount"][0])
        snow += float(diagnostics["snowfall_amount"][0])
        if lifting:
            paths.append([1e3 * float((state[name] * dp).sum()) / c.gravity for name in CLOUD])
    paths = np.array(paths)
    cloudy = paths.sum(1) > 1.
    left = sum(float((state[name] * dp).sum()) / c.gravity for name in CLOUD + FALLING if name in state)
    return dict(taken=[taken[(p < low) & (p >= high)].sum() for low, high in zip(LAYERS, LAYERS[1:])], left=left,
                ground=ground, snow=snow, liquid=paths[:, 0].mean(), ice=paths[:, 1].mean(),
                first=(np.argmax(cloudy) + 1) * seconds / HOUR if cloudy.any() else np.inf)


def _force(T, q, w, cooling, p, seconds, c):
    """Lifting, upstream, and cooling."""
    parts = max(1, round(seconds / 30))
    h = seconds / parts
    below = np.concatenate([p[:1] + 1, p[:-1]])
    slope = lambda v: (np.concatenate([v[:1], v[:-1]]) - v) / (below - p)                        # noqa: E731
    for _ in range(parts):
        T, q = T + h * (c.r_dry / c.cp_dry * T / p * w - w * slope(T) + cooling), q - h * w * slope(q)
    return T, q


def _as_jax(component, state):
    if not isinstance(component, TiedtkeForbesClouds):
        return {name: state[name] for name in (*component.input_properties, "time")}     # it remembers its last call by time
    import jax
    return {name: value if name in ("area_type", "time") else jax.numpy.asarray(value) for name, value in state.items()}


def ecmwf_curves(T, xp):
    """ECMWF's saturation curves, Tetens' form, as ``TiedtkeForbesConstants.curves``: e over liquid and over ice, Pa, and
    d ln e / dT, 1/K."""
    return (611.21 * xp.exp(17.502 * (T - 273.16) / (T - 32.19)), 611.21 * xp.exp(22.587 * (T - 273.16) / (T + .7)),
            17.502 * (273.16 - 32.19) / (T - 32.19)**2, 22.587 * (273.16 + .7) / (T + .7)**2)


#: The constants of ECMWF's input.h5. tests/test_tiedtke_forbes_kernel.py compares them with those and runs the scheme with them.
ECMWF = TiedtkeForbesConstants(gravity=9.80665, r_dry=287.0596736665907, r_vap=461.5249933083879, cp_dry=1004.7088578330674,
                               latent_vapour=2.5008e6, latent_fusion=3.337e5, melting=273.16, curves=ecmwf_curves)


def with_ecmwfs_constants():
    component = TiedtkeForbesClouds()
    component._constants = ECMWF
    return component


def without_evaporation(surface=288.):
    """The column at 600 s with the two factors, which are not keywords of the component, set to 0."""
    usual = tiedtke_forbes._ECMWF
    tiedtke_forbes._ECMWF = usual._replace(rain_evaporation_factor=0., snow_evaporation_factor=0.)
    try:
        return lift(TiedtkeForbesClouds(), 600, surface=surface)
    finally:
        tiedtke_forbes._ECMWF = usual


def main():
    import jax
    jax.config.update("jax_enable_x64", True)
    scheme, low, other = TiedtkeForbesClouds(), TiedtkeForbesClouds(least_condensate=1e-13), climt.SundqvistCondensation()
    show = lambda label, r: print(f"| {label} | {r['ground']:.2f} | {r['snow']:.2f} | {r['liquid']:.0f} | {r['ice']:.0f} |")  # noqa

    print("24 h; liquid and ice are means over the 12 h of lifting\n")
    print("| | Ground, kg/m2 | of it snow | Liquid, g/m2 | Ice, g/m2 |\n|---|---|---|---|---|")
    warm = {}
    for seconds in (60, 600, 1800, 3600):
        warm[seconds] = lift(scheme, seconds)
        show(f"step {seconds} s", warm[seconds])
    show("600 s, ECMWF's constants and curves", lift(with_ecmwfs_constants(), 600))
    show("600 s, vertical motion not passed in", lift(scheme, 600, omega=False))
    show("600 s, neither vertical motion nor heating", lift(scheme, 600, omega=False, heating=False))
    sundqvist = lift(other, 600)
    show("600 s, SundqvistCondensation", sundqvist)
    cold, cold_sundqvist = lift(scheme, 600, surface=262.), lift(other, 600, surface=262.)
    show("600 s, surface at 262 K", cold)
    show("600 s, surface at 262 K, SundqvistCondensation", cold_sundqvist)

    print("\nWhy the two differ, 600 s. Taken: vapour that the scheme took from the air between two pressures, kg/m2. "
          "Left: cloud and precipitation in the air after 24 h\n")
    print("| | Ground, kg/m2 | of it snow | First cloud, h | Taken at 300-450 hPa | 450-600 | 600-750 | 750-900 | below "
          "| Left |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    variants = (("Sundqvist", {}), ("Sundqvist, precipitation does not evaporate", dict(use_rain_evaporation=False)),
                ("Sundqvist, equilibrium closure", dict(closure="equilibrium")),
                ("Sundqvist, both", dict(closure="equilibrium", use_rain_evaporation=False)))
    for surface, usual in ((288., warm[600]), (262., cold)):
        runs = [("TiedtkeForbesClouds", usual), ("TiedtkeForbesClouds, rain and snow do not evaporate", without_evaporation(surface))]
        runs += [(label, lift(climt.SundqvistCondensation(**options), 600, surface=surface)) for label, options in variants]
        for label, r in runs:
            amounts = " | ".join(f"{x + 0.:.2f}" for x in (*r["taken"][4:0:-1], r["taken"][0], r["left"]))
            print(f"| {surface:.0f} K, {label} | {r['ground']:.2f} | {r['snow']:.2f} | {r['first']:.1f} | {amounts} |")

    print("\n| Step | First cloud above 1 g/m2, h | Liquid, g/m2 | First cloud, limit 1e-13 | Liquid, limit 1e-13 |")
    print("|---|---|---|---|---|")
    lifted = {}
    for seconds in (60, 150, 300, 600, 1800, 3600):
        usual, lifted[seconds] = lift(scheme, seconds, hours=12), lift(low, seconds, hours=12)
        print(f"| {seconds} s | {usual['first']:.1f} | {usual['liquid']:.0f} | {lifted[seconds]['first']:.1f} | "
              f"{lifted[seconds]['liquid']:.0f} |")


if __name__ == "__main__":
    main()
