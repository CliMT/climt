"""Dry TRAPPIST-1e column: what the air's implicit response R does to a surface-owned flux.

The configuration is the dry single column of THAI Ben1 (Fauchez et al. 2020, GMD 13, 707): 1 bar of
N2 with 400 ppm CO2 and no water over dry land, one cell of a 1 x 1 grid, SOCRATES clear-sky
radiation (THAI 17/42-band TRAPPIST-1e files), dry convective adjustment, the near-surface wind
held at ``--wind`` m/s. The surface is ``SecondBEST`` over dry soil (beta = 0, no latent flux),
stepped by ``CoupledSurface`` (``surface_humidity="evaporation_efficiency"``). Each step is
radiation (Adams-Bashforth), boundary layer, dry convective adjustment, surface. The modes:

    surface_R   The surface owns the flux and is implicit in the air's response:
                ``SimpleBoundaryLayer(surface_fluxes="external", report_air_response=True)`` with
                ``SecondBEST(implicit_surface_flux=True, air_response=True)``, ``fluxes="model"``.
    surface_R0  The same with R = 0 (``air_response=False``, the boundary layer does not report
                R): the skin is implicit in itself and the air is held fixed. The pair
                ``surface_R`` - ``surface_R0`` isolates the air's response.
    air_bulk    A different flux owner, for reference only: ``SimpleBoundaryLayer(
                surface_fluxes="bulk")`` computes and applies the flux; the surface steps with its
                own explicit flux (``SecondBEST(implicit_surface_flux=False)``, ``fluxes="model"``).
                The air's and the surface's fluxes are two numbers, so energy does not close at
                the interface; the recorded sensible flux is the one the air applied. They differ
                in the formula and in the heights they use, so the difference to the other modes
                is a change of the whole flux path, not of the coupling alone.

All use ``FriersonDrag`` for the drag coefficient and ``--diffuse dry_static_energy`` by default.
Run (``climt-dev`` has the SOCRATES extension):

    for m in surface_R surface_R0 air_bulk; do
      conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
          --mode $m --days 1000 --out debug_data &
    done; wait
    conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
        --compare --out debug_data
    conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
        --thin-skin

Each run writes ``implicit_coupling_trappist_<mode>.npz`` (daily means of the skin temperature, the
sensible flux and the top-of-atmosphere net flux); ``--compare`` reads them, prints the last-50-day
means, the TOA net flux, and the differences, and writes ``implicit_coupling_trappist_column.png``.
``--thin-skin`` prints the skin range of a 1 cm ice column in 20 m/s wind (Delta t = 1 h, 20 m
lowest layer, 10 days) with R, with R = 0 and with an explicit skin.

Measured 22 Dec 2026 (after the fix that makes the surface use the no-flux air values T1* = T1 -
delta T1, q1* = q1 - delta q1; 1 h step, 5 m/s wind, 1000 days, last 50 days; the two surface
runs in parallel took about 10 min each; at 10 days a run costs 14 s):

    mode          T_s (K)   sensible flux (W m^-2)   TOA net (W m^-2)
    surface_R     277.7752  8.1999                   +0.0010
    surface_R0    277.7752  8.1999                   +0.0010
    air_bulk      282.266   19.410                   +3.33  (not at balance)

surface_R - surface_R0 = -2e-9 K and +1e-8 W m^-2: the fixed point does not depend on R, as it
must not (at a fixed point T1 = T1* + R H / cp, so the formula with R is the plain bulk formula).
Convergence: the 50-day mean T_s at days 800, 900, 950 and
1000 is 277.742, 277.773, 277.775, 277.775 K in both runs, with a standard deviation of the
daily means in the last 50 days of 1e-4 K and a TOA net flux of +0.001 W m^-2, so both are at
their fixed point. surface_R0 reproduces the 277.775 K and 8.1999 W m^-2 of the explicit-flux
run of the earlier version of this script: that run used an explicit skin
(implicit_surface_flux=False), and at a steady fixed point the change of T_s per step is zero,
so the skin's time scheme drops out. R changes the way there, by little: here R is about
18 m^2 s kg^-1 (g R about 0.3), and the daily means of the two runs differ by less than 0.01 K
on the first four days and by less than 1e-3 K afterwards, except for three bursts of up to
0.006 K (days 205-207, 383-385, 625-627) where the dry convective adjustment switches on or off.

air_bulk is a different flux owner and is not at balance (TOA net +3.3 W m^-2): the air
applies its own flux while the soil takes its own, so the column does not conserve energy at
the interface, and T_s wanders (a standard deviation of 0.15 K in the last 50 days). It is a
reference for how far a different flux path moves the answer (+4.5 K, +11.2 W m^-2 against
surface_R0), not a convergence target. Its npz is the one of the earlier run: nothing in its
path changed.

Thin skin (``--thin-skin``; a 1 cm ice column, 10 levels, Delta t = 1 h, 20 m lowest layer,
20 m/s, 10 days): with R 224.5-257.2 K, with R = 0 224.5-269.8 K, with an explicit skin
(``SeaIce()`` given the bulk flux at the old skin temperature) the skin goes non-finite and
``CoupledSurface`` refuses the flux. The implicit skin keeps both bounded. From a 255 K skin,
with R = 0 the skin jumps to 269.8 K in the first step, falls to 239.3 K at hour 3 and rises to
244.9 K; with R it reaches 257.2 K and cools steadily. The runs differ by up to 12.6 K in the
first 6 hours, 1.1 K in the rest of day 1, 0.33 K on day 2 and 0.20 K after (measured
22 Dec 2026 from the hourly skin of both runs).
"""
import argparse
import os
from datetime import timedelta

import numpy as np
from sympl import AdamsBashforth, set_constant

import climt
from climt import (BareSoilAlbedo, CoupledSurface, DryConvectiveAdjustment, FriersonDrag,
                   SecondBEST, SimpleBoundaryLayer, SoilProperties, SocratesLongwave,
                   SocratesShortwave, Surface, get_default_state, get_grid)

STELLAR_CONSTANT = 900.0     # W m^-2
SURFACE_PRESSURE = 1.0e5     # Pa
CO2_MOLE_FRACTION = 400e-6
N2_MOLE_FRACTION = 1.0 - CO2_MOLE_FRACTION
ZENITH = np.radians(60.0)
NZ = 40
TIMESTEP = timedelta(hours=1)
MODES = ("surface_R", "surface_R0", "air_bulk")
LABELS = {"surface_R": "surface owns flux, with R", "surface_R0": "surface owns flux, R = 0",
          "air_bulk": "air owns flux (bulk), reference"}
SENSIBLE = "surface_upward_sensible_heat_flux"
RECORDED = ("surface_temperature", SENSIBLE, "toa_net_flux")


def build(mode, diffuse="dry_static_energy"):
    climt.load_atmospheric_properties("trappist1e")
    mean_flux = 0.5 * STELLAR_CONSTANT                  # dayside mean
    set_constant("stellar_irradiance", mean_flux / np.cos(ZENITH), "W m^-2")
    shortwave = SocratesShortwave(spectral_file="sp_sw_42_trappist1e",
                                  cloud_overlap_method="clear_only")
    longwave = SocratesLongwave(spectral_file="sp_lw_17_trappist1e",
                                cloud_overlap_method="clear_only")
    dry_convection = DryConvectiveAdjustment()
    drag = [SoilProperties(), FriersonDrag(), BareSoilAlbedo()]
    if mode == "air_bulk":
        boundary_layer = SimpleBoundaryLayer(surface_fluxes="bulk", diffuse=diffuse)
        soil = SecondBEST(implicit_surface_flux=False, diagnostics=drag)
        fluxes = "model"
    else:
        with_response = mode == "surface_R"
        boundary_layer = SimpleBoundaryLayer(surface_fluxes="external", diffuse=diffuse,
                                             report_air_response=with_response)
        soil = SecondBEST(implicit_surface_flux=True, air_response=with_response,
                          diagnostics=drag)
        fluxes = "model"
    surface = CoupledSurface([Surface(soil, where="land", fluxes=fluxes)],
                             surface_humidity="evaporation_efficiency")
    grid = get_grid(nx=1, ny=1, nz=NZ, p_surf_in_Pa=SURFACE_PRESSURE, n_soil_interface_levels=8)
    state = get_default_state([shortwave, longwave, boundary_layer, dry_convection, soil],
                              grid_state=grid)
    state["area_type"].values[...] = "land"
    state["solar_zenith_angle"].values[...] = ZENITH
    state["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
    state["surface_longwave_emissivity"].values[...] = 1.0
    state["mole_fraction_of_carbon_dioxide_in_air"].values[...] = CO2_MOLE_FRACTION
    state["mole_fraction_of_nitrogen_in_air"].values[...] = N2_MOLE_FRACTION
    state["specific_humidity"].values[...] = 0.0
    state["soil_liquid_water_content"].values[...] = 0.0
    state["soil_ice_content"].values[...] = 0.0
    state["air_temperature"].values[...] = 250.0
    state["surface_temperature"].values[...] = 250.0
    state["soil_temperature"].values[...] = 250.0
    components = dict(radiation=AdamsBashforth([shortwave, longwave]),
                      boundary_layer=boundary_layer, dry_convection=dry_convection,
                      surface=surface)
    return state, components


def step(state, components, wind):
    """Radiation (stepped by Adams-Bashforth), then the Steppers, each stepping itself; the
    stepper's new state first, its diagnostics second. Returns the sensible flux the air applied:
    the state's (the surface's last) with an external flux, the boundary layer's own in bulk
    mode, read before the surface overwrites it."""
    applied = None
    for name in ("radiation", "boundary_layer", "dry_convection"):
        diagnostics, new_state = components[name](state, TIMESTEP)
        state.update(new_state)
        state.update(diagnostics)
        if name == "boundary_layer":
            applied = float(np.ravel(state[SENSIBLE].values)[0])
    state["time"] = state["time"] + TIMESTEP
    state.update(components["surface"](state))
    state["eastward_wind"].values[...] = wind
    state["northward_wind"].values[...] = 0.0
    return applied


def _toa_net(state):
    """Net downward flux at the top (W m^-2): shortwave in less shortwave out less OLR."""
    def top(name):
        return float(np.ravel(state[name].values[-1])[0])
    return (top("downwelling_shortwave_flux_in_air") - top("upwelling_shortwave_flux_in_air")
            + top("downwelling_longwave_flux_in_air") - top("upwelling_longwave_flux_in_air"))


def _record(state, name, applied):
    if name == SENSIBLE:
        return applied
    if name == "toa_net_flux":
        return _toa_net(state)
    return float(np.ravel(state[name].values)[0])


def run(mode, days, wind, out, diffuse):
    state, components = build(mode, diffuse)
    state["eastward_wind"].values[...] = wind
    state.update(components["surface"].prime(state, recompute=True))
    per_day = int(timedelta(days=1) / TIMESTEP)
    daily = {name: [] for name in RECORDED}
    for day in range(days):
        sums = {name: 0.0 for name in RECORDED}
        for _ in range(per_day):
            applied = step(state, components, wind)
            for name in RECORDED:
                sums[name] += _record(state, name, applied) / per_day
        for name in RECORDED:
            daily[name].append(sums[name])
        if (day + 1) % 10 == 0:
            print("{} day {:4d}  Ts {:7.2f} K  SH {:+8.3f} W m^-2  TOA {:+7.3f} W m^-2".format(
                mode, day + 1, daily[RECORDED[0]][-1], daily[RECORDED[1]][-1],
                daily[RECORDED[2]][-1]), flush=True)
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, "implicit_coupling_trappist_{}.npz".format(_tag(mode, diffuse))),
             **{name: np.array(v) for name, v in daily.items()})


def _tag(mode, diffuse):
    return mode if diffuse == "dry_static_energy" else "{}_{}".format(mode, diffuse)


def compare(out, diffuse, last=50):
    import matplotlib.pyplot as plt

    data = {mode: np.load(os.path.join(
        out, "implicit_coupling_trappist_{}.npz".format(_tag(mode, diffuse))))
            for mode in MODES}
    means = {mode: {name: float(np.mean(d[name][-last:])) for name in RECORDED}
             for mode, d in data.items()}
    for mode, values in means.items():
        print("{:10s} ({}) last {} d: Ts {:.3f} K, SH {:.4f} W m^-2, TOA net {:+.4f} W m^-2".format(
            mode, LABELS[mode], last, values[RECORDED[0]], values[RECORDED[1]],
            values[RECORDED[2]]))
    for other, base in (("surface_R", "surface_R0"), ("air_bulk", "surface_R0")):
        print("{} - {}: dTs {:+.4f} K, dSH {:+.4f} W m^-2".format(
            other, base, means[other][RECORDED[0]] - means[base][RECORDED[0]],
            means[other][RECORDED[1]] - means[base][RECORDED[1]]))
    fig, axes = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    for mode, d in data.items():
        for ax, name in zip(axes, RECORDED):
            ax.plot(d[name], label=LABELS[mode])
    axes[0].set_ylabel("surface temperature (K)")
    axes[1].set_ylabel("sensible heat flux (W m$^{-2}$)")
    axes[2].set_ylabel("TOA net flux (W m$^{-2}$)")
    axes[2].set_xlabel("day")
    axes[0].legend()
    for ax in axes:
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    path = os.path.join(out, "implicit_coupling_trappist_column.png")
    fig.savefig(path, dpi=150)
    print("wrote", path)


def thin_skin():
    """Skin range of the 1 cm ice column with R, with R = 0 and with an explicit skin (printed,
    not asserted; the test asserts the R case)."""
    from tests.test_implicit_coupling_column import _boundary_layer, _skin_range
    for label, air_response, implicit in (("R", True, True), ("R = 0", False, True),
                                          ("explicit skin", False, False)):
        try:
            low, high = _skin_range(_boundary_layer(), air_response, implicit_skin=implicit)
        except ValueError as error:          # CoupledSurface refuses a non-finite flux
            print("{:14s} blew up: {}".format(label, error))
            continue
        print("{:14s} skin range (K): {:.1f} - {:.1f}".format(label, low, high))


def call_order(hours=48):
    """How much the order of the calls changes the way to the fixed point (printed, not
    asserted; ``tests/test_implicit_coupling_column.py`` asserts that it does not change closure
    and that R adds nothing to its effect on the fixed point).

    Two columns of the tests, each in the three orders of ``ORDERS``, with R and with R = 0: the
    thin skin (1 cm of ice, 20 m s^-1, 20 m lowest layer, 1 h step) and the land column (wet soil
    under gray radiation, 30 min step). Prints the largest difference of the skin temperature
    from the run in the first order, on day 1 and on day 2, and the first three hours."""
    from datetime import timedelta as _timedelta
    from tests.test_implicit_coupling_column import (
        HALF_HOUR, ORDERS, _boundary_layer, _ice_column, _land_column, _radiation_column_calls,
        _value, _with_neutral_air_response)

    def skin(column, order, air_response):
        boundary_layer = _boundary_layer()
        if column == "thin skin":
            state, radiation, surface = _ice_column(boundary_layer, thickness=0.01, wind=20.0,
                                                    nz=60, air_response=air_response)
            timestep = _timedelta(hours=1)
        else:
            state, radiation, surface = _land_column(boundary_layer, air_response=air_response)
            timestep = HALF_HOUR
        _with_neutral_air_response(state)
        calls = _radiation_column_calls(radiation, boundary_layer, surface, timestep)
        values = []
        for _ in range(int(hours * 3600 / timestep.total_seconds())):
            for name in ORDERS[order]:
                calls[name](state)
            values.append(_value(state, "surface_temperature"))
        return np.array(values)

    names = list(ORDERS)
    for column in ("thin skin", "land"):
        for air_response, label in ((True, "R"), (False, "R = 0")):
            runs = {name: skin(column, name, air_response) for name in names}
            day = len(runs[names[0]]) // 2
            print("{}, {}".format(column, label))
            for name in names:
                difference = np.abs(runs[name] - runs[names[0]])
                print("  {:34s} first 3 steps {}  max |dTs| day 1 {:.4f} K, day 2 {:.4f} K".format(
                    name, np.round(runs[name][:3], 2), difference[:day].max(),
                    difference[day:].max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mode", choices=MODES)
    parser.add_argument("--days", type=int, default=200)
    parser.add_argument("--wind", type=float, default=5.0)
    parser.add_argument("--out", default="debug_data")
    parser.add_argument("--diffuse", choices=("dry_static_energy", "temperature"),
                        default="dry_static_energy", help="the boundary layer's diffused variable")
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--thin-skin", action="store_true")
    parser.add_argument("--call-order", action="store_true")
    args = parser.parse_args()
    if args.thin_skin:
        thin_skin()
    elif args.call_order:
        call_order()
    elif args.compare:
        compare(args.out, args.diffuse)
    else:
        run(args.mode, args.days, args.wind, args.out, args.diffuse)
