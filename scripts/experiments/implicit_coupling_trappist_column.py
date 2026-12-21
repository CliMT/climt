"""Dry TRAPPIST-1e column: explicit ("bulk") against implicit ("coupled") surface coupling.

The configuration is the dry single column of THAI Ben1 (Fauchez et al. 2020, GMD 13, 707): 1 bar of
N2 with 400 ppm CO2 and no water over dry land, one cell of a 1 x 1 grid, SOCRATES clear-sky
radiation (THAI 17/42-band TRAPPIST-1e files), dry convective adjustment, the near-surface wind
held at ``--wind`` m/s. The surface is ``SecondBEST`` over dry soil (no liquid water, so beta = 0
and no latent flux), stepped by ``CoupledSurface``. The modes:

    bulk     SimpleBoundaryLayer(surface_fluxes="external", diffuse=diffuse) with
             SecondBEST(surface_fluxes="model", implicit_surface_flux=False): the surface
             computes the flux at the old skin temperature and applies it explicitly; the air
             is given the same flux.
    coupled  SimpleBoundaryLayer(surface_fluxes="coupled", diffuse=diffuse) with
             SecondBEST(surface_fluxes="state"): the air solves with the old skin temperature
             and reports flux and derivative; the surface solves its skin with them and returns
             the correction, which the air adds at its next call.

    model_implicit  as bulk, but SecondBEST(implicit_surface_flux=True).

Both use ``FriersonDrag`` for the drag coefficient. ``bulk`` against ``model_implicit`` isolates
the implicit skin coupling under one boundary layer; ``bulk`` against ``coupled`` changes the
whole flux path (below), not only the coupling. Run (``climt-dev`` has the SOCRATES extension):

    conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
        --mode bulk --days 200 --out debug_data
    conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
        --mode coupled --days 200 --out debug_data
    conda run -n climt-dev python scripts/experiments/implicit_coupling_trappist_column.py \\
        --compare --out debug_data

Each run writes ``implicit_coupling_trappist_<mode>.npz`` (daily means of the skin temperature and
the sensible flux); ``--compare`` reads both, prints the last-50-day means and their differences
and writes ``implicit_coupling_trappist_column_<diffuse>.png``.

``--diffuse temperature`` diffuses T instead of dry static energy cp T + g z. The two modes
then use the same sensible-flux formula, cp rho C |v| (T_s - T_0). With dry static energy the
coupled layer's flux has the extra term -g z_0 / cp (z_0 the height of the lowest level, about
0.6 K here) that SecondBEST's own bulk flux lacks. The flux paths also differ in that the
layer's flux is evaluated inside its implicit solve, before the dry convective adjustment,
while SecondBEST's follows it, and in the air density (interface 1 against mid-level 0, ~1%).

Headline numbers (1 h step, 5 m/s, 1000 days, last 50 days; recipe: run ``--mode bulk``,
``--mode model_implicit`` and ``--mode coupled`` each with ``--days 1000 --out debug_data/long``,
then ``--compare [--against model_implicit|coupled] --out debug_data/long``):
bulk 277.775 K / 8.1999 W m^-2; model_implicit identical (difference 0.0000), so the implicit
coupling has no measurable effect on this column; coupled 280.526 K / 17.4499 W m^-2
(+2.750 K, +9.250 W m^-2). At 200 days the column is not converged (and the split between
``--diffuse`` choices there is +2.62 K, +10.14 W m^-2 for dry static energy, +1.27 K,
+10.75 W m^-2 for temperature). Not reproduced by this script, from separate diagnostic runs:
TOA net of about -3 W m^-2 at 200 days, ~0.3 K noise of a 50-day mean, the ~1% density
difference, and a bulk run restarted from the coupled day-200 state that did not fall back in
60 days (SH 17.5, Ts 280.2 K): the equilibrium may depend on the starting state, unresolved.

Bulk-mode thin-skin stability (``--thin-skin``): 0.45 m sea ice, 10 levels (0.05 m), 1 h, 15 m/s,
10 days: coupled 228.6-265.4 K, bulk 228.6-262.8 K: both bounded.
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
RECORDED = ("surface_temperature", "surface_upward_sensible_heat_flux")


def build(mode, diffuse="dry_static_energy"):
    climt.load_atmospheric_properties("trappist1e")
    mean_flux = 0.5 * STELLAR_CONSTANT                  # dayside mean
    set_constant("stellar_irradiance", mean_flux / np.cos(ZENITH), "W m^-2")
    shortwave = SocratesShortwave(spectral_file="sp_sw_42_trappist1e",
                                  cloud_overlap_method="clear_only")
    longwave = SocratesLongwave(spectral_file="sp_lw_17_trappist1e",
                                cloud_overlap_method="clear_only")
    dry_convection = DryConvectiveAdjustment()
    if mode == "coupled":
        boundary_layer = SimpleBoundaryLayer(surface_fluxes="coupled", diffuse=diffuse)
        soil = SecondBEST(surface_fluxes="state")
    else:
        boundary_layer = SimpleBoundaryLayer(surface_fluxes="external", diffuse=diffuse)
        soil = SecondBEST(surface_fluxes="model", implicit_surface_flux=(mode == "model_implicit"),
                          diagnostics=[SoilProperties(), FriersonDrag(), BareSoilAlbedo()])
    surface = CoupledSurface([Surface(soil, where="land", fluxes="state" if mode == "coupled"
                                      else "model")])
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
    for name in ("radiation", "boundary_layer", "dry_convection"):
        diagnostics, new_state = components[name](state, TIMESTEP)
        state.update(new_state)
        state.update(diagnostics)
    state["time"] = state["time"] + TIMESTEP
    state.update(components["surface"](state))
    state["eastward_wind"].values[...] = wind
    state["northward_wind"].values[...] = 0.0


def run(mode, days, wind, out, diffuse):
    state, components = build(mode, diffuse)
    state["eastward_wind"].values[...] = wind
    state.update(components["surface"].prime(state, recompute=True))
    per_day = int(timedelta(days=1) / TIMESTEP)
    daily = {name: [] for name in RECORDED}
    for day in range(days):
        sums = {name: 0.0 for name in RECORDED}
        for _ in range(per_day):
            step(state, components, wind)
            for name in RECORDED:
                sums[name] += float(np.ravel(state[name].values)[0]) / per_day
        for name in RECORDED:
            daily[name].append(sums[name])
        if (day + 1) % 10 == 0:
            print("{} day {:4d}  Ts {:7.2f} K  SH {:+8.3f} W m^-2".format(
                mode, day + 1, daily[RECORDED[0]][-1], daily[RECORDED[1]][-1]), flush=True)
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, "implicit_coupling_trappist_{}.npz".format(_tag(mode, diffuse))),
             **{name: np.array(v) for name, v in daily.items()})


def _tag(mode, diffuse):
    return mode if diffuse == "dry_static_energy" else "{}_{}".format(mode, diffuse)


def compare(out, diffuse, other="coupled", last=50):
    import matplotlib.pyplot as plt

    data = {mode: np.load(os.path.join(
        out, "implicit_coupling_trappist_{}.npz".format(_tag(mode, diffuse))))
            for mode in ("bulk", other)}
    means = {mode: {name: float(np.mean(d[name][-last:])) for name in RECORDED}
             for mode, d in data.items()}
    for mode, values in means.items():
        print("{:8s} last {} d: Ts {:.3f} K, SH {:.4f} W m^-2".format(
            mode, last, values[RECORDED[0]], values[RECORDED[1]]))
    print(other + " - bulk: dTs {:+.4f} K, dSH {:+.4f} W m^-2".format(
        means[other][RECORDED[0]] - means["bulk"][RECORDED[0]],
        means[other][RECORDED[1]] - means["bulk"][RECORDED[1]]))
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    for mode, d in data.items():
        axes[0].plot(d[RECORDED[0]], label=mode)
        axes[1].plot(d[RECORDED[1]], label=mode)
    axes[0].set_ylabel("surface temperature (K)")
    axes[1].set_ylabel("sensible heat flux (W m$^{-2}$)")
    axes[1].set_xlabel("day")
    axes[0].legend()
    for ax in axes:
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    path = os.path.join(out, "implicit_coupling_trappist_column_{}.png".format(diffuse))
    fig.savefig(path, dpi=150)
    print("wrote", path)


def thin_skin():
    """Skin range of the thin-ice column in coupled and bulk mode (printed, not asserted)."""
    from tests.test_implicit_coupling_column import _skin_range
    for mode, implicit in (("coupled", True), ("bulk", False)):
        layer = climt.StableBoundaryLayer(surface_fluxes=mode, diffuse="temperature")
        print(mode, "skin range (K):", _skin_range(layer, implicit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mode", choices=("bulk", "model_implicit", "coupled"))
    parser.add_argument("--days", type=int, default=200)
    parser.add_argument("--wind", type=float, default=5.0)
    parser.add_argument("--out", default="debug_data")
    parser.add_argument("--diffuse", choices=("dry_static_energy", "temperature"),
                        default="dry_static_energy", help="the boundary layer's diffused variable")
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--against", default="coupled", choices=("coupled", "model_implicit"))
    parser.add_argument("--thin-skin", action="store_true")
    args = parser.parse_args()
    if args.thin_skin:
        thin_skin()
    elif args.compare:
        compare(args.out, args.diffuse, args.against)
    else:
        run(args.mode, args.days, args.wind, args.out, args.diffuse)
