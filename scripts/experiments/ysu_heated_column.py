"""A dry-convective layer over a heated, evaporating surface: Louis mixing against YSU.

Makes the figure and the table of docs/user-guide/ysu_boundary_layer.qmd. One column, no
radiation, no condensation: 200 W m^-2 of sensible and 100 W m^-2 of latent heat go into
stably stratified air (4 K/km of potential temperature) with a 5 m/s wind, for 6 hours.

    python scripts/experiments/ysu_heated_column.py docs/user-guide/ysu_heated_column.png
"""
import sys
from datetime import timedelta

import matplotlib.pyplot as plt
import numpy as np
from sympl import get_constant

import climt

SENSIBLE, LATENT, HOURS = 200.0, 100.0, 6
STEP = timedelta(minutes=5)
RD = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
CP = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
G = get_constant("gravitational_acceleration", "m s^-2")
LV = get_constant("latent_heat_of_vaporization_of_water", "J kg^-1")


def column(component):
    grid = climt.get_grid(nx=1, ny=1, nz=60)
    state = climt.get_default_state([component], grid_state=grid)
    p = state["air_pressure"].values[:, 0, 0]
    ps = float(state["surface_air_pressure"].values.squeeze())
    # theta = 290 K + 4 K/km z, with z from a scale height: only a starting profile.
    z = 8500.0 * np.log(ps / p)
    theta = 290.0 + 4.0e-3 * np.minimum(z, 11000.0)
    state["air_temperature"].values[:, 0, 0] = theta * (p / ps) ** (RD / CP)
    state["specific_humidity"].values[:, 0, 0] = 6.0e-3 * np.exp(-z / 2000.0)
    state["eastward_wind"].values[:] = 5.0
    state["northward_wind"].values[:] = 0.0
    state["surface_temperature"].values[:] = 300.0
    state["surface_specific_humidity"].values[:] = 0.010
    state["surface_upward_sensible_heat_flux"].values[:] = SENSIBLE
    state["surface_upward_latent_heat_flux"].values[:] = LATENT
    return state


def run(component):
    state = column(component)
    start = {n: state[n].values[:, 0, 0].copy() for n in ("air_temperature", "specific_humidity")}
    for _ in range(int(timedelta(hours=HOURS) / STEP)):
        diagnostics, new = component(state, STEP)
        state.update(new)
        state.update(diagnostics)
    p = state["air_pressure"].values[:, 0, 0]
    p_int = state["air_pressure_on_interface_levels"].values[:, 0, 0]
    ps = float(state["surface_air_pressure"].values.squeeze())
    T, q = (state[n].values[:, 0, 0] for n in ("air_temperature", "specific_humidity"))
    theta = T * (ps / p) ** (RD / CP)
    mass = (p_int[:-1] - p_int[1:]) / G
    seconds = HOURS * 3600.0
    return dict(
        p=p / 100.0, theta=theta, q=1000.0 * q, height=float(diagnostics["boundary_layer_height"].values.squeeze())
        if "boundary_layer_height" in diagnostics else np.nan,
        water=LV * (mass * (q - start["specific_humidity"])).sum() / seconds,
        flux=diagnostics["upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing"].values[:, 0, 0]
        if "upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing" in diagnostics else None,
        p_int=p_int / 100.0)


def main(path):
    schemes = {
        "StableBoundaryLayer (Louis)": climt.StableBoundaryLayer(surface_fluxes="external"),
        "YSUBoundaryLayer": climt.YSUBoundaryLayer(surface_fluxes="external"),
        "YSUBoundaryLayer, no nonlocal terms": climt.YSUBoundaryLayer(
            surface_fluxes="external", counter_gradient=False, entrainment=False),
        "YSUBoundaryLayerFortran": climt.YSUBoundaryLayerFortran(surface_fluxes="external"),
    }
    results = {name: run(component) for name, component in schemes.items()}
    for name, r in results.items():
        at = {level: int(np.argmin(abs(r["p"] - level))) for level in (1000, 950, 900, 850)}
        lowest = np.nan if r["flux"] is None else r["flux"].min()
        print("%-38s h=%6.0f m  vapour gained %6.2f W m^-2  lowest heat flux %6.1f" % (
            name, r["height"], r["water"], lowest),
              " theta:", " ".join("%d:%.2f" % (level, r["theta"][i]) for level, i in at.items()),
              " q:", " ".join("%d:%.2f" % (level, r["q"][i]) for level, i in at.items()))
    figure, axes = plt.subplots(1, 3, figsize=(9, 4.4), sharey=True, layout="constrained")
    styles = {"StableBoundaryLayer (Louis)": ("#b3541e", "-"), "YSUBoundaryLayer": ("#1f5fa8", "-"),
              "YSUBoundaryLayer, no nonlocal terms": ("#1f5fa8", ":"), "YSUBoundaryLayerFortran": ("k", "--")}
    for name, r in results.items():
        color, line = styles[name]
        axes[0].plot(r["theta"], r["p"], line, color=color, label=name)
        axes[1].plot(r["q"], r["p"], line, color=color)
        if r["flux"] is not None:
            axes[2].plot(r["flux"], r["p_int"], line, color=color)
    axes[2].axvline(0.0, color="0.7", lw=0.8)
    axes[0].set(xlabel="potential temperature (K)", ylabel="pressure (hPa)", xlim=(293, 304))
    axes[1].set(xlabel="specific humidity (g/kg)", xlim=(0, 9))
    axes[2].set(xlabel="upward sensible heat flux (W m$^{-2}$)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1015, 780)
    axes[0].set_yticks([1000, 950, 900, 850, 800], ["1000", "950", "900", "850", "800"])
    axes[0].minorticks_off()
    figure.legend(fontsize=8, frameon=False, loc="outside upper center", ncols=2)
    figure.savefig(path, dpi=150)


if __name__ == "__main__":
    main(sys.argv[1])
