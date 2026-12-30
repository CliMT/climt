"""One column of land ice in strong wind, with an explicit and with an implicit skin.

For the post "Who owns the surface flux?" (docs/experiments/2026-12-30-surface-flux).

    PYTHONPATH=$PWD python scripts/experiments/surface_flux_ownership.py --compute
    python scripts/experiments/surface_flux_ownership.py --figure skin --out PATH
    python scripts/experiments/surface_flux_ownership.py --figure owners --out PATH

``--compute`` steps climt's ``CoupledSurface`` with ``LandIceSurface`` on a 1 x 1 grid under fixed air
and fixed radiation: the wind (24 m/s) and the depth of the ice layers (0.05 m) are those of the
Greenland cell that failed on day 58 of an AMIP run in December 2026. The explicit skin takes the bulk
flux at its old temperature, the implicit one solves for the flux at its new temperature. It writes
``_artifacts/skin.csv`` and refuses to if the explicit skin does not swing by -(dF/dTs) dz / k per step,
or the implicit one swings at all.

Run on 30 December 2026 with climt 1.0.0; ``--compute`` takes a few seconds.
"""
import argparse
import csv
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

ARTIFACTS = Path(__file__).resolve().parents[2] / "docs/experiments/2026-12-30-surface-flux/_artifacts"
WIND = 24.0                 # m/s
LAYER = 0.05                # m, LandIceSurface's default: 100 m in 2000 layers
ICE = 270.0                 # K, all of the ice at the start; the cell that failed sits at 270 K when it does not
AIR = 270.5                 # K
HUMIDITY = 2.9e-3           # kg/kg, near saturation over the ice
STEFAN_BOLTZMANN = 5.67e-8  # W/m2/K4
STEP = timedelta(minutes=10)
STEPS = 16                  # after this the explicit skin swings past the melting point
EXPECTED = -1.27            # per step, from the commit that made the skin implicit (98eeaf742)


def column(implicit):
    """The state and the coupled surface of one land-ice column, its ice all at one temperature."""
    import climt
    from climt import CoupledSurface, LandIceSurface, Surface
    ice = LandIceSurface(implicit_fluxes=implicit, base_temperature=ICE, albedo_names=())
    surface = CoupledSurface([Surface(ice, "land_ice", fluxes="model" if implicit else "bulk")])
    # LandIceSurface has no default for its own column, so the other fields come from components
    # that need the same ones.
    state = climt.get_default_state([climt.SecondBEST(implicit_surface_flux=True)],
                                    grid_state=climt.get_grid(nx=1, ny=1, nz=20))
    state["time"] = datetime(2000, 1, 1)
    emitted = STEFAN_BOLTZMANN * ICE**4
    for name, value in {
            "area_type": "land_ice", "surface_temperature": ICE, "air_temperature": AIR,
            "specific_humidity": HUMIDITY, "eastward_wind": WIND, "northward_wind": 0.0,
            "downwelling_shortwave_flux_in_air": 0.0, "upwelling_shortwave_flux_in_air": 0.0,
            "downwelling_longwave_flux_in_air": emitted, "upwelling_longwave_flux_in_air": emitted}.items():
        state[name].values[...] = value
    state.update(ice.initial_fields(state))
    return state, surface


def run(implicit, step=STEP):
    """Skin temperature (K) at the start and after each step."""
    state, surface = column(implicit)
    state.update(surface.prime(state, recompute=True))
    skin = [float(state["surface_temperature"].values.squeeze())]
    for _ in range(STEPS):
        state["time"] += step
        state.update(surface(state))
        skin.append(float(state["surface_temperature"].values.squeeze()))
    return np.array(skin)


def growth(skin):
    """The factor from each change of the skin temperature to the next, once the start is forgotten."""
    change = np.diff(skin)
    return float(np.median(change[4:] / change[3:-1]))


def predicted_factor():
    """-(dF/dTs) dz / k for this column at its first temperature, from climt's own flux derivatives."""
    from sympl import get_constant
    from climt._core.saturation import huang_q_sat, saturation_params
    from climt._core.surface_fluxes import bulk_flux_derivatives, lowest_level_air_density
    state, _ = column(True)
    surface_pressure = state["surface_air_pressure"].values.ravel()
    density = lowest_level_air_density(state["air_pressure"].values[0].ravel(), AIR)
    warm, cold = (huang_q_sat(np.array([ICE + d]), surface_pressure, saturation_params()) for d in (0.01, -0.01))
    slope = sum(bulk_flux_derivatives(WIND, density, (warm - cold) / 0.02, bulk_coefficient=0.0011))
    conductivity = get_constant("thermal_conductivity_of_solid_phase_as_ice", "W/m/degK")
    print(f"dF/dTs = {slope[0]:.1f} W/m2/K")
    return float(-slope[0] * LAYER / conductivity)


def compute():
    import sympl
    sympl.set_backend(sympl.DataArrayBackend())
    explicit, implicit = run(False), run(True)
    factor = growth(explicit)
    print(f"growth per step: {factor:.3f}; from the formula {predicted_factor():.3f}; Greenland {EXPECTED}")
    if abs(factor / EXPECTED - 1) > 0.1:
        raise SystemExit("the explicit skin does not swing as the Greenland cell did")
    if np.any(np.diff(implicit) < 0):
        raise SystemExit("the implicit skin swings")
    for seconds in (1800, 60, 3):
        print(f"with a step of {seconds} s: {growth(run(False, timedelta(seconds=seconds))):.3f}")
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    with open(ARTIFACTS / "skin.csv", "w", newline="", encoding="utf-8") as f:
        rows = csv.writer(f)
        rows.writerow(["hours", "explicit skin (K)", "implicit skin (K)"])
        for i, pair in enumerate(zip(explicit, implicit)):
            rows.writerow([f"{i * STEP.total_seconds() / 3600:.4f}", *(f"{t:.4f}" for t in pair)])


BLUE, ORANGE = "#257de0", "#f47230"
INK, SOFT, GRID = "#191919", "#666666", "#e6e6e6"


def pyplot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT,
                         "ytick.color": SOFT})
    return plt


def figure_skin(out):
    hours, explicit, implicit = np.loadtxt(ARTIFACTS / "skin.csv", delimiter=",", skiprows=1).T
    plt = pyplot()
    fig, ax = plt.subplots(figsize=(7.2, 4.2), facecolor="white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=1)
    dots = dict(marker="o", ms=6, mec="white", mew=1.2, lw=2)
    ax.plot(hours, explicit, color=ORANGE, **dots)
    ax.plot(hours, implicit, color=BLUE, **dots)
    ax.text(hours[-2] + 0.08, explicit[-2], "flux at the old\ntemperature", va="top", color=INK)
    ax.text(hours[-1] + 0.08, implicit[-1], "flux at the new\ntemperature", va="center", color=INK)
    ax.set_xlim(-0.05, hours[-1] + 0.75)
    ax.set_xlabel("Hours")
    ax.set_ylabel("Temperature of the ice surface (K)")
    fig.tight_layout()
    fig.savefig(out, dpi=160)


def figure_owners(out):
    """Who computes the flux and what crosses the boundary, in the three designs."""
    from matplotlib.patches import FancyBboxPatch
    plt = pyplot()
    fig, axes = plt.subplots(1, 3, figsize=(10.4, 4.3), facecolor="white")
    panels = [
        ("The flux is fixed\nbefore either one steps", None, ("flux at the old\ntemperatures", None), None),
        ("The boundary layer\ncalculates the flux", "air", ("flux and\nits slope", "wetness,\ncorrection"), None),
        ("The surface\ncalculates the flux", "surface", None, ("response\nof the air", "flux")),
    ]
    for ax, (title, owner, first, last) in zip(axes, panels):
        ax.set(xlim=(0, 10), ylim=(0, 10))
        ax.axis("off")
        ax.set_title(title, fontsize=11, color=INK, pad=8)
        for name, y in (("air", 7.6), ("surface", 0.4)):
            owns = name == owner
            ax.add_patch(FancyBboxPatch((1.2, y), 7.6, 1.9, boxstyle="round,pad=0.05,rounding_size=0.3",
                                        fc="#dfecfb" if owns else "white", ec=BLUE if owns else "#9c9c9c",
                                        lw=2 if owns else 1.2))
            ax.text(5, y + 0.95, {"air": "boundary layer", "surface": "surface"}[name], ha="center", va="center")
        arrow = dict(arrowstyle="-|>", lw=1.8, shrinkA=0, shrinkB=0, mutation_scale=16)
        if owner is None:
            ax.text(5, 5.0, first[0], ha="center", va="center", color=INK)
            for tip, tail in ((7.5, 5.9), (2.45, 4.1)):
                ax.annotate("", xy=(5, tip), xytext=(5, tail), arrowprops=dict(color=ORANGE, **arrow))
            continue
        down, up = first if owner == "air" else last
        flux_goes_down = owner == "air"
        ax.annotate("", xy=(3.4, 2.45), xytext=(3.4, 7.5),
                    arrowprops=dict(color=ORANGE if flux_goes_down else SOFT, **arrow))
        ax.annotate("", xy=(6.6, 7.5), xytext=(6.6, 2.45),
                    arrowprops=dict(color=SOFT if flux_goes_down else ORANGE, **arrow))
        ax.text(3.1, 5.0, down, ha="right", va="center", color=INK)
        ax.text(6.9, 5.0, up, ha="left", va="center", color=INK)
    fig.tight_layout(w_pad=1.5)
    fig.savefig(out, dpi=160)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--compute", action="store_true")
    ap.add_argument("--figure", choices=("skin", "owners"))
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.compute:
        compute()
    if a.figure:
        (figure_skin if a.figure == "skin" else figure_owners)(a.out)


if __name__ == "__main__":
    main()
