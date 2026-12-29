"""A western boundary current spins up in CodronOcean's shallow-water mixed layer.

Draws the northward current at 30 N year by year against Stommel's (1948) solution, and
maps of the height and the currents. The basin is that of tests/test_codron_currents_gyre.py.

    PYTHONPATH=. python scripts/experiments/codron_gyre_spinup.py --out gyre.png
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tests.codron_basin import basin, spin_up, stommel  # noqa: E402

SHADES = {1: "#b7d3f0", 2: "#7fb0e3", 3: "#3f86cf", 4: "#1c5a9c", 8: "#0b2f57"}
MAPS = (1, 2, 4, 8)


def section(ax, b, history, to_speed):
    x = b.distance / 1e3
    for year, colour in SHADES.items():
        ax.plot(x, to_speed * history.north[year - 1], color=colour, lw=2, label="year {}".format(year))
    ax.plot(x, to_speed * stommel(b), "--", color="#d9822b", lw=2, label="Stommel's solution")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set(xlabel="Distance from the western coast (km)", ylabel="Northward current at 30° N (cm/s)", xlim=(0, None))
    ax.legend(frameon=False, ncols=2)
    ax.spines[["top", "right"]].set_visible(False)


def maps(axes, b, history, to_speed):
    p, sea = b.params, b.grid.sea > 0
    lat, lon = np.degrees(b.grid.lat), np.arange(sea.shape[1]) - 2.5  # from the western coast

    def height(ts, td):
        return 100 * p.thermal_expansion * (p.mixed_layer_depth * ts + p.deep_layer_depth * td)

    rise = [np.where(sea, height(history.ts[y - 1], history.td[y - 1]) - height(b.ts, b.td), np.nan) for y in MAPS]
    top = np.nanmax(np.abs(rise))
    for ax, year, field in zip(axes, MAPS, rise):
        m_x, m_y = history.currents[year - 1]
        east = to_speed * 0.5 * (m_x + np.roll(m_x, -1, axis=1))
        north = to_speed * 0.5 * (m_y[1:] + m_y[:-1])
        filled = ax.pcolormesh(lon, lat, field, cmap="RdBu_r", vmin=-top, vmax=top, shading="nearest")
        skip = (slice(6, 35, 3), slice(3, 53, 3))
        arrows = ax.quiver(lon[skip[1]], lat[skip[0]], east[skip], north[skip], scale=6, width=0.005, color="#222222")
        ax.set(title="Year {}".format(year), xlabel="Degrees from the western coast", xlim=(0, 50), ylim=(15, 45))
    axes[0].set_ylabel("Latitude (° N)")
    axes[-1].quiverkey(arrows, 0.85, 1.05, 0.5, "0.5 cm/s", labelpos="E")
    return filled


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--friction", type=float, default=1e-5, help="s^-1")
    args = parser.parse_args()

    b = basin(args.friction)
    history = spin_up(b, years=8)
    to_speed = 100 / (b.params.sea_water_density * b.params.mixed_layer_depth)  # kg m^-1 s^-1 to cm s^-1
    exact = stommel(b)
    error = np.sqrt(np.mean((history.north[-1] - exact)**2) / np.mean(exact**2))
    print("rms error against Stommel after 8 years: {:.2%}".format(error))

    figure = plt.figure(figsize=(13, 8.5), layout="constrained")
    upper, lower = figure.subfigures(2, 1, height_ratios=(1.15, 1))
    section(upper.subplots(), b, history, to_speed)
    upper.suptitle("A western boundary current spins up in CodronOcean (1° basin, friction {:g} s⁻¹)".format(args.friction))
    axes = lower.subplots(1, 4, sharey=True)
    lower.colorbar(maps(axes, b, history, to_speed), ax=axes, label="Height change (cm)", shrink=0.9)
    figure.savefig(args.out, dpi=130)


if __name__ == "__main__":
    main()
