"""A double gyre in CodronOcean's shallow-water mixed layer, with and without momentum advection.

25-45 N, 12 degrees wide, depths 500 and 1500 m. The basin means of the two layers are held at
293 and 273 K after every output interval: without that, wind pumping exchanges the water of layers of fixed
depth and wears the stratification down within years.

    PYTHONPATH=. python scripts/experiments/codron_double_gyre.py run --name advection --out DIR
    PYTHONPATH=. python scripts/experiments/codron_double_gyre.py run --name linear --linear --out DIR
    PYTHONPATH=. python scripts/experiments/codron_double_gyre.py plot --out DIR --names linear advection
"""
import argparse
import math
import time
from pathlib import Path

import numpy as np

from climt._components.codron_ocean.currents import max_stable_substep
from climt._components.codron_ocean.geometry import build_ocean_grid, grid_to_jax
from climt._components.codron_ocean.kernels import OceanParameters, ocean_step
from tests.codron_basin import RADIUS, ROTATION_RATE, crop

DAY = 86400.0
INTERVAL = 5  # days between outputs
SOUTH, NORTH, WIDTH = 25.0, 45.0, 12.0  # degrees
MEANS = (293.0, 273.0)  # K
STRESS = 0.1  # N m^-2


def double_gyre(resolution):
    """The basin's grid, its latitudes and its longitudes from the western coast, in degrees."""
    nlat, nlon = round(180 / resolution), round(360 / resolution)
    lat, lon = (np.arange(nlat) + 0.5) * resolution - 90, (np.arange(nlon) + 0.5) * resolution - 1
    inside = np.outer((lat > SOUTH) & (lat < NORTH), (lon > 0) & (lon < WIDTH))
    grid = build_ocean_grid(np.broadcast_to(lat[:, None], inside.shape), np.broadcast_to(lon, inside.shape),
                            np.where(inside, "sea", "land"), RADIUS, ROTATION_RATE)
    rows = slice(np.searchsorted(lat, SOUTH - 1), np.searchsorted(lat, NORTH + 1))
    columns = slice(0, np.searchsorted(lon, WIDTH + 1))
    return crop(grid, rows, columns), lat[rows], lon[columns]


def run(args):
    import jax
    import jax.numpy as jnp

    jax.config.update("jax_enable_x64", True)
    grid, lat, lon = double_gyre(args.resolution)
    params = OceanParameters(
        mixed_layer_depth=500.0, deep_layer_depth=1500.0, gent_mcwilliams=False, convective_adjustment=False,
        horizontal_diffusivity=args.viscosity, diffusivity_reference_depth=2000.0,  # heat diffuses like momentum
        shallow_water=True, momentum_advection=not args.linear, current_friction=1e-7,
        current_viscosity=args.viscosity)
    longest = max_stable_substep(grid, params, temperature_difference=30.0, largest_current=1.0)
    params = params._replace(substep_seconds=DAY / math.ceil(DAY / longest))

    sea, area = grid.sea, grid.area
    depths = np.array([params.mixed_layer_depth, params.deep_layer_depth])
    wind = -STRESS * np.cos(2 * np.pi * (lat[:, None] - SOUTH) / (NORTH - SOUTH)) * sea
    forcing = {name: jnp.asarray(x) for name, x in (
        ("net_downward_heat_flux", 0 * sea), ("tau_x", wind), ("tau_y", 0 * sea))}
    q = np.stack([np.full(sea.shape, mean) for mean in MEANS])
    m = (jnp.zeros_like(grid.open_z), jnp.zeros_like(grid.open_m))
    jgrid, mass = grid_to_jax(grid), params.sea_water_density * params.mixed_layer_depth

    def heat(q):
        return np.sum(depths[:, None, None] * area * sea * q)

    height, energy, row, closure, start = [], [], [], 0.0, time.time()
    line = int(np.argmin(np.abs(lat - 34)))
    for _ in range(round(args.years * 365 / INTERVAL)):
        before = heat(q)
        ts, td, out = ocean_step(jnp.asarray(q[0]), jnp.asarray(q[1]), forcing, jgrid, params, INTERVAL * DAY,
                                 currents=m)
        m, q = out["currents"], np.stack([ts, td])
        if not np.isfinite(q).all():
            raise SystemExit("{}: not finite after {:.2f} years".format(args.name, len(energy) * INTERVAL / 365))
        closure = max(closure, abs(heat(q) / before - 1))
        q = q + (np.array(MEANS) - (area * sea * q).sum(axis=(1, 2)) / (area * sea).sum())[:, None, None] * sea
        u, v = np.asarray(m[0]) / mass, np.asarray(m[1]) / mass
        energy.append(np.sum(0.5 * u**2 + 0.25 * (v[1:]**2 + v[:-1]**2)) / sea.sum())
        height.append((params.thermal_expansion * np.tensordot(depths, q, 1)).astype("f4"))
        row.append(v[line].astype("f4"))
    height = np.array(height)
    np.savez(Path(args.out) / (args.name + ".npz"), height=height, energy=energy, north=row, sea=sea, lat=lat, lon=lon,
             dx=grid.dx_z[line], u=u, v=v)
    late = height[-round(args.years * 365 / INTERVAL / 3):].std(axis=0)[sea > 0].max()
    print("{}: {} s sub-steps; energy {:.3e} m2 s-2; fastest {:.2f} m/s; heat closes to {:.1e}; standard deviation of "
          "height over the last third {:.1f} cm; {:.0f} s".format(
              args.name, params.substep_seconds, energy[-1], max(np.abs(u).max(), np.abs(v).max()), closure, 100 * late,
              time.time() - start), flush=True)


def plot(args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    arms = {name: np.load(Path(args.out) / (name + ".npz")) for name in args.names}
    colours = ("#2a78d6", "#d9622b", "#1a9a6c", "#8a5cc2")
    figure = plt.figure(figsize=(3.4 * len(arms) + 1.5, 11), layout="constrained")
    axes = figure.subplot_mosaic([["h{}".format(i) for i in range(len(arms))], ["s{}".format(i) for i in range(len(arms))],
                                  ["energy"] * len(arms)], height_ratios=(1.3, 1.3, 1))
    pictures = {}
    for i, (name, arm) in enumerate(arms.items()):
        sea, h = arm["sea"] > 0, 100 * arm["height"]
        h = h - h[0][sea].mean()
        spread = h[-len(h) // 3:].std(axis=0)
        for key, field, style in (("h", h[-1], dict(cmap="RdBu_r", vmin=-60, vmax=60)),
                                  ("s", spread, dict(cmap="Blues", vmin=0, vmax=25))):
            ax = axes[key + str(i)]
            pictures[key] = ax.pcolormesh(arm["lon"], arm["lat"], np.where(sea, field, np.nan), shading="nearest", **style)
            ax.set(xlim=(0, WIDTH), ylim=(SOUTH, NORTH))
        axes["h" + str(i)].set_title(name)
        axes["s" + str(i)].set_xlabel("Degrees from the western coast")
        years = (np.arange(len(arm["energy"])) + 1) * INTERVAL / 365
        axes["energy"].plot(years, 1e3 * arm["energy"], color=colours[i], lw=2, label=name)
    axes["h0"].set_ylabel("Latitude (° N)")
    axes["s0"].set_ylabel("Latitude (° N)")
    figure.colorbar(pictures["h"], ax=[axes["h" + str(i)] for i in range(len(arms))], label="Height at the end (cm)")
    figure.colorbar(pictures["s"], ax=[axes["s" + str(i)] for i in range(len(arms))],
                    label="Standard deviation of height,\nlast third (cm)")
    axes["energy"].set(xlabel="Years", ylabel="Mean kinetic energy (10⁻³ m² s⁻²)", xlim=(0, None), ylim=(0, None))
    axes["energy"].legend(frameon=False, ncols=2)
    axes["energy"].spines[["top", "right"]].set_visible(False)
    figure.savefig(Path(args.out) / "double_gyre.png", dpi=120)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(required=True)
    one = commands.add_parser("run")
    one.set_defaults(action=run)
    one.add_argument("--name", required=True)
    one.add_argument("--linear", action="store_true", help="without momentum advection")
    one.add_argument("--viscosity", type=float, default=300.0, help="of momentum and heat, m2 s-1")
    one.add_argument("--resolution", type=float, default=0.2, help="degrees")
    one.add_argument("--years", type=float, default=15.0)
    figure = commands.add_parser("plot")
    figure.set_defaults(action=plot)
    figure.add_argument("--names", nargs="+", required=True)
    for command in (one, figure):
        command.add_argument("--out", required=True)
    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
