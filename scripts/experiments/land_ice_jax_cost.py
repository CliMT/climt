"""Cost and resolution of the JAX LandIceSurface at 2000 and 200 levels.

1. Time of one jitted call on a 95x48 grid with the land-ice cells of climt's
   bundled land mask.
2. Skin temperature over 30 days of a daily cycle, 10 min step, at both
   resolutions (100 m of ice, implicit fluxes).

Run with ``PYTHONPATH=$PWD python scripts/experiments/land_ice_jax_cost.py``.
"""
import time
from datetime import timedelta

import jax
import jax.numpy as jnp
import numpy as np
from sympl import get_constant

import climt

jax.config.update("jax_enable_x64", True)

NX, NY = 95, 48
STEP = 600.0
DAYS = 30
LEVELS = (2000, 200)


def land_mask():
    grid = climt.get_grid(nx=NX, ny=NY, nz=10)
    mask = climt.LandMask(load_topography=False)
    state = climt.get_default_state([mask], grid_state=grid)
    return mask(state)["area_type"].values.astype(str).ravel()


def make_surface(levels):
    return climt.LandIceSurface(levels=levels, implicit_fluxes=True)


def make_state(area, sw, lw_down, air_temperature, skin, surface):
    """Arrays for ``array_call``; the per-column forcing has shape (ncol,)."""
    n = area.size
    one = jnp.ones((2, n))
    m = area == "land_ice"
    return {
        "downwelling_shortwave_flux_in_air": one * sw,
        "upwelling_shortwave_flux_in_air": one * 0.6 * sw,
        "downwelling_longwave_flux_in_air": one * lw_down,
        "upwelling_longwave_flux_in_air": one * get_constant(
            "stefan_boltzmann_constant", "W/m^2/K^4") * skin ** 4,
        "air_temperature": one * air_temperature,
        "specific_humidity": one * 5e-4,
        "northward_wind": one * 0.0,
        "eastward_wind": one * 5.0,
        "air_pressure": one * 6.9e4,
        "surface_air_pressure": jnp.full(n, 7.0e4),
        "surface_temperature": skin,
        "land_ice_column_temperature": jnp.full((surface._levels, int(m.sum())), 250.0),
        "land_ice_thickness": jnp.full(int(m.sum()), surface._thickness),
        **{name: jnp.full(n, 0.6) for name in surface._albedo_names},
    }


def timing(area, levels):
    surface = make_surface(levels)
    state = make_state(area, 200.0, 220.0, 250.0, jnp.full(area.size, 250.0), surface)
    call = jax.jit(lambda s: surface.array_call({**s, "area_type": area},
                                                timedelta(seconds=STEP)))
    start = time.perf_counter()
    jax.block_until_ready(call(state))
    first = time.perf_counter() - start
    times = []
    for _ in range(30):
        start = time.perf_counter()
        jax.block_until_ready(call(state))
        times.append(time.perf_counter() - start)
    median = float(np.median(times))
    print("levels %5d: compile %.2f s, one call %.1f ms (median of 30)"
          % (levels, first - median, 1e3 * median))


# Columns of the daily cycle: (noon shortwave, longwave down, mean air T, air T amplitude)
COLUMNS = {
    "polar night": (0.0, 150.0, 235.0, 0.0),
    "interior summer": (600.0, 160.0, 245.0, 5.0),
    "melting margin": (800.0, 290.0, 272.0, 3.0),
}


def daily_cycle(levels):
    """Skin temperature (nstep, ncolumn) for the columns above."""
    surface = make_surface(levels)
    noon_sw, lw_down, mean_air, amplitude = (jnp.asarray(x) for x in zip(*COLUMNS.values()))
    area = np.array(["land_ice"] * len(COLUMNS))

    def step(carry, i):
        column, thickness, skin = carry
        phase = 2.0 * np.pi * (i * STEP / 86400.0 - 0.5)  # noon at 12 h
        state = make_state(area, noon_sw * jnp.maximum(jnp.cos(phase), 0.0), lw_down,
                           mean_air + amplitude * jnp.cos(phase - 0.5), skin, surface)
        state.update(land_ice_column_temperature=column, land_ice_thickness=thickness,
                     area_type=area)
        _, new = surface.array_call(state, timedelta(seconds=STEP))
        skin = new["surface_temperature"]
        return (new["land_ice_column_temperature"], new["land_ice_thickness"], skin), skin

    n = len(COLUMNS)
    carry = (jnp.full((levels, n), 250.0), jnp.full(n, 100.0), jnp.full(n, 250.0))
    steps = jnp.arange(int(DAYS * 86400 / STEP))
    _, skin = jax.jit(lambda c: jax.lax.scan(step, c, steps))(carry)
    return np.asarray(skin)


def main():
    area = land_mask()
    print("%dx%d grid: %d land-ice cells of %d, %s"
          % (NX, NY, (area == "land_ice").sum(), area.size, jax.devices()[0].platform))
    for levels in LEVELS:
        timing(area, levels)
    fine, coarse = (daily_cycle(levels) for levels in LEVELS)
    per_day = int(86400 / STEP)
    difference = coarse - fine
    print("skin temperature, %d levels minus %d levels, %d days at %d s:"
          % (LEVELS[1], LEVELS[0], DAYS, STEP))
    for j, name in enumerate(COLUMNS):
        last = slice(-per_day, None)
        print("  %-16s rms %.3f K, max %.3f K, last day: mean %+.3f K, max %.3f K, "
              "daily range %.2f K (%d lev) vs %.2f K (%d lev)"
              % (name, np.sqrt(np.mean(difference[:, j] ** 2)), np.abs(difference[:, j]).max(),
                 difference[last, j].mean(), np.abs(difference[last, j]).max(), np.ptp(fine[last, j]), LEVELS[0],
                 np.ptp(coarse[last, j]), LEVELS[1]))


if __name__ == "__main__":
    main()
