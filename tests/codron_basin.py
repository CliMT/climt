"""An ocean basin between coasts, and Stommel's (1948) solution for its wind-driven gyre."""
import math
from typing import NamedTuple

import numpy as np

from climt._components.codron_ocean.geometry import OceanGrid, build_ocean_grid
from climt._components.codron_ocean.kernels import OceanParameters, ocean_step

RADIUS, ROTATION_RATE = 6.371e6, 7.292e-5
SOUTH, HEIGHT = 15.0, 30.0  # degrees
STRESS = 0.02  # N m^-2
YEAR = 365 * 86400.0


class Basin(NamedTuple):
    grid: OceanGrid
    params: OceanParameters
    ts: np.ndarray
    td: np.ndarray
    tau_x: np.ndarray
    row: tuple  # index of the open meridional faces at 30 N: m_y[row]
    distance: np.ndarray  # of those faces from the western coast, m


def crop(grid, rows, columns):
    """The part of ``grid`` in ``rows`` and ``columns``. Its outer cells must be land."""
    faces = slice(rows.start, rows.stop + 1)
    cut = {name: getattr(grid, name)[rows] for name in ("lat", "len_z", "dx_z", "f_c")}
    cut.update({name: getattr(grid, name)[faces] for name in ("len_m", "dy_m", "f_m", "beta_m")})
    cut.update({name: getattr(grid, name)[rows, columns] for name in ("area", "open_z", "sea")})
    return grid._replace(open_m=grid.open_m[faces, columns], **cut)


def basin(friction):
    """15-45 N, 50 degrees wide, 1 degree, under a wind that is easterly in the south and westerly in the north."""
    lat = np.arange(180) - 89.5
    latitude, longitude = np.meshgrid(lat, np.arange(360) + 0.5, indexing="ij")
    area_type = np.full(latitude.shape, "land", dtype=object)
    area_type[105:135, 3:53] = "sea"
    rows = slice(100, 140)
    grid = crop(build_ocean_grid(latitude, longitude, area_type, RADIUS, ROTATION_RATE), rows, slice(0, 57))
    params = OceanParameters(
        mixed_layer_depth=500.0, deep_layer_depth=1500.0, gent_mcwilliams=False, diffusion=False,
        convective_adjustment=False, shallow_water=True, current_friction=friction,
        momentum_advection=False, current_viscosity=0.0)  # Stommel's gyre is linear
    tau_x = -STRESS * np.cos(np.pi * (lat[rows, None] - SOUTH) / HEIGHT) * grid.sea
    face = 20  # 30 N
    columns = np.flatnonzero(grid.open_m[face])
    return Basin(grid, params, np.full(grid.sea.shape, 290.0), np.full(grid.sea.shape, 275.0), tau_x,
                 (face, columns), (np.arange(columns.size) + 0.5) * grid.len_m[face])


def stommel(basin):
    """Northward mass flux (kg m^-1 s^-1) on ``basin.row`` in the steady state, on a beta plane."""
    face, columns = basin.row
    friction = basin.params.current_friction
    width, height = columns.size * basin.grid.len_m[face], math.radians(HEIGHT) * RADIUS
    d, l = basin.grid.beta_m[face] / friction, math.pi / height
    q = math.sqrt(d * d / 4 + l * l)
    a, b = -d / 2 + q, -d / 2 - q
    psi0 = STRESS * math.pi / height / friction / l**2
    c1 = -psi0 * (1 - math.exp(b * width)) / (math.exp(a * width) - math.exp(b * width))
    x = basin.distance
    return c1 * a * np.exp(a * x) - (psi0 + c1) * b * np.exp(b * x)


class SpinUp(NamedTuple):
    """The basin at the end of each year."""
    north: list  # northward mass flux on basin.row
    ts: list
    td: list
    currents: list  # (m_x, m_y)


def spin_up(basin, years):
    """From rest, with sub-steps of an hour."""
    zero = np.zeros_like(basin.ts)
    forcing = {"net_downward_heat_flux": zero, "tau_x": basin.tau_x, "tau_y": zero}
    ts, td, currents = basin.ts, basin.td, (np.zeros_like(basin.grid.open_z), np.zeros_like(basin.grid.open_m))
    out = SpinUp([], [], [], [])
    for _ in range(years):
        ts, td, diagnostics = ocean_step(ts, td, forcing, basin.grid, basin.params, YEAR, currents=currents)
        currents = diagnostics["currents"]
        for series, value in zip(out, (currents[1][basin.row], ts, td, currents)):
            series.append(value)
    return out
