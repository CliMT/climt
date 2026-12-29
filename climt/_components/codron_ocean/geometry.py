"""Finite-volume geometry for the Codron (2012) ocean on the atmosphere grid.

Areas, lengths and distances are those of climt-fv's ``LatLonGrid``, ordered
south to north; the Coriolis parameter and the coasts are the ocean's. Faces
follow climt-fv: zonal face i lies between columns i - 1 and i, meridional face
j between rows j - 1 and j, and faces 0 and nlat are the poles.
"""
from typing import NamedTuple

import numpy as np
from climt_fv import LatLonGrid


class OceanGrid(NamedTuple):
    lat: np.ndarray      # (nlat,) rad
    area: np.ndarray     # (nlat, nlon) m^2
    len_m: np.ndarray    # (nlat+1,) meridional face length, m
    dy_m: np.ndarray     # (nlat+1,) centre spacing across meridional faces, m
    f_m: np.ndarray      # (nlat+1,) Coriolis parameter at meridional faces
    beta_m: np.ndarray   # (nlat+1,) df/dy at meridional faces
    len_z: np.ndarray    # (nlat,) zonal face length, m
    dx_z: np.ndarray     # (nlat,) centre spacing across zonal faces, m
    f_c: np.ndarray      # (nlat,) Coriolis parameter at cell centres
    open_m: np.ndarray   # (nlat+1, nlon) float 0/1
    open_z: np.ndarray   # (nlat, nlon) float 0/1; face i between cols i-1, i
    sea: np.ndarray      # (nlat, nlon) float 0/1
    flipped: bool        # True if the model order is north-first


def to_ocean_order(x, grid):
    return x[::-1] if grid.flipped else x


def to_model_order(x, grid):
    return x[::-1] if grid.flipped else x


def grid_to_jax(grid):
    """The same ``OceanGrid`` with ``jnp`` arrays; ``flipped`` stays a Python bool.

    The arrays are concrete even when called under a ``jit`` trace, so the
    result can be cached across calls without leaking tracers.
    """
    import jax
    import jax.numpy as jnp

    with jax.ensure_compile_time_eval():
        return OceanGrid(*(jnp.asarray(x, dtype=float) for x in grid[:-1]), flipped=bool(grid.flipped))


def _cells(latitude_deg, nlon, radius):
    """climt-fv's grid: Gaussian cells if the rows are at Gaussian latitudes, else edges midway between rows."""
    gaussian = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(latitude_deg.size)[0]))
    if np.allclose(np.deg2rad(latitude_deg), np.deg2rad(gaussian), rtol=0, atol=1e-6):
        # The rows keep the latitudes they have, which may be rounded.
        edges = LatLonGrid.from_latitudes(gaussian, nlon, radius, edges="gaussian").lat_edges
        return LatLonGrid(np.deg2rad(latitude_deg), edges, nlon, radius, None)
    return LatLonGrid.from_latitudes(latitude_deg, nlon, radius)


def build_ocean_grid(latitude_deg, longitude_deg, area_type, radius,
                     rotation_rate):
    """Build the ocean geometry from 2-D (lat, lon) model-order arrays."""
    lat_deg = np.asarray(latitude_deg, dtype=float)[:, 0]
    flipped = bool(lat_deg.size > 1 and lat_deg[0] > lat_deg[-1])
    if flipped:
        lat_deg = lat_deg[::-1]
    nlat, nlon = lat_deg.size, np.asarray(longitude_deg).shape[1]
    a, omega = float(radius), float(rotation_rate)
    cells = _cells(lat_deg, nlon, a)

    at = np.asarray(area_type).astype(str)
    at = at[::-1] if flipped else at
    sea_b = at == "sea"
    sea = sea_b.astype(float)

    open_m = np.zeros((nlat + 1, nlon))
    open_m[1:-1] = (sea_b[1:] & sea_b[:-1]).astype(float)
    open_z = (sea_b & np.roll(sea_b, 1, axis=1)).astype(float)

    return OceanGrid(
        lat=cells.lat, area=np.repeat(cells.cell_measure, nlon, axis=1),
        len_m=cells.len_y[:, 0], dy_m=cells.spacing_y[:, 0],
        f_m=2 * omega * np.sin(cells.lat_edges), beta_m=2 * omega * np.cos(cells.lat_edges) / a,
        len_z=cells.len_x[:, 0], dx_z=cells.spacing_x[:, 0], f_c=2 * omega * np.sin(cells.lat),
        open_m=open_m, open_z=open_z, sea=sea, flipped=flipped)
