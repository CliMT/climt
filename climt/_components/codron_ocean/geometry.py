"""Finite-volume geometry for the Codron (2012) ocean on the atmosphere grid.

All arrays are ordered south to north. Values of ``dy_m`` (and other face
quantities) on closed faces are placeholders: they are finite so that
multiplying by a 0 in ``open_m``/``open_z`` never produces NaN.
"""
from typing import NamedTuple

import numpy as np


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
    open_z: np.ndarray   # (nlat, nlon) float 0/1; face i between cols i, i+1
    sea: np.ndarray      # (nlat, nlon) float 0/1
    flipped: bool        # True if the model order is north-first


def to_ocean_order(x, grid):
    return x[::-1] if grid.flipped else x


def to_model_order(x, grid):
    return x[::-1] if grid.flipped else x


def _edge_sines(lat):
    nlat = lat.size
    nodes, weights = np.polynomial.legendre.leggauss(nlat)
    if np.allclose(lat, np.arcsin(nodes), rtol=0, atol=1e-6):
        sin_edge = np.concatenate([[-1.0], -1.0 + np.cumsum(weights)])
        sin_edge[-1] = 1.0
        return np.clip(sin_edge, -1.0, 1.0)
    edges = np.concatenate([[-np.pi / 2], 0.5 * (lat[1:] + lat[:-1]),
                            [np.pi / 2]])
    return np.sin(edges)


def build_ocean_grid(latitude_deg, longitude_deg, area_type, radius,
                     rotation_rate):
    """Build the ocean geometry from 2-D (lat, lon) model-order arrays."""
    lat_model = np.deg2rad(np.asarray(latitude_deg, dtype=float)[:, 0])
    flipped = bool(lat_model.size > 1 and lat_model[0] > lat_model[-1])
    lat = lat_model[::-1] if flipped else lat_model
    nlat = lat.size
    nlon = np.asarray(longitude_deg).shape[1]
    a, omega = float(radius), float(rotation_rate)
    dlam = 2 * np.pi / nlon

    sin_edge = _edge_sines(lat)
    phi_edge = np.arcsin(sin_edge)
    area_row = a**2 * dlam * np.diff(sin_edge)
    area = np.repeat(area_row[:, None], nlon, axis=1)

    len_m = a * np.cos(phi_edge) * dlam
    # Interior faces: centre-to-centre distance. Polar (closed) faces get a
    # finite placeholder: distance from the adjacent row centre to the pole.
    dy_m = np.empty(nlat + 1)
    dy_m[1:-1] = a * np.diff(lat)
    dy_m[0] = a * (lat[0] + np.pi / 2)
    dy_m[-1] = a * (np.pi / 2 - lat[-1])
    f_m = 2 * omega * sin_edge
    beta_m = 2 * omega * np.cos(phi_edge) / a

    len_z = a * np.diff(phi_edge)
    dx_z = a * np.cos(lat) * dlam
    f_c = 2 * omega * np.sin(lat)

    at = np.asarray(area_type).astype(str)
    at = at[::-1] if flipped else at
    sea_b = at == "sea"
    sea = sea_b.astype(float)

    open_m = np.zeros((nlat + 1, nlon))
    open_m[1:-1] = (sea_b[1:] & sea_b[:-1]).astype(float)
    open_z = (sea_b & np.roll(sea_b, -1, axis=1)).astype(float)

    return OceanGrid(lat=lat, area=area, len_m=len_m, dy_m=dy_m, f_m=f_m,
                     beta_m=beta_m, len_z=len_z, dx_z=dx_z, f_c=f_c,
                     open_m=open_m, open_z=open_z, sea=sea, flipped=flipped)
