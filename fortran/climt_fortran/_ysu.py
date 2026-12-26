"""The YSU boundary-layer scheme of ccpp-physics (``ysuvdif.F90``) through cffi.

``run_ysu`` calls the scheme once for all columns. Arrays are in climt's
layout: level 0 at the ground, columns last. ``(nlev, ncol)`` in C order is
the ``(ncol, nlev)`` the Fortran declares, so nothing is transposed. There is
no numba kernel: one Fortran call does all columns.
"""

from typing import NamedTuple

import numpy as np

from . import _ysu_cffi as _compiled
from ._arrays import as_double_scalar_pointer, as_int_pointer, check_array, contiguous_arguments

ffi, lib = _compiled.ffi, _compiled.lib
_FLOAT64 = np.dtype(np.float64)


class YSUResult(NamedTuple):
    """Tendencies, and the boundary layer of each column."""

    dT: np.ndarray  # (nlev, ncol), K s^-1
    du: np.ndarray  # (nlev, ncol), m s^-2
    dv: np.ndarray  # (nlev, ncol), m s^-2
    dtracers: np.ndarray  # (ntracer, nlev, ncol), s^-1
    height: np.ndarray  # (ncol,), m
    top_level: np.ndarray  # (ncol,), int32, counted from 1 as in the Fortran


def run_ysu(u, v, t, tracers, p, p_int, exner, phi, phi_int, shortwave_heating, longwave_heating,
            surface_pressure, stress, roughness, psim, psih, heat_flux, moisture_flux, wind, richardson,
            *, g, rd, cp, rv, latent_heat, karman, dt, cloud_top_mixing):
    """Run the scheme on every column.

    All arrays are float64, of any memory layout, and are not modified.

    ``u``, ``v``, ``t``, ``p``, ``exner``, ``phi`` (geopotential),
    ``shortwave_heating`` and ``longwave_heating`` (K s^-1) are
    ``(nlev, ncol)``; ``p_int`` and ``phi_int`` are ``(nlev + 1, ncol)``.
    ``tracers`` is ``(ntracer, nlev, ncol)``, with vapour, cloud liquid and
    cloud ice first; all of them are mixed. The rest are ``(ncol,)``:
    ``stress`` is u*^2 (m^2 s^-2), ``heat_flux`` is in K m s^-1,
    ``moisture_flux`` in kg/kg m s^-1, ``wind`` is the wind speed of the
    surface layer, ``richardson`` its bulk Richardson number, and ``psim`` and
    ``psih`` its similarity functions. ``roughness`` is the Fortran's ``zorl``
    (cm); the scheme reads it only over ocean, and every column here is land,
    so it has no effect.

    ``dt`` (s) is passed as given: the Fortran solves over ``2 * dt``.
    ``cloud_top_mixing`` (a bool) turns on the scheme's mixing driven by
    cooling at the cloud top. With it on, a column whose boundary layer
    reaches the top level, with cloud one level below, makes the scheme read
    one level past its arrays (see ``_lib/ysu/README``). Such a result is
    meaningless, so RuntimeError is raised, naming the columns (from 0).

    ``dt``, ``wind`` and ``stress`` must be positive: the scheme divides by
    them.
    """
    check_array("u", u, _FLOAT64)
    if u.ndim != 2 or u.shape[0] < 2:
        raise ValueError("u: expected shape (nlev, ncol) with at least two levels, got %s" % (u.shape,))
    nlev, ncol = u.shape
    if not isinstance(cloud_top_mixing, (bool, np.bool_)):
        raise TypeError("cloud_top_mixing: expected a bool, got %s" % type(cloud_top_mixing).__name__)
    if dt <= 0:
        raise ValueError("dt: must be positive, got %s" % dt)
    check_array("tracers", tracers, _FLOAT64)
    if tracers.ndim != 3:
        raise ValueError("tracers: expected shape (ntracer, %d, %d), got %s" % (nlev, ncol, tracers.shape))
    ntracer = tracers.shape[0]
    if ntracer < 3:
        raise ValueError("tracers: needs vapour, cloud liquid and cloud ice as the first three, got %d"
                         % ntracer)
    levels, interfaces, columns = (nlev, ncol), (nlev + 1, ncol), (ncol,)
    specs = [(name, shape, False) for name, shape in (
        ("u", levels), ("v", levels), ("t", levels), ("tracers", (ntracer, nlev, ncol)), ("p", levels),
        ("p_int", interfaces), ("exner", levels), ("phi", levels), ("phi_int", interfaces),
        ("shortwave_heating", levels), ("longwave_heating", levels), ("surface_pressure", columns),
        ("stress", columns), ("roughness", columns), ("psim", columns), ("psih", columns),
        ("heat_flux", columns), ("moisture_flux", columns), ("wind", columns), ("richardson", columns))]
    inputs = contiguous_arguments(
        (u, v, t, tracers, p, p_int, exner, phi, phi_int, shortwave_heating, longwave_heating,
         surface_pressure, stress, roughness, psim, psih, heat_flux, moisture_flux, wind, richardson),
        specs, [])
    for name, array in (("stress", stress), ("wind", wind)):
        if np.any(array <= 0):
            raise ValueError("%s: must be positive in every column" % name)

    result = YSUResult(
        dT=np.empty(levels), du=np.empty(levels), dv=np.empty(levels),
        dtracers=np.empty((ntracer, nlev, ncol)), height=np.empty(columns),
        top_level=np.empty(columns, np.int32))
    errflg = ffi.new("int32_t *")
    message = ffi.new("char[256]")
    lib.ysu_columns(
        as_int_pointer(ffi, ncol), as_int_pointer(ffi, nlev), as_int_pointer(ffi, ntracer),
        *[ffi.from_buffer("double[]", array) for array in inputs],
        *[as_double_scalar_pointer(ffi, value) for value in (g, rd, cp, rv, latent_heat, karman, dt)],
        as_int_pointer(ffi, 1 if cloud_top_mixing else 0),
        *[ffi.from_buffer("double[]", array) for array in result[:5]],
        ffi.from_buffer("int32_t[]", result.top_level), errflg, message)
    if errflg[0] != 0:
        raise RuntimeError(ffi.string(message, 256).decode(errors="replace").strip())
    if cloud_top_mixing:
        _check_cloud_top(result, tracers, richardson)
    return result


def _check_cloud_top(result, tracers, richardson):
    """Raise for the columns in which the cloud-top term read past the top
    level: kpbl is internal to the scheme, so this can only be told afterwards.
    The access only reads, so dropping the result is enough."""
    nlev = result.dT.shape[0]
    cloud = tracers[1, nlev - 2] + tracers[2, nlev - 2]
    outside = (richardson <= 0) & (result.top_level == nlev) & (cloud > 1e-5)
    if np.any(outside):
        raise RuntimeError(
            "cloud_top_mixing: in columns %s the boundary layer reaches the top level with cloud "
            "one level below, and the scheme reads past its arrays" % np.flatnonzero(outside).tolist())
