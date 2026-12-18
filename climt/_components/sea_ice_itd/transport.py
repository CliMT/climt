"""Transport along thickness: growth and melt move area along h (spec §5.7, option a).

Area is climt-fv's "mass" and the bin mean thickness its tracer, so volume
moves with the area through climt-fv's two-field update. The sweep runs on
the mapped coordinate s = asinh(h / h0), in which the bins are uniform
(spacing ``bins.ds``); the metric ds/dh goes into the Courant numbers. An
extra cell below h = 0 receives the area that melts out (open water): it only
receives, and the volume carried into it goes back to bin 0, so the
transport changes no volume. The thermodynamic volume change itself is
applied exactly, outside the sweep, by ``step_thickness_space``.

The growth rate at h = 0 (edge 0) is kept signed. Its two parts act in two
places: the negative part (melt) is the transport's outflow into open water;
the positive part (growth) is not an inflow, since open water never feeds the
ice through transport, but is handed to ``spread_thickness`` as
``edge0_rate``, where it suppresses the mechanics' area flux into open water
(drift against diffusion across the half bin below bin 0's centre).
"""
import math

import numpy as np

from climt._components.sea_ice_itd.mechanics import spread_thickness

_MAX_CELL_COURANT = 0.9


def _climt_fv():
    try:
        import climt_fv
    except ImportError as err:
        raise ImportError(
            "ThicknessDistributionSeaIce needs climt-fv: "
            "pip install git+https://github.com/CliMT/climt-fv") from err
    return climt_fv


def _safe_ratio(num, den):
    """num / den where den > 0, else 0 (no division by zero is evaluated)."""
    ok = den > 0
    return np.where(ok, num / np.where(ok, den, 1.0), 0.0)


def face_rates(area, volume, dvolume, bins, dt):
    """Growth rates (m s^-1) on the bin edges 0..N from per-bin volume changes.

    Bin rate f_j = dvolume_j / (area_j dt) where area_j > 0. Edge j
    (1 <= j <= N-1): linear interpolation in thickness between the mean
    thicknesses of bins j-1 and j (the weight is held in [0, 1], so a mean
    outside its bin never extrapolates); the one non-empty neighbour's rate
    if only one is non-empty; 0 if neither. Edge 0: f_0, signed, if bin 0 is
    non-empty, else 0. ``advect_thickness`` uses only its negative part
    (outflow into open water; open water never feeds ice through transport)
    and ``spread_thickness`` only its positive part, as ``edge0_rate``.
    Edge N: 0 (closed).

    Parameters
    ----------
    area, volume, dvolume : ndarray (ncol, N)
    bins : ThicknessBins
    dt : float (s)

    Returns
    -------
    ndarray (ncol, N + 1)
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    dvolume = np.asarray(dvolume, dtype=np.float64)
    full = area > 0
    f = _safe_ratio(dvolume, area * dt)
    hm = _safe_ratio(volume, area)
    fL, fR = f[:, :-1], f[:, 1:]
    hL, hR = hm[:, :-1], hm[:, 1:]
    nL, nR = full[:, :-1], full[:, 1:]
    dh = hR - hL
    w = np.clip(_safe_ratio(bins.edges[1:-1] - hL, np.where(dh > 0, dh, 0.0)), 0.0, 1.0)
    w = np.where(dh > 0, w, 0.5)
    both = fL + w * (fR - fL)
    inner = np.where(nL & nR, both, np.where(nL, fL, np.where(nR, fR, 0.0)))
    edge0 = np.where(full[:, :1], f[:, :1], 0.0)
    edgeN = np.zeros_like(edge0)
    return np.concatenate([edge0, inner, edgeN], axis=1)


def _courant(face_rate, bins, dt):
    """Courant numbers on the N + 2 faces of the receiver-plus-bins grid.

    Edge 0 (the face between the receiver and bin 0) takes only the outflow
    part min(rate_0, 0), so a positive or +inf edge-0 rate gives Courant 0."""
    face_rate = np.asarray(face_rate, dtype=np.float64)
    n = bins.n
    scale = dt / bins.ds
    zero = np.zeros_like(face_rate[:, :1])
    c1 = np.minimum(face_rate[:, :1], 0.0) * (bins.ds_dh(bins.edges[0]) * scale)
    ci = face_rate[:, 1:n] * (bins.ds_dh(bins.edges[1:n]) * scale)
    return np.concatenate([zero, c1, ci, zero], axis=1)


def substeps(courant):
    """Sub-steps that keep every cell's outflow fraction below 0.9.

    ``climt_fv.check_courant`` on a bounded axis needs, per cell,
    max(c_right, 0) + max(-c_left, 0) < 1 (two-sided drainage), not only
    |c| < 1; the drainage bound also bounds |c|."""
    drain = np.maximum(courant[:, 1:], 0.0) + np.maximum(-courant[:, :-1], 0.0)
    worst = float(drain.max()) if drain.size else 0.0
    return max(1, math.ceil(worst / _MAX_CELL_COURANT))


def advect_thickness(area, volume, face_rate, bins, dt):
    """Move area along h with the edge rates, carrying volume (climt-fv FFSL).

    Parameters
    ----------
    area, volume : ndarray (ncol, N)
        Not mutated.
    face_rate : ndarray (ncol, N + 1)
        Growth rate on edges 0..N (m s^-1). Only the negative part of the
        edge-0 rate is used (a positive or +inf edge-0 rate moves nothing),
        and edge N is closed whatever its value.
    bins : ThicknessBins
    dt : float (s)

    Returns
    -------
    area, volume : ndarray (ncol, N)
    opened : ndarray (ncol,)
        Area that crossed h = 0. The volume it carried is put back into bin 0,
        so Σ volume is unchanged and Σ area + opened is unchanged.
    """
    fv = _climt_fv()
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    ncol, n = area.shape
    grid = fv.CartesianGrid((n + 1,), (bins.ds,), (False,))
    courant = _courant(face_rate, bins, dt)
    nsub = substeps(courant)
    c_sub = courant / nsub

    # Volume in a bin without area cannot be carried; it stays where it is.
    stranded = np.where(area > 0, 0.0, volume)
    centres = bins.centres
    zero = np.zeros((ncol, 1))
    mass = np.concatenate([zero, area], axis=1)
    vol = np.concatenate([zero, np.where(area > 0, volume, 0.0)], axis=1)
    opened = np.zeros(ncol)
    returned = np.zeros(ncol)
    for _ in range(nsub):
        # receiver empty at entry, q = 0 there (ice at h = 0 has no thickness);
        # empty bins take their centre so stencils stay finite
        q = np.concatenate([zero, np.where(mass[:, 1:] > 0,
                                           _safe_ratio(vol[:, 1:], mass[:, 1:]),
                                           centres)], axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            m, q_new, _ = fv.ffsl_sweep(mass, q, grid, -1, courant=c_sub)
        vol = np.where(m > 0, m * np.where(m > 0, q_new, 0.0), 0.0)
        opened = opened + m[:, 0]
        returned = returned + vol[:, 0]
        mass = np.concatenate([zero, m[:, 1:]], axis=1)
        vol = np.concatenate([zero, vol[:, 1:]], axis=1)
    new_area = mass[:, 1:]
    bin0 = np.arange(n) == 0
    new_volume = vol[:, 1:] + stranded + np.where(bin0, returned[:, None], 0.0)
    return new_area, new_volume, opened


def rebin(area, volume, bins):
    """Move each bin whose mean thickness lies outside its range, whole, to the
    bin that contains its mean thickness (one pass; means above the top edge
    go to the last bin). Bins without area stay put.

    Returns ``(area, volume)``, each (ncol, N); inputs are not mutated.
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    ncol, n = area.shape
    hm = _safe_ratio(volume, area)
    target = np.clip(np.searchsorted(bins.edges, hm, side="right") - 1, 0, n - 1)
    target = np.where(area > 0, target, np.arange(n))
    rows = np.broadcast_to(np.arange(ncol)[:, None], (ncol, n))
    new_area = np.zeros_like(area)
    new_volume = np.zeros_like(volume)
    np.add.at(new_area, (rows, target), area)
    np.add.at(new_volume, (rows, target), volume)
    return new_area, new_volume


def step_thickness_space(area, volume, dvolume, bins, k2, dt, *, face_rate=None):
    """One step in thickness space: source, transport, mechanics, rebin.

    1. ``ValueError`` if any dvolume < -volume; then volume += dvolume exactly.
    2. Bins left with area > 0 and volume = 0 send their area to open water.
    3. ``advect_thickness`` with ``face_rate`` (default ``face_rates`` of the
       pre-source state); it uses the negative part of the edge-0 rate.
    4. ``spread_thickness`` with ``edge0_rate = face_rate[:, 0]``; it uses the
       positive part, so growth at h = 0 suppresses the mechanics' flux of
       area into open water (+inf closes it).
    5. ``rebin``.

    ``face_rate`` is (ncol, N + 1); its edge-0 value may be +inf (e.g. a
    rate eps / h evaluated at h = 0).

    Returns ``(area, volume, opened)``, ``opened`` the sum of the three routes
    to open water (2, 3 and 4).
    """
    area = np.asarray(area, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    dvolume = np.asarray(dvolume, dtype=np.float64)
    if np.any(dvolume < -volume):
        raise ValueError("step_thickness_space: dvolume < -volume removes more ice than exists")
    if face_rate is None:
        face_rate = face_rates(area, volume, dvolume, bins, dt)
    face_rate = np.asarray(face_rate, dtype=np.float64)
    v = volume + dvolume
    melted = (area > 0) & (v == 0)
    opened = np.where(melted, area, 0.0).sum(axis=1)
    a = np.where(melted, 0.0, area)
    a, v, o_adv = advect_thickness(a, v, face_rate, bins, dt)
    a, v, o_mech = spread_thickness(a, v, bins, k2, dt, edge0_rate=face_rate[:, 0])
    a, v = rebin(a, v, bins)
    return a, v, opened + o_adv + o_mech
