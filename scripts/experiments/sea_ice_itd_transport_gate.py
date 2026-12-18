"""Task 2 gate diagnostics for the sea-ice thickness transport (plan Decision log, 2026-12-18).

Runs the V1 and V2 test-mode problems with the pieces of ``step_thickness_space``
switched on and off, and computes the converged continuum solution of the V1
problem, to separate the transport scheme from the rest of the step.

    PYTHONPATH=. python scripts/experiments/sea_ice_itd_transport_gate.py v2 plan
    ... v1steady plan | v2 norebin | v2 moment | v1 plan | v1 moment | v1 continuum

``v1steady`` is the V1 gate as re-specified on 2026-12-18: start from the TW15 steady
state (area = ref, volume = ref * bin centres), dt = 0.01 to t = 40. ``v1`` starts from
the decay = 2 shape (the original V1, which no scheme can pass at t = 40).

Variants: ``plan`` is the step as planned (source, advect, spread with
``edge0_rate = face_rate[:, 0]``, rebin), i.e. ``step_thickness_space``. Since the
2026-12-18 rework spread_thickness runs the volume-diffusion scheme with the fitted edge-0
area flux, so the first Decision-log gate numbers for ``plan`` predate it. ``norebin`` drops
the rebin; ``moment`` replaces spread_thickness by the absorbing-edge area diffusion with
the exact moment flux of diffusion, -k2 (h g' - g) at each edge,
i.e. e_j F_j + k2 dt g(e_j) (diagnostic only: it has no positivity guarantee, and it
ignores the edge-0 growth rate). Each line also reports how many (step, bin) pairs
``rebin`` moved.
"""
import functools
import sys
import time

import numpy as np
from scipy.linalg import solve_banded

from climt._components.sea_ice_itd import transport as T
from climt._components.sea_ice_itd import mechanics as M
from climt._components.sea_ice_itd.bins import sinh_bins
from tests.sea_ice_itd_analytic import tw15_steady_bins, tw17_reference_bins

H0 = 0.04 / 1.5
K1, K2 = 0.048, 0.025
EPS = 1.849 * K2


@functools.lru_cache(maxsize=16)
def _area_inverse(edges_bytes, k2, dt):
    """Inverse of the absorbing-edge area system (the pre-2026-12-18 mechanics)."""
    from climt._core import solve_tridiagonal_batched
    edges = np.frombuffer(edges_bytes, dtype=np.float64)
    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])
    n = widths.shape[0]
    c0 = dt * k2 / (centres[0] - edges[0])
    ci = dt * k2 / np.diff(centres)
    diag = widths.copy()
    diag[0] += c0
    diag[1:] += ci
    diag[:-1] += ci
    lower, diag, upper = (np.broadcast_to(x, (n,) + x.shape) for x in (-ci, diag, -ci))
    return solve_tridiagonal_batched(lower, diag, upper, np.eye(n)).T


def spread_moment(area, volume, bins, k2, dt):
    edges = np.ascontiguousarray(bins.edges, dtype=np.float64)
    inv = _area_inverse(edges.tobytes(), float(k2), float(dt))
    c = bins.centres
    D = dt * k2
    g = area @ inv.T
    f0 = -D * g[:, :1] / (c[0] - edges[0])
    fi = -D * np.diff(g, axis=1) / np.diff(c)
    F = np.concatenate([f0, fi, 0 * f0], 1)
    w = (edges[1:-1] - c[:-1]) / np.diff(c)
    ge = g[:, :-1] + w * (g[:, 1:] - g[:, :-1])
    Fv = np.concatenate([0 * f0, edges[1:-1] * fi + D * ge, 0 * f0], 1)
    return area + F[:, :-1] - F[:, 1:], volume + Fv[:, :-1] - Fv[:, 1:], -F[:, 0]


REBIN_FIRED = [0]
NSUB = [0]          # sub-steps per advect call (the face rates are fixed in test mode)


def _count_rebin(a, v, b):
    """Number of bins whose mean thickness lies outside the bin (what rebin moves)."""
    hm = np.where(a > 0, v / np.where(a > 0, a, 1.0), b.centres)
    top = np.concatenate([b.edges[1:-1], [np.inf]])
    return int(((a > 0) & ((hm < b.edges[:-1]) | (hm >= top))).sum())


def step(a, v, dv, b, k2, dt, fr, variant):
    v = v + dv
    melted = (a > 0) & (v == 0)
    opened = np.where(melted, a, 0.0).sum(1)
    a = np.where(melted, 0.0, a)
    a, v, o = T.advect_thickness(a, v, fr, b, dt)
    if variant == "moment":
        a, v, o2 = spread_moment(a, v, b, k2, dt)
    else:
        a, v, o2 = M.spread_thickness(a, v, b, k2, dt, edge0_rate=fr[:, 0])
    if variant != "norebin":
        REBIN_FIRED[0] += _count_rebin(a, v, b)
        a, v = T.rebin(a, v, b)
    return a, v, opened + o + o2


def run(b, rate, k2, dt, nsteps, a, v, variant):
    a, v = a[None], v[None]
    with np.errstate(divide="ignore"):
        fr = rate(b.edges)[None]
    NSUB[0] = T.substeps(T._courant(fr, b, dt))
    opened = 0.0
    for _ in range(nsteps):
        hm = np.where(a > 0, v / np.where(a > 0, a, 1.0), b.centres)
        dv = np.maximum(-v, a * rate(hm) * dt)
        a, v, o = step(a, v, dv, b, k2, dt, fr, variant)
        opened += o[0]
    return a[0], v[0], opened


def v2(variant):
    for phi in (-0.4, 0.5):
        for n, ds in ((26, 0.25), (52, 0.125)):
            t0 = time.time()
            REBIN_FIRED[0] = 0
            b = sinh_bins(n, H0, ds)
            a0, v0 = tw17_reference_bins(b, phi, K2, 2.0, 0.0)
            a, _, o = run(b, lambda h: -phi + 0 * h, K2, 1 / 264, 264, a0, v0, variant)
            ref, _ = tw17_reference_bins(b, phi, K2, 2.0, 1.0)
            print(f"V2 {variant} phi={phi} N={n}: err {np.abs(a - ref).sum() / ref.sum():.4f} "
                  f"opened {o:.4f} (ref {1 - ref.sum():.4f}) rebin {REBIN_FIRED[0]} nsub {NSUB[0]} "
                  f"{time.time() - t0:.1f} s", flush=True)


def v1(variant, start="decay2"):
    for n, ds in ((26, 0.25), (52, 0.125)):
        t0 = time.time()
        REBIN_FIRED[0] = 0
        b = sinh_bins(n, H0, ds)
        ref = tw15_steady_bins(b, q=1.849, H=K2 / K1)
        if start == "steady":
            a0, v0 = ref, ref * b.centres
        else:
            a0, v0 = tw17_reference_bins(b, 0.0, K2, 2.0, 0.0)
        a, v, o = run(b, lambda h: EPS / h - K1, K2, 0.01, 4000, a0, v0, variant)
        print(f"V1 {start} {variant} N={n}: err {np.abs(a / a.sum() - ref).sum():.4f} "
              f"opened {o:.4f} mean h {v.sum() / a.sum():.4f} "
              f"(steady {(ref * b.centres).sum():.4f}) rebin {REBIN_FIRED[0]} "
              f"nsub {NSUB[0]} "
              f"{time.time() - t0:.1f} s", flush=True)


def v1_continuum(cells=6000, dt=0.01, length=12.0):
    """Scharfetter-Gummel finite volumes, implicit Euler, zero flux at both ends
    (h = 0 is an entrance boundary: Bessel dimension 1 + eps/k2 = 2.849 >= 2)."""
    dx = length / cells
    xf = np.arange(1, cells) * dx
    xc = (np.arange(cells) + 0.5) * dx
    pe = (EPS / xf - K1) * dx / K2
    bern = np.where(np.abs(pe) < 1e-8, 1 - pe / 2, pe / np.expm1(np.where(pe == 0, 1, pe)))
    bern_m = np.where(np.abs(pe) < 1e-8, 1 + pe / 2, -pe / np.expm1(-np.where(pe == 0, 1, pe)))
    cm, cp = K2 / dx * bern_m, K2 / dx * bern      # face flux = cm g_i - cp g_{i+1}
    diag = np.ones(cells)
    diag[:-1] += dt / dx * cm
    diag[1:] += dt / dx * cp
    up = np.concatenate([[0.0], -dt / dx * cp])
    lo = np.concatenate([-dt / dx * cm, [0.0]])
    ab = np.vstack([up, diag, lo])
    g = 4 * xc * np.exp(-2 * xc)
    t = 0.0
    for t_out in (20, 40, 60, 80, 120):
        while t < t_out - 1e-9:
            g = solve_banded((1, 1), ab, g)
            t += dt
        cum = np.concatenate([[0.0], np.cumsum(g * dx)])
        for n, ds in ((26, 0.25), (52, 0.125)):
            b = sinh_bins(n, H0, ds)
            area = np.diff(np.interp(np.minimum(b.edges, length), np.arange(cells + 1) * dx, cum))
            ref = tw15_steady_bins(b, q=1.849, H=K2 / K1)
            print(f"V1 continuum t={t_out} N={n}: err vs steady "
                  f"{np.abs(area / area.sum() - ref).sum():.4f}", flush=True)


if __name__ == "__main__":
    which, variant = sys.argv[1], sys.argv[2]
    if variant == "continuum":
        v1_continuum()
    else:
        {"v1": v1, "v2": v2,
         "v1steady": functools.partial(v1, start="steady")}[which](variant)
