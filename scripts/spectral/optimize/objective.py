"""A layout's net-flux error in units of its tolerance, so that 1 is just
acceptable.

The error of one column becomes a vector of components in up to six groups:

- ``top``, ``surface``: error of the base state's net flux at the first and
  last interface;
- ``forcing``: for every other gas state, the error of (state minus base) at those
  two interfaces, against the larger of ``forcing_W_m2`` and
  ``forcing_fraction`` of the line-by-line forcing;
- ``heating below``, ``heating above``: error of the base state's heating rate,
  K/day, averaged over at most ``HEATING_GROUPS`` mass-weighted groups of layers
  on each side of a split pressure. The top layer is left out;
- ``clouds``: error of the net flux under every cloud at those two interfaces.

A layout's score is the mean over the groups of the RMS over columns and
components. A group that the columns cannot have (no gas perturbed; no layer on
that side; no clouds) is left out.
"""
from __future__ import annotations

import numpy as np

GROUPS = ("top", "surface", "forcing", "heating below", "heating above", "clouds")
HEATING_GROUPS = 4                  # at most, on each side of the split
SPLIT_PA = 1e4                      # split between below and above on Earth-like columns
EARTH_LIKE_PA = (5e4, 1.5e5)        # surface pressures of those
SECONDS_PER_DAY = 86400.0


def _sides(profile) -> tuple[np.ndarray, np.ndarray]:
    """Layers below and above the split, without the top layer. The split is
    100 hPa, or the coldest layer of a column unlike Earth's in pressure (that
    layer counts as below). Of several equally cold layers, the one at the
    highest pressure is taken: the tropopause of an isothermal stratosphere."""
    lo, hi = EARTH_LIKE_PA
    split = (SPLIT_PA if lo <= profile.p_int[-1] <= hi
             else profile.p_mid[profile.T_mid == profile.T_mid.min()].max())
    layers = np.arange(1, profile.p_mid.size)
    below = profile.p_mid[layers] >= split
    return layers[below], layers[~below]


def _heating(error, profile, layers, ngroup) -> np.ndarray:
    """Heating-rate error, K/day, of ``ngroup`` groups of the adjacent
    ``layers``, from net-flux error (..., interface), up minus down."""
    groups = np.array_split(layers, ngroup)
    top = np.array([g[0] for g in groups])
    bottom = np.array([g[-1] + 1 for g in groups])
    mass = (profile.p_int[bottom] - profile.p_int[top]) / profile.gravity
    return ((error[..., bottom] - error[..., top])
            * (SECONDS_PER_DAY / (profile.heat_capacity * mass)))


def scaled_errors(error, lbl, profiles, settings) -> tuple[np.ndarray, dict[str, slice]]:
    """Errors (..., column, state, interface) in units of their tolerances,
    (..., column, component), linear in ``error``, and the components of each
    group. ``lbl`` (column, state, interface) sets the forcing tolerances. The
    states are those of ``profiles.state_names``: the base one first, the clouds
    last. Interfaces run from the top down, and only those of a column's own
    profile are read."""
    ncols = len(profiles), error.shape[-3], lbl.shape[0]
    if len(set(ncols)) > 1:
        raise ValueError("give one profile per column: {} profiles, {} columns of errors, {} of "
                         "line-by-line fluxes".format(*ncols))
    tol = settings.tolerances
    sides = [_sides(p) for p in profiles]
    ngas = error.shape[-2] - len(settings.clouds)       # the states without a cloud
    ngroups = [min(HEATING_GROUPS, *(len(s[k]) for s in sides)) for k in (0, 1)]
    out = []
    for c, profile in enumerate(profiles):
        ends = [0, profile.p_int.size - 1]
        e = error[..., c, :, :]
        at_ends = e[..., ends]                          # (..., state, 2)
        forcing = at_ends[..., 1:ngas, :] - at_ends[..., :1, :]
        line = lbl[c][:ngas, ends]
        floor = np.maximum(tol["forcing_W_m2"],
                           tol["forcing_fraction"] * np.abs(line[1:] - line[:1]))
        forcing = (forcing / floor).reshape(forcing.shape[:-2] + (floor.size,))
        clouds = at_ends[..., ngas:, :] / tol["cloudy_flux_W_m2"]
        clouds = clouds.reshape(clouds.shape[:-2] + (2 * len(settings.clouds),))
        heating = [_heating(e[..., 0, :], profile, side, n) / tol["heating_K_day"]
                   for side, n in zip(sides[c], ngroups) if n]
        out.append(np.concatenate(
            [at_ends[..., 0, :] / tol["flux_W_m2"], forcing, *heating, clouds], axis=-1))

    sizes = (1, 1, 2 * (ngas - 1), *ngroups, 2 * len(settings.clouds))
    slices, first = {}, 0
    for name, size in zip(GROUPS, sizes):
        if size:
            slices[name] = slice(first, first + size)
            first += size
    return np.stack(out, axis=-2), slices


def group_ratios(v, slices) -> dict[str, np.ndarray]:
    """RMS over columns and components of each group of ``scaled_errors``'
    (..., column, component)."""
    square = np.square(v).mean(axis=-2)
    return {name: np.sqrt(square[..., s].mean(axis=-1)) for name, s in slices.items()}


def mean_ratio(v, slices) -> np.ndarray:
    """Mean of ``group_ratios`` over the groups there are."""
    return sum(group_ratios(v, slices).values()) / len(slices)
