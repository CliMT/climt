"""Minor gases of a CORK table, at runtime amounts.

The longwave tables store O3, CH4 and N2O this way, the shortwave ones O3, O2
and CH4 (a table may also store CO2 so).

A table may store, apart from its main k (the air and, with their VMR axes, H2O
and CO2), the k-distribution of each minor gas on its own, without H2O or CO2
axes. The main k of a longwave table may have no axis either, and may be zero:
on Titan CH4 varies in nitrogen, without water.

    minor_k_coefficients   (nminor, nband, ngpt, nT, nP)  m^2 per kg of the gas,
                           each gas's own sorted k read at the table's g nodes
    minor_gas_band_mask    (nminor, nband)  1 where the gas is stored
    minor_gas_names        global attribute, e.g. "O3,CH4,N2O"

At runtime each gas's optical depth per g-point is k(T, ln p) times its mass
path in the layer (from ``mole_fraction_of_<gas>_in_air`` and the molar mass of
the planet's dry air, ``mass_ratio``), and it is combined
with the band's optical depth by random overlap with resorting and rebinning
(the overlap SOCRATES uses; Amundsen et al. 2017, A&A 598, A97): in each layer
the n x n sums tau_main(j) + tau_gas(s), with weights w_j w_s, are sorted and
averaged back onto the main g-intervals (the mean of the optical depth over
each interval's cumulative weight). The gases are added one after another, in
the table's order.

This assumes a minor gas's lines fall at random with respect to the main k's
(H2O's and CO2's) within a band. Against line-by-line (``scripts/experiments/spectral/
kfit_overlap.py``), on two Earth columns with the 14 x 3 layout, it gives the
OLR within 0.8 W m^-2 and every gas's forcing within 0.3; adding each gas's
own k at the same g (strong lines on strong lines) was 3-5 W m^-2 too
transparent, the gas's mean over each main g-interval 12-14 too opaque.

Rebinning averages the optical depth over each main g-interval, so with few
g-points a gas with strong, narrow lines absorbs too much extra when its amount
grows: in 3250-7700 cm^-1 with 6 g-points, doubling CO2 added 2.4 W m^-2 of
absorbed sunlight instead of 1.2 (0.9 with 32;
``scripts/experiments/spectral/sw_co2_band.py``). So the Earth tables give CO2 an
axis of the main k.

With every minor gas at zero the result is the main optical depth exactly, so
a table with these gases gives the fluxes of one without.

The functions take the array module ``xp`` (numpy or jax.numpy) and use
only operations both have, so the NumPy and JAX paths share them.
"""
import numpy as np

from ..common import HAS_NUMBA, molar_mass_ratio, njit, prange

if HAS_NUMBA:
    from numba import config as _numba_config

# Table gas name -> state quantity (mole fraction in air). The one list of the
# gases a table may store apart: the table builder reads it here.
MINOR_GAS_STATE_NAME = {
    "CO2": "mole_fraction_of_carbon_dioxide_in_air",
    "O3": "mole_fraction_of_ozone_in_air",
    "O2": "mole_fraction_of_oxygen_in_air",
    "CH4": "mole_fraction_of_methane_in_air",
    "N2O": "mole_fraction_of_nitrous_oxide_in_air",
}


def minor_gas_names(table):
    """The table's minor gases (list of names), [] if it has none."""
    if "minor_k_coefficients" not in table:
        return []
    raw = table.get("minor_gas_names")
    names = [s.strip() for s in str(raw).split(",") if s.strip()]
    n = np.asarray(table["minor_k_coefficients"]).shape[0]
    if len(names) != n:
        raise ValueError(f"minor_gas_names {raw!r} does not name the {n} gases of "
                         "minor_k_coefficients")
    for g in names:
        if g not in MINOR_GAS_STATE_NAME:
            raise ValueError(f"minor gas {g!r} is not one of {sorted(MINOR_GAS_STATE_NAME)}")
    return names


def mass_ratio(gas):
    """M_gas / M_dry_air on the present planet: mole fraction -> mass mixing ratio.

    The registry is read here, so call this at each step, as gravity is read.
    Where the gas is itself much of the air (CH4 on Titan), the dry air of the
    planet's profile stands for a mixture with a fixed amount of it: at another
    amount the mass is off by the ratio of the mean molar masses (1.6 % at 1.4 %
    CH4, with a profile for 5 %)."""
    return molar_mass_ratio(gas.lower())


def mass_mixing_ratios(xp, state, gases, nlev):
    """(nminor, nlev, ncol) kg per kg of air, from the mole fractions a CORK
    component reads as ``minor_<gas>``."""
    return xp.stack([xp.asarray(state[f"minor_{gas}"]).reshape(nlev, -1) * mass_ratio(gas)
                     for gas in gases])


def band_mask(table):
    """(nminor, nband) bool, as a NumPy array (static: it picks the work)."""
    k = np.asarray(table["minor_k_coefficients"])
    if "minor_gas_band_mask" in table:
        return np.asarray(table["minor_gas_band_mask"]).astype(bool)
    return k.reshape(k.shape[0], k.shape[1], -1).max(axis=-1) > 0.0


def table_arrays(xp, table):
    """``minor_gas_tau``'s ``table_arrays`` for a loaded table, or None if it
    has no minor gases. k and its grids are ``xp`` arrays; the weights and
    band mask are NumPy: they are static."""
    names = minor_gas_names(table)
    if not names:
        return None
    return dict(
        minor_k=xp.asarray(table["minor_k_coefficients"], dtype=xp.float64),
        T_grid=xp.asarray(table["temperature_grid"], dtype=xp.float64),
        p_grid_log=xp.asarray(table["pressure_grid_log"], dtype=xp.float64),
        weights=np.asarray(table["gpoint_weights"], dtype=np.float64),
        mask=band_mask(table),
    )


def _bracket(xp, grid, v):
    n = grid.shape[0]
    i = xp.clip(xp.searchsorted(grid, v) - 1, 0, n - 2)
    lo = grid[i]
    f = xp.clip((v - lo) / (grid[i + 1] - lo), 0.0, 1.0)
    return i, f


def interpolate_minor_k(xp, k, T_grid, p_grid_log, T, log_p, log_tp):
    """k (nminor, nband, ngpt, nT, nP) at (T, ln p) (nlev, ncol) ->
    (nminor, nband, ngpt, nlev, ncol). ln k bilinear where the four corners
    are > 0 and ``log_tp``; linear in k otherwise (the main table's rule)."""
    iT, fT = _bracket(xp, T_grid, T)
    iP, fP = _bracket(xp, p_grid_log, log_p)
    v00, v10 = k[:, :, :, iT, iP], k[:, :, :, iT + 1, iP]
    v01, v11 = k[:, :, :, iT, iP + 1], k[:, :, :, iT + 1, iP + 1]
    a00, a10 = (1 - fT) * (1 - fP), fT * (1 - fP)
    a01, a11 = (1 - fT) * fP, fT * fP
    lin = v00 * a00 + v10 * a10 + v01 * a01 + v11 * a11
    if not log_tp:
        return lin
    pos = (v00 > 0) & (v10 > 0) & (v01 > 0) & (v11 > 0)

    def lg(v):
        return xp.log(xp.where(pos, v, 1.0))
    geo = xp.exp(lg(v00) * a00 + lg(v10) * a10 + lg(v01) * a01 + lg(v11) * a11)
    return xp.where(pos, geo, lin)


def overlap_rorr(xp, tau_main, tau_gas, w):
    """Random overlap, resorted and rebinned onto the main g-intervals.

    tau_main, tau_gas: (ngpt, ...) one band's optical depths per g-point;
    w (ngpt,) the band's weights (NumPy: static). Returns (ngpt, ...).
    """
    n = tau_main.shape[0]
    w = np.asarray(w, dtype=np.float64)
    combo = (tau_main[:, None] + tau_gas[None, :]).reshape((n * n,) + tau_main.shape[1:])
    wc = np.outer(w, w).reshape(-1)
    order = xp.argsort(combo, axis=0)
    ks = xp.take_along_axis(combo, order, axis=0)
    wo = xp.asarray(wc)[order]
    hi = xp.cumsum(wo, axis=0)
    lo = hi - wo
    edges = np.concatenate(([0.0], np.cumsum(w)))
    out = []
    for j in range(n):
        ov = xp.clip(xp.minimum(hi, edges[j + 1]) - xp.maximum(lo, edges[j]), 0.0, None)
        out.append((ov * ks).sum(axis=0) / w[j])
    # Where the gas has no optical depth, keep the main g-points as they are:
    # the sort would otherwise reorder a layer whose k is not monotone in g.
    none = (tau_gas == 0.0).all(axis=0)
    return xp.where(none[None], tau_main, xp.stack(out, axis=0))


@njit(parallel=True)
def _overlap_rorr_kernel(tau, tau_gas, pair_band, w, edges):
    """``overlap_rorr`` for every stored (gas, band) pair, in place on NumPy arrays.

    tau (nband, ngpt, m); tau_gas (npair, ngpt, m) each pair's optical depth;
    pair_band (npair,) its band, pairs in the order they are added; w (nband,
    ngpt) and edges (nband, ngpt + 1) the weights and their cumulative sums.
    The same arithmetic as ``overlap_rorr``: the n x n sums sorted (insertion
    sort, n <= 8 in practice) and each spread over the main g-intervals it
    overlaps in cumulative weight; a point where a gas has no optical depth is
    left as it is. Parallel over blocks of points, scratch allocated per block.
    """
    nband, n, m = tau.shape
    npair = tau_gas.shape[0]
    block = 64
    nblock = (m + block - 1) // block
    for ib in prange(nblock):
        combo = np.empty(n * n)
        wc = np.empty(n * n)
        acc = np.empty(n)
        for i in range(ib * block, min(m, (ib + 1) * block)):
            for p in range(npair):
                b = pair_band[p]
                anygas = False
                for s in range(n):
                    if tau_gas[p, s, i] != 0.0:
                        anygas = True
                if not anygas:
                    continue
                # n x n sums, insertion-sorted by optical depth with their weights
                c = 0
                for j in range(n):
                    for s in range(n):
                        v = tau[b, j, i] + tau_gas[p, s, i]
                        ww = w[b, j] * w[b, s]
                        r = c
                        while r > 0 and combo[r - 1] > v:
                            combo[r] = combo[r - 1]
                            wc[r] = wc[r - 1]
                            r -= 1
                        combo[r] = v
                        wc[r] = ww
                        c += 1
                for j in range(n):
                    acc[j] = 0.0
                lo = 0.0
                jb = 0
                for r in range(n * n):
                    hi = lo + wc[r]
                    while jb < n - 1 and edges[b, jb + 1] <= lo:
                        jb += 1
                    j = jb
                    while j < n and edges[b, j] < hi:
                        ov = min(hi, edges[b, j + 1]) - max(lo, edges[b, j])
                        if ov > 0.0:
                            acc[j] += ov * combo[r]
                        j += 1
                    lo = hi
                for j in range(n):
                    tau[b, j, i] = acc[j] / w[b, j]


def _use_kernel(xp):
    return xp is np and HAS_NUMBA and not _numba_config.DISABLE_JIT


def add_minor_gases(xp, tau, k_pairs, gas_mass, weights, pairs):
    """tau (nband, ngpt, nlev, ncol) with the minor gases added.

    pairs: [(gas index, band), ...] (NumPy, static), the stored ones, by band
    and then in the table's gas order; k_pairs (npair, ngpt, nlev, ncol) m^2 per
    kg of gas at the layers; gas_mass (nminor, nlev, ncol) kg m^-2 of each gas
    in each layer; weights (nband, ngpt) (NumPy).
    """
    weights = np.asarray(weights, dtype=np.float64)
    ig = np.array([p[0] for p in pairs])
    tau_gas = k_pairs * gas_mass[ig][:, None]                 # (npair, ngpt, nlev, ncol)
    if _use_kernel(xp):
        shape = tau.shape
        out = np.array(tau, dtype=np.float64, order="C").reshape(shape[0], shape[1], -1)
        edges = np.concatenate((np.zeros((weights.shape[0], 1)), np.cumsum(weights, axis=1)), axis=1)
        _overlap_rorr_kernel(out, np.ascontiguousarray(tau_gas, dtype=np.float64).reshape(
            len(pairs), shape[1], -1), np.array([p[1] for p in pairs], dtype=np.int64),
            weights, edges)
        return out.reshape(shape)
    bands = [tau[b] for b in range(tau.shape[0])]
    for ip, (_, b) in enumerate(pairs):
        bands[b] = overlap_rorr(xp, bands[b], tau_gas[ip], weights[b])
    return xp.stack(bands, axis=0)


def stored_pairs(mask):
    """[(gas index, band), ...] where ``mask`` (nminor, nband) is set: by band,
    then in the table's gas order (the order the gases are added in)."""
    mask = np.asarray(mask, dtype=bool)
    return [(ig, b) for b in range(mask.shape[1]) for ig in range(mask.shape[0]) if mask[ig, b]]


def minor_gas_tau(xp, table_arrays, tau, T, log_p, mmr, dmass, log_tp):
    """The whole step: interpolate, scale by each gas's mass path, overlap.

    table_arrays: the function ``table_arrays``'s dict, with ``minor_k`` (nminor, nband, ngpt, nT, nP),
    ``T_grid``, ``p_grid_log`` (xp arrays), ``weights`` (nband, ngpt) and
    ``mask`` (nminor, nband) (NumPy).
    mmr (nminor, nlev, ncol) kg of each gas per kg of air (mole fraction times
    ``mass_ratio``); dmass (nlev, ncol) air mass per layer, kg m^-2.
    """
    pairs = stored_pairs(table_arrays["mask"])
    if not pairs:
        return tau
    ig = np.array([p[0] for p in pairs])
    ib = np.array([p[1] for p in pairs])
    k_sel = table_arrays["minor_k"][ig, ib][None]          # (1, npair, ngpt, nT, nP)
    k = interpolate_minor_k(xp, k_sel, table_arrays["T_grid"],
                            table_arrays["p_grid_log"], T, log_p, log_tp)[0]
    return add_minor_gases(xp, tau, k, mmr * dmass[None], table_arrays["weights"], pairs)
