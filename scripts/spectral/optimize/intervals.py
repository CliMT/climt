"""Longwave error of every candidate band of a CORK table, against line-by-line.

Bands exchange no radiation, so a layout's net-flux error is the sum of its
bands' errors, column by column, gas state by gas state, interface by interface:

    error(layout) = sum over bands b of [F_b(correlated-k) - F_b(line-by-line)],

F_b being the net flux (up minus down) of band b. ``interval_errors`` computes
this for every interval between candidate edges and every quadrature;
``layout_error`` adds the rows a layout is made of. No layout has to be solved
again.

Both sides are solved by climt's two-stream (``lw_transport``) at the exact
state of each layer, so the error is that of the bands and g-points alone, not
of a table's (T, p, amount) grid. Line-by-line has the source
pi B(nu) dnu at each wavenumber. Correlated-k gives every g-point of a band the
sum of the same samples, as the runtime does with its Planck fraction, so a
grey band has no error.

In one band, the optical depth at each g-point starts as that of the sorted sum
of the axis gases and the background. The band's additive gases, each sorted
alone, are then mixed in by the runtime's own function (``add_minor_gases``:
random overlap, re-sorted and averaged back onto the g-points), one after
another in the order of ``additive_gases``. The result depends on that order, so
recipes.py stores the gases in the same one. The rule weights the g-points of
one quadrature, so it is applied to each quadrature apart.

The H2O continuum is added before the additive gases, as its band mean, when the
recipe decouples it, and otherwise goes into the sorted sum that holds the H2O
lines. It belongs to H2O: where H2O is an additive gas that a band does not
store, the continuum is left out too. It is computed at each state's own H2O
amount, which one k per kg of an additive gas cannot follow, so the settings do
not offer additive H2O with its continuum.

An additive gas is stored in an interval if removing it changes the
line-by-line net flux of that interval by more than ``drop_gas_below_W_m2`` at
some interface of some column and gas state. Each gas is judged alone, with all
the others present, and without clouds.

After the gas states come the clouds (clouds.py), one state each: the base
state's gases, already sorted and mixed, plus the cloud's optical depth.
"""
from __future__ import annotations

import multiprocessing
from dataclasses import dataclass

import numba
import numpy as np

from climt._components.cork.lw.kernels import lw_transport
from climt._components.cork.optics.minor_gases import add_minor_gases

from ..cork.k_distribution import g_quadrature, k_at_nodes
from ..cork.planck_fraction import planck_flux
from . import MAX_JOBS
from .clouds import BandAbsorption, band_absorption, cloud_paths
from .profiles import gas_states, state_names

Layout = tuple[tuple[int, int, int], ...]       # (first cell, end cell, quadrature) of each band


@dataclass
class IntervalTable:
    """Entry [i, j] is the band made of cells i to j - 1.

    Interfaces run from the top of the atmosphere down. Columns may differ in
    their number of layers: the last axis of ``error`` and ``lbl`` has the size
    of the longest column, and a shorter one is NaN after its surface. Take
    ``[..., :profile.p_int.size]`` of a column before using it.
    """
    edges_cm1: np.ndarray   # (n + 1,)
    error: np.ndarray       # W m-2, (n, n + 1, quadrature, column, state, interface); NaN if j <= i
    lbl: np.ndarray         # line-by-line net flux, W m-2, (column, state, interface); NaN as above
    stored: np.ndarray      # (n, n + 1, additive gas): is the gas in the band's k?
    states: list[str]       # profiles.state_names


@dataclass
class _Reference:
    """Line-by-line fluxes and sources of one column, summed over each cell."""
    source: np.ndarray      # pi B of each layer, W m-2, (layer, cell)
    surface: np.ndarray     # pi B of the surface, W m-2, (cell,)
    lbl: np.ndarray         # net flux, W m-2, (state, interface, cell)
    without: np.ndarray     # the gas states with one gas removed, (additive gas, state, interface, cell)
    clouds: np.ndarray      # condensate, kg m-2, (cloud, spectrum, layer)


@dataclass
class Column:
    """One column made ready for ``interval_error``."""
    reference: _Reference
    air_mass: np.ndarray                    # kg m-2, (layer,)
    cells: list[np.ndarray]                 # sorted absorption of each cell, (part, layer, rank)
    main: list[int]                         # the part that is each gas state's main sum
    additive: list[list[tuple[int, float]]]     # per gas state and gas: (part, multiplier)
    continuum: list[np.ndarray | None]      # per gas state: decoupled continuum, sum over (layer, cell)
    continuum_gas: int | None               # additive gas the decoupled continuum belongs to
    width: np.ndarray                       # wavenumbers in each cell
    nodes: np.ndarray                       # g-points of all quadratures in a row
    rules: list[tuple[slice, np.ndarray]]   # per quadrature: its nodes, their weights
    cloud_k: BandAbsorption                 # band-mean absorption of the clouds' spectra


def additive_gases(settings, axis_set) -> tuple[str, ...]:
    """The runtime gases that are not axes, in the order of ``stored``, which is
    the order they are mixed and written in."""
    return tuple(g for g in settings.runtime_gases if g not in axis_set)


def net_flux(tau, source, surface_source) -> np.ndarray:
    """Net flux (up minus down), W m-2, on the interfaces of m independent
    spectral points: ``tau`` and ``source`` (layer, m), ``surface_source`` (m,)
    -> (layer + 1, m). Top of the atmosphere first; the surface is black."""
    nlay, m = tau.shape

    def surface_first(x):       # one band of one g-point per spectral point
        return np.ascontiguousarray(np.broadcast_to(x, (nlay, m))[::-1].T).reshape(m, 1, nlay, 1)

    surface = np.array(np.broadcast_to(surface_source, m), dtype=float).reshape(m, 1, 1)
    one = np.ones((m, 1))
    up, down, _, _ = lw_transport(None, None, surface_first(tau), surface_first(source), surface,
                                  one, one, None)
    return (up - down)[:, ::-1, 0].T


def cell_slices(nu, edges_cm1) -> np.ndarray:
    """Index of the first wavenumber of each cell, and the end of the last. A
    cell holds lo <= nu < hi, as the builder's bands do."""
    starts = np.searchsorted(nu, np.asarray(edges_cm1, dtype=float), side="left")
    for a, b, lo, hi in zip(starts[:-1], starts[1:], edges_cm1[:-1], edges_cm1[1:]):
        if a >= b:
            raise ValueError(f"no wavenumber between the edges {lo:.10g} and {hi:.10g} cm-1")
    return starts


def _cell_sums(x, starts) -> np.ndarray:
    return np.add.reduceat(x[..., :starts[-1]], starts[:-1], axis=-1)


class _Continuum:
    """H2O continuum absorption at each multiplier, computed once."""

    def __init__(self, absorption):
        self.absorption, self.seen = absorption, {}
        self.present = absorption.h2o_vmr is not None

    def __call__(self, multipliers) -> np.ndarray:
        m = multipliers.get("H2O", 1.0)
        if m not in self.seen:
            self.seen[m] = self.absorption.h2o_continuum(m)
        return self.seen[m]


def _reference(profile, absorption, settings, axis_set, starts, spectra, removals=True) -> _Reference:
    nu = absorption.nu
    dnu = (nu[-1] - nu[0]) / max(nu.size - 1, 1)
    source = planck_flux(nu, profile.T_mid[:, None]) * dnu
    surface = planck_flux(nu, profile.T_surface) * dnu
    continuum = _Continuum(absorption)

    def gas_tau(multipliers):
        k = absorption.lines(multipliers)
        if continuum.present:
            k += continuum(multipliers)
        return k * absorption.air_mass[:, None]

    def flux(tau):
        return _cell_sums(net_flux(tau, source, surface), starts)

    states = list(gas_states(settings).values())
    lbl = [flux(gas_tau(m)) for m in states]
    clouds = cloud_paths(profile, settings)
    if len(clouds):
        base, k = gas_tau(states[0]), np.array([s.at(nu) for s in spectra])
        lbl += [flux(base + path.T @ k) for path in clouds]
    gases = additive_gases(settings, axis_set) if removals else ()
    without = np.empty((len(gases), len(states)) + lbl[0].shape)
    for a, g in enumerate(gases):
        for s, m in enumerate(states):
            without[a, s] = lbl[s] if m.get(g) == 0 else flux(gas_tau({**m, g: 0.0}))
    return _Reference(_cell_sums(source, starts), _cell_sums(surface, starts), np.array(lbl), without,
                      clouds)


def _column(reference, absorption, settings, axis_set, starts, cloud_k) -> Column:
    """Sort each cell's absorption: one part per main sum that the states need,
    and one per additive gas (per amount for H2O with its continuum)."""
    gases = additive_gases(settings, axis_set)
    states = list(gas_states(settings).values())
    continuum = _Continuum(absorption)
    in_sum = continuum.present and not settings.decouple_continuum
    parts, index = [], {}

    def part(key, make):
        if key not in index:
            index[key] = len(parts)
            parts.append(make())
        return index[key]

    def main_sum(m):
        k = absorption.lines({**dict.fromkeys(gases, 0.0), **{g: m.get(g, 1.0) for g in axis_set}})
        return k + continuum(m) if in_sum and "H2O" in axis_set else k

    def additive(g, m):
        x, k = m.get(g, 1.0), absorption.gas[g]
        if g == "H2O" and in_sum:
            return part((g, x), lambda: x * k.astype(float) + continuum(m)), 1.0
        return part((g,), lambda: k.astype(float)), x

    main = [part(("main",) + tuple(m.get(g, 1.0) for g in axis_set), lambda m=m: main_sum(m))
            for m in states]
    minor = [[additive(g, m) for g in gases] for m in states]
    decoupled = continuum.present and settings.decouple_continuum
    nodes, weights = zip(*(g_quadrature(*q) for q in settings.quadratures))
    ends = np.cumsum([len(w) for w in weights])
    cells = [np.sort(np.stack([k[:, a:b] for k in parts]), axis=-1)
             for a, b in zip(starts[:-1], starts[1:])]
    return Column(
        reference=reference, air_mass=absorption.air_mass, cells=cells, main=main, additive=minor,
        continuum=[_cell_sums(continuum(m), starts) if decoupled else None for m in states],
        continuum_gas=gases.index("H2O") if decoupled and "H2O" in gases else None,
        width=np.diff(starts), nodes=np.concatenate(nodes),
        rules=[(slice(end - len(w), end), w) for end, w in zip(ends, weights)], cloud_k=cloud_k)


def prepare_column(profile, absorption, settings, axis_set, edges_cm1, removals=True,
                   cloud_k=None) -> Column:
    """Everything ``interval_error`` needs of one column cut at ``edges_cm1``.
    Without ``removals`` there is nothing for ``gas_changes``, and no
    line-by-line run without each additive gas. ``cloud_k``: the settings'
    ``band_absorption`` on these edges, if several columns share it."""
    starts = cell_slices(absorption.nu, edges_cm1)
    if cloud_k is None:
        cloud_k = band_absorption(settings, edges_cm1)
    return _column(_reference(profile, absorption, settings, axis_set, starts, cloud_k.spectra,
                              removals),
                   absorption, settings, axis_set, starts, cloud_k)


def merge_sorted(*pieces) -> np.ndarray:
    """Join pieces that are each sorted on the last axis. The stable sort finds
    the sorted runs and merges them, so two pieces cost one pass."""
    if len(pieces) == 1:
        return pieces[0]
    k = np.concatenate(pieces, axis=-1)
    k.sort(axis=-1, kind="stable")
    return k


def gas_changes(column: Column, first: int, end: int) -> np.ndarray:
    """What removing each additive gas does to the line-by-line net flux of
    cells ``first`` to ``end`` - 1: the largest change over gas states and
    interfaces, W m-2, (additive gas,). The column must have been prepared with
    ``removals``."""
    if len(column.reference.without) != len(column.additive[0]):
        raise ValueError("the column was prepared with removals=False: it has no fluxes without "
                         "each additive gas")
    return _changes(column.reference, first, end)


def _changes(ref: _Reference, first: int, end: int) -> np.ndarray:
    clear = ref.lbl[:ref.without.shape[1], :, first:end]
    d = ref.without[..., first:end].sum(-1) - clear.sum(-1)
    return np.abs(d).max(axis=(1, 2))


def _mix(column: Column, tau, at_g, used) -> np.ndarray:
    """``tau`` (g-point, layer, state) with the additive gases ``used`` mixed in.
    ``at_g`` (part, layer, g-point): every part's k."""
    k = np.stack([at_g[[parts[a][0] for parts in column.additive]] for a in used])
    k = np.ascontiguousarray(k.transpose(0, 3, 2, 1))       # (gas, g-point, layer, state)
    mass = np.array([[parts[a][1] for parts in column.additive] for a in used])
    mass = mass[:, None] * column.air_mass[:, None]         # (gas, layer, state)
    pairs = [(gas, 0) for gas in range(len(used))]          # all in band 0
    return np.concatenate([add_minor_gases(np, tau[None, g], k[:, g], mass, w[None], pairs)[0]
                           for g, w in column.rules])


def interval_error(column: Column, first: int, end: int, stored=None, sorted_k=None) -> np.ndarray:
    """Net-flux error, W m-2, of the band made of cells ``first`` to ``end`` - 1:
    (quadrature, state, interface), top of the atmosphere first.

    ``stored`` (additive gas,): which additive gases the band has (default: all).
    ``sorted_k``: ``merge_sorted`` of those cells, if the caller has it already.
    """
    here = slice(first, end)
    if sorted_k is None:
        sorted_k = merge_sorted(*column.cells[here])
    at_g = k_at_nodes(sorted_k, column.nodes)               # (part, layer, g-point)
    k = at_g[column.main]                                   # (state, layer, g-point), a copy
    for s, continuum in enumerate(column.continuum):
        if continuum is not None and (
                stored is None or column.continuum_gas is None or stored[column.continuum_gas]):
            k[s] += (continuum[:, here].sum(-1) / column.width[here].sum())[:, None]
    tau = (k * column.air_mass[:, None]).transpose(2, 1, 0)         # (g-point, layer, state)
    used = [a for a in range(len(column.additive[0])) if stored is None or stored[a]]
    if used:
        tau = _mix(column, tau, at_g, used)
    clouds = column.reference.clouds
    if len(clouds):             # the same at every g-point, over the base state's gases
        cloud = np.einsum("s,csl->lc", column.cloud_k(first, end), clouds)
        tau = np.concatenate([tau, tau[..., :1] + cloud], axis=-1)
    ng, nlay, nstate = tau.shape
    ref = column.reference
    f = net_flux(tau.transpose(1, 0, 2).reshape(nlay, ng * nstate),
                 ref.source[:, here].sum(-1)[:, None], ref.surface[here].sum())
    f = f.reshape(nlay + 1, ng, nstate)
    f = np.stack([np.einsum("igs,g->si", f[:, g], w) for g, w in column.rules])
    return f - ref.lbl[..., here].sum(-1)


def _reference_job(job) -> _Reference:
    return _reference(*job)


def _errors_job(job) -> np.ndarray:
    """Errors of every interval of one column, in the order of ``interval_cells``."""
    *inputs, stored = job
    column = _column(*inputs)
    out = []
    for i, k in enumerate(column.cells):
        for j in range(i + 1, len(column.cells) + 1):
            if j > i + 1:
                k = merge_sorted(k, column.cells[j - 1])
            out.append(interval_error(column, i, j, stored[i, j], k))
    return np.array(out)


def interval_cells(n: int) -> tuple[np.ndarray, np.ndarray]:
    """First cell and end cell of every interval of ``n`` cells, row by row."""
    first, last = np.triu_indices(n)
    return first, last + 1


def check_inputs(profiles, absorptions, settings) -> None:
    """Raise unless each absorption is that of its profile, with the settings'
    runtime gases, and all are on one wavenumber grid."""
    if len(profiles) != len(absorptions) or not profiles:
        raise ValueError(f"{len(profiles)} profiles and {len(absorptions)} absorptions: give one "
                         "absorption per profile, and at least one")
    for p, a in zip(profiles, absorptions):
        if not (np.array_equal(p.T_mid, a.T) and np.array_equal(p.p_mid, a.p)):
            raise ValueError(f"profile {p.name}: its absorption is that of another column")
        if not np.array_equal(a.air_mass, np.diff(p.p_int) / p.gravity):
            raise ValueError(f"profile {p.name}: its absorption has another air mass (other "
                             "interface pressures or gravity)")
        if set(a.gas) != set(settings.runtime_gases):
            raise ValueError(f"profile {p.name}: its absorption has the runtime gases "
                             f"{', '.join(a.gas) or 'none'}, the settings "
                             f"{', '.join(settings.runtime_gases) or 'none'}")
        if not np.array_equal(a.nu, absorptions[0].nu):
            raise ValueError(f"profile {p.name}: its absorption is on another wavenumber grid")


def interval_errors(profiles, absorptions, settings, axis_set, edges_cm1, jobs,
                    stored=None) -> IntervalTable:
    """The error of every interval of ``edges_cm1``, with ``axis_set`` as the
    table's amount axes and the other runtime gases additive.

    ``stored`` (n, n + 1, additive gas): which gases each interval has, from the
    table of the columns that the search sees. Without it, it is decided from
    the columns given here.

    ``jobs`` processes (at most MAX_JOBS) take one column each, with one numba thread. With one
    job the work is done in this process, also with one thread.
    """
    if not 1 <= jobs <= MAX_JOBS:
        raise ValueError(f"jobs must be 1 to {MAX_JOBS}, got {jobs}")
    check_inputs(profiles, absorptions, settings)
    edges_cm1 = np.asarray(edges_cm1, dtype=float)
    starts = cell_slices(absorptions[0].nu, edges_cm1)
    cloud_k = band_absorption(settings, edges_cm1)
    n, axis_set = len(starts) - 1, tuple(axis_set)
    first, end = interval_cells(n)
    shape = (n, n + 1, len(additive_gases(settings, axis_set)))
    if stored is not None and np.shape(stored) != shape:
        raise ValueError(f"stored has shape {np.shape(stored)}, expected {shape}")

    if settings.clouds:         # here, once for all columns and processes
        for i, j in zip(first, end):
            cloud_k(i, j)

    def run(imap):
        fluxes = list(imap(_reference_job, ((p, a, settings, axis_set, starts, cloud_k.spectra,
                                             stored is None) for p, a in zip(profiles, absorptions))))
        if stored is None:
            has = np.zeros(shape, dtype=bool)
            for i, j in zip(first, end):
                change = np.max([_changes(r, i, j) for r in fluxes], axis=0)
                has[i, j] = change > settings.drop_gas_below_W_m2
        else:
            has = np.array(stored, dtype=bool)
        states = state_names(settings)
        size = max(p.p_int.size for p in profiles)
        lbl = np.full((len(profiles), len(states), size), np.nan)
        error = np.full((n, n + 1, len(settings.quadratures)) + lbl.shape, np.nan)
        columns = imap(_errors_job, ((r, a, settings, axis_set, starts, cloud_k, has)
                                     for r, a in zip(fluxes, absorptions)))
        for c, e in enumerate(columns):
            own = e.shape[-1]           # interfaces of this column
            error[:, :, :, c, :, :own][first, end] = e
            lbl[c, :, :own] = fluxes[c].lbl.sum(-1)
        return IntervalTable(edges_cm1=edges_cm1, error=error, lbl=lbl, stored=has, states=states)

    jobs = min(jobs, len(profiles))
    if jobs == 1:
        threads = numba.get_num_threads()
        numba.set_num_threads(1)
        try:
            return run(map)
        finally:
            numba.set_num_threads(threads)
    with multiprocessing.get_context("spawn").Pool(jobs, numba.set_num_threads, (1,)) as pool:
        return run(pool.imap)


def layout_error(table: IntervalTable, layout: Layout) -> np.ndarray:
    """Net-flux error of a layout, W m-2, (column, state, interface), NaN after the
    surface of a column shorter than the longest."""
    if not layout:
        raise ValueError("the layout has no band")
    n = table.error.shape[0]
    for i, j, _ in layout:
        if not 0 <= i < j <= n:
            raise ValueError(f"band from cell {i} to {j}: its first cell and end must satisfy "
                             f"0 <= first < end <= {n}")
    return sum(table.error[i, j, q] for i, j, q in layout)
