"""From a recipe with an ``[optimize]`` section to its fronts of layouts.

``optimize`` reads the profiles, gets each column's line-by-line absorption and,
for each set of amount axes, finds candidate edges, computes the error of every
interval and searches: once with one g rule for all bands and once with g chosen
per band. The held-out columns are only evaluated: edges, gases stored per band,
layouts and the front itself come from the searched columns.

Everything the search needs is one vector of scaled errors per interval
(objective.py), which is linear in the flux errors. The absorption is freed
before the search, whose own arrays are the largest, and of the flux errors only
a single-precision copy of each interval stays. It goes to
``interval_table_<axis set>.npz`` with the other outputs, after every search, so
a run that fails leaves the last run's files.
"""
from __future__ import annotations

import csv
import dataclasses
import json
import time
import warnings
from contextlib import contextmanager
from pathlib import Path

import numpy as np

from . import MAX_JOBS, absorption
from .absorption import load_absorption, resolve_recipe
from .cells import candidate_edges
from .clouds import cloud_paths, load_spectra
from .cost import compute_cost, milliseconds, table_megabytes
from .intervals import additive_gases, interval_cells, interval_errors
from .objective import group_ratios, mean_ratio, scaled_errors
from .profiles import gas_states, load_profile, state_names
from .recipes import recipe_grid, tidy_edges, write_recipe
from .report import (Front, Point, Reference, axis_label, draw, held_out_warning, pick_spaced,
                     write_csv, write_markdown)
from .search import pareto, search_front
from .settings import OptimizeSettings, check_width


@contextmanager
def _stage(text: str):
    print(f"[optimize] {text} ...", flush=True)
    start = time.perf_counter()
    yield
    print(f"[optimize] {text}: {time.perf_counter() - start:.1f} s", flush=True)


# --- the reference scheme -------------------------------------------------------

@dataclasses.dataclass
class _Scheme:
    label: str
    flux: dict[str, np.ndarray]     # {profile name: net flux (state, interface)}
    clouds: bool                    # are the clouds among the states?


def load_scheme(path, profiles, states, clouds=()) -> _Scheme:
    """Another scheme's net fluxes, up minus down, W m-2, from an ``.npz`` with

    - ``net_flux`` (column, state, interface), top of the atmosphere first, NaN
      after the surface of a column shorter than the longest;
    - ``profile``, the columns' names (profile file names without ``.npz``);
    - ``state``, the states' names (profiles.state_names);
    - ``label``, the scheme's name for the report.

    Columns and states are matched by name; more than needed may be there. It
    must have every one of the gas ``states``, and all or none of the ``clouds``."""
    with np.load(path) as f:
        missing = [k for k in ("net_flux", "profile", "state", "label") if k not in f.files]
        if missing:
            raise ValueError(f"reference scheme {path} has no {', '.join(missing)}")
        flux = np.asarray(f["net_flux"], dtype=float)
        columns, labels = ([str(x) for x in np.atleast_1d(f[k])] for k in ("profile", "state"))
        label = str(f["label"])
    if flux.ndim != 3 or flux.shape[:2] != (len(columns), len(labels)):
        raise ValueError(f"reference scheme {path}: net_flux has shape {flux.shape}, expected "
                         f"({len(columns)} columns, {len(labels)} states, interfaces)")
    names, states = [p.name for p in profiles], list(states)
    has = [n for n in clouds if n in labels]
    if has and len(has) < len(clouds):
        raise ValueError(f"reference scheme {path} has the cloud states {', '.join(has)}, but not "
                         f"{', '.join(n for n in clouds if n not in has)}: give all or none")
    states += has
    for wanted, there, what in ((names, columns, "profile"), (states, labels, "state")):
        for n in wanted:
            if there.count(n) != 1:
                raise ValueError(f"reference scheme {path} has {what} {n!r} "
                                 f"{there.count(n)} times, expected once")
            if wanted.count(n) != 1:
                raise ValueError(f"two profiles are named {n!r}: a reference scheme is matched "
                                 "by name, so rename one file")
    out = {}
    for p in profiles:
        x, n = flux[columns.index(p.name)][[labels.index(s) for s in states]], p.p_int.size
        if x.shape[1] < n or not np.isfinite(x[:, :n]).all() or not np.isnan(x[:, n:]).all():
            raise ValueError(f"reference scheme {path}, profile {p.name!r}: every state needs "
                             f"{n} finite fluxes, and NaN after them")
        out[p.name] = x[:, :n]
    return _Scheme(label, out, bool(has))


def check_orientation(scheme, profiles, lbl, path) -> None:
    """Raise if the scheme's fluxes look reversed in the vertical or negated:
    either change brings them closer to line-by-line (RMS over all columns,
    of its states and interfaces) than they are as given. ``lbl`` is the
    line-by-line net flux of ``profiles``, (column, state, interface)."""
    pairs = []
    for c, p in enumerate(profiles):
        f = scheme.flux[p.name]
        pairs.append((f, lbl[c, :len(f), :p.p_int.size]))

    def rms(change):
        return np.sqrt(np.mean(np.concatenate([(change(f) - x).ravel() for f, x in pairs]) ** 2))

    reverse = "is reversed in the vertical"
    negate = "has the opposite sign"
    changes = {reverse: lambda f: f[:, ::-1], negate: lambda f: -f,
               f"{reverse} and {negate}": lambda f: -f[:, ::-1]}
    off = {name: rms(change) for name, change in changes.items()}
    best, given = min(off, key=off.get), rms(lambda f: f)
    if off[best] < given:
        raise ValueError(
            f"reference scheme {path}: net_flux probably {best}. It must be up minus down, top "
            f"of the atmosphere first. RMS difference from line-by-line: {given:.3g} W m-2 as "
            f"given, {off[best]:.3g} with that mistake undone.")


# --- one set of columns -----------------------------------------------------------

@dataclasses.dataclass
class _Scored:
    """Scaled errors of a set of columns, (..., column, component)."""
    v: np.ndarray                   # of every interval, (n, n + 1, quadrature, ...)
    slices: dict[str, slice]
    scheme: np.ndarray | None       # of the reference scheme
    scheme_slices: dict[str, slice] | None      # the groups it has: no clouds, if it has none


def _score(table, profiles, settings, scheme) -> _Scored:
    v, slices = scaled_errors(table.error, table.lbl, profiles, settings)
    if scheme is None:
        return _Scored(v, slices, None, None)
    error = np.full(table.lbl.shape, np.nan)
    for c, p in enumerate(profiles):
        f = scheme.flux[p.name]
        here = c, slice(len(f)), slice(p.p_int.size)
        error[here] = f - table.lbl[here]
    has = {g: s for g, s in slices.items() if g != "clouds" or scheme.clouds}
    return _Scored(v, slices, scaled_errors(error, table.lbl, profiles, settings)[0], has)


def _ratios(v, slices) -> tuple[dict[str, float], float]:
    return ({g: float(r) for g, r in group_ratios(v, slices).items()},
            float(mean_ratio(v, slices)))


@dataclasses.dataclass
class _Axes:
    """All the search and the report need for one set of amount axes."""
    axis_set: tuple[str, ...]
    edges: np.ndarray
    stored: np.ndarray              # decided on the searched columns
    searched: _Scored
    held_out: _Scored | None
    tables: list                    # searched, held-out: (float32 errors, line-by-line) or None


def _save(path, settings, axes: _Axes, profiles) -> None:
    """The flux errors of every interval, each once, in single precision.
    ``profiles``: the searched and the held-out ones."""
    axis_set, edges, stored, tables = axes.axis_set, axes.edges, axes.stored, axes.tables
    errors, lbl = tables[0]
    names = [np.array([p.name for p in ps], dtype=str) for ps in profiles]
    i, j = interval_cells(len(edges) - 1)
    arrays = {"error_search": errors, "lbl_search": lbl}
    if tables[1] is not None:
        arrays.update(error_held_out=tables[1][0], lbl_held_out=tables[1][1])
    np.savez(path, edges_cm1=np.asarray(edges, dtype=float), first_cell=i, end_cell=j,
             stored=stored[i, j], states=np.array(state_names(settings)),
             clouds=np.array([c.name for c in settings.clouds], dtype=str),
             separate_gases=np.array(additive_gases(settings, axis_set), dtype=str),
             quadratures=json.dumps(settings.quadratures), profiles_search=names[0],
             profiles_held_out=names[1], **arrays)


def _score_axes(recipe, settings, axis_set, columns, scheme, jobs) -> _Axes:
    """Candidate edges and every interval's errors. ``columns``: (profiles,
    absorptions) of the searched and of the held-out columns."""
    label = f"axes {axis_label(axis_set)}"
    edges = settings.candidate_edges_cm1
    if edges is None:
        with _stage(f"{label}: candidate edges from the searched columns"):
            edges = candidate_edges(*columns[0], settings, axis_set,
                                    (recipe.band_edges[0], recipe.band_edges[-1]))
    every = interval_cells(len(edges) - 1)
    stored, scored, tables = None, [], []
    for (profiles, absorptions), what in zip(columns, ("searched", "held-out")):
        if not profiles:
            scored.append(None)
            tables.append(None)
            continue
        with _stage(f"{label}: interval errors, {len(edges) - 1} cells, {len(profiles)} {what} "
                    "columns"):
            table = interval_errors(profiles, absorptions, settings, axis_set, edges, jobs,
                                    stored=stored)
            stored = table.stored
            scored.append(_score(table, profiles, settings, scheme))
            tables.append((table.error[every].astype(np.float32), table.lbl))
            del table               # its errors are the largest array here
    if scheme is not None:
        for (profiles, _), t in zip(columns, tables):
            if t:
                check_orientation(scheme, profiles, t[1], settings.reference_scheme)
    return _Axes(axis_set, edges, stored, *scored, tables)


# --- search and evaluation ----------------------------------------------------------

def _objective(scored: _Scored, layout, weight: float) -> float:
    """What the search minimises (search.py)."""
    bands = np.array([scored.v[b] for b in layout])
    return float(mean_ratio(bands.sum(0), scored.slices)
                 + weight * mean_ratio(bands, scored.slices).sum())


def _search(axes: _Axes, settings, per_band_g: bool) -> tuple[list, float]:
    """The best layout at every total number of g-points, and the largest
    relative change of its objective in the repeat at ``check_width``. The
    layouts are those of the settings' own width either way."""
    check = dataclasses.replace(settings, beam_width=check_width(settings.beam_width, per_band_g))
    best = []
    for s in (check, settings):
        found = search_front(axes.searched.v, axes.searched.slices, s, per_band_g, axes.edges)
        best.append({total: layouts[0] for total, layouts in found.items()})
    change = 0.0
    for total, layout in best[1].items():
        a, b = (_objective(axes.searched, x, settings.cancellation_weight)
                for x in (best[0][total], layout))
        if a != b:
            change = max(change, abs(a - b) / b if b else np.inf)
    return list(best[1].values()), change


def _point(recipe, settings, axes: _Axes, layout) -> Point:
    gpoints = [n for n, _ in settings.quadratures]
    gases = additive_gases(settings, axes.axis_set)

    def total(scored):
        return sum(scored.v[b] for b in layout)

    searched, held_out = axes.searched, axes.held_out
    judged = held_out or searched
    held = (None, None) if held_out is None else _ratios(total(held_out), held_out.slices)
    ratios, error = _ratios(total(searched), searched.slices)
    edges = [axes.edges[layout[0][0]], *(axes.edges[j] for _, j, _ in layout)]
    return Point(
        layout=layout, gpoints=sum(gpoints[q] for *_, q in layout),
        cost=compute_cost(layout, gpoints, axes.stored),
        ms_python=milliseconds(layout, gpoints, axes.stored, "python"),
        ms_numba=milliseconds(layout, gpoints, axes.stored, "numba"),
        megabytes=table_megabytes(recipe, layout, gpoints, axes.stored, axes.axis_set),
        edges_cm1=tidy_edges(edges, recipe_grid(recipe)),
        quadratures=[settings.quadratures[q] for *_, q in layout],
        stored=[tuple(g for g, s in zip(gases, axes.stored[i, j]) if s) for i, j, _ in layout],
        searched=ratios, error_searched=error, held_out=held[0], error_held_out=held[1],
        **({} if judged.scheme is None else dict(
            from_reference=float(mean_ratio(total(judged) - judged.scheme, judged.scheme_slices)),
            error_like_reference=float(mean_ratio(total(judged), judged.scheme_slices)))))


def _front(recipe, settings, axes: _Axes, per_band_g: bool) -> Front:
    layouts, change = _search(axes, settings, per_band_g)
    gpoints = [n for n, _ in settings.quadratures]
    found = [(compute_cost(x, gpoints, axes.stored),
              float(mean_ratio(sum(axes.searched.v[b] for b in x), axes.searched.slices)))
             for x in layouts]
    return Front(axes.axis_set, per_band_g,
                 [_point(recipe, settings, axes, layouts[k]) for k in pareto(found)], change)


def _reference(scheme, axes: _Axes) -> Reference:
    searched, held_out = (None if x is None else _ratios(x.scheme, x.scheme_slices)
                          for x in (axes.searched, axes.held_out))
    return Reference(scheme.label, *searched, *(held_out or (None, None)))


# --- recipes ------------------------------------------------------------------------

def _file_label(axis_set) -> str:
    return "_".join(axis_set) or "none"


def _remove_old_recipes(out_dir: Path) -> None:
    """Delete the recipes that the last run's front.csv lists, and nothing else."""
    old = out_dir / "front.csv"
    if old.exists():
        with open(old, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                name = Path(row.get("recipe path") or "").name
                if name:
                    (out_dir / "recipes" / name).unlink(missing_ok=True)


def _write_recipes(recipe, front: Front, axes: _Axes, out_dir: Path) -> None:
    """Recipes along a front with one g for all bands, where the format allows."""
    picked, reasons = pick_spaced([p.cost for p in front.points]), []
    for k in picked:
        p = front.points[k]
        name = f"recipes/{recipe.name}_{_file_label(axes.axis_set)}_{p.cost:.2f}.toml"
        try:
            write_recipe(recipe, p.layout, axes.edges, p.quadratures[0], axes.axis_set,
                         axes.stored, out_dir / name)
        except NotImplementedError as e:
            reasons.append(str(e))
        else:
            p.recipe = name
    if reasons:
        front.not_written = (f"recipes not written for {len(reasons)} of {len(picked)} layouts "
                             f"picked: {'; '.join(dict.fromkeys(reasons))}.")


# --- all of it ------------------------------------------------------------------------

def _check_grids(recipe, settings) -> None:
    for axis_set in settings.axis_sets:
        for gas in axis_set:
            if getattr(recipe, f"{gas.lower()}_vmr_grid") is None:
                raise ValueError(
                    f"recipe {recipe.path}: the amount axes {axis_label(axis_set)} need "
                    f"cork.{gas.lower()}_vmr_grid; give it, or leave the set out of "
                    "optimize.axis_sets")


def optimize(recipe, out_dir, jobs: int = MAX_JOBS) -> list[Front]:
    """Find the fronts of ``recipe`` (a ``CorkRecipe`` with ``[optimize]``) and
    write ``front.csv``, ``front.md``, ``front.png``, one interval table per axis
    set and the recipes to ``out_dir``. ``jobs`` processes compute the interval
    errors."""
    if not 1 <= jobs <= MAX_JOBS:
        raise ValueError(f"jobs must be 1 to {MAX_JOBS}, got {jobs}")
    settings = OptimizeSettings.from_recipe(recipe)
    _check_grids(recipe, settings)
    states = state_names(settings)
    groups = [[load_profile(p, settings.runtime_gases) for p in paths]
              for paths in (settings.profiles_search, settings.profiles_held_out)]
    everything = [p for ps in groups for p in ps]
    # wrong clouds are errors here, before any line-by-line work
    load_spectra(settings, recipe.band_edges[0], recipe.band_edges[-1])
    for p in everything:
        cloud_paths(p, settings)
    scheme = (None if settings.reference_scheme is None else
              load_scheme(settings.reference_scheme, everything, gas_states(settings),
                          [c.name for c in settings.clouds]))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"[optimize] {recipe.name}: {len(groups[0])} searched and {len(groups[1])} held-out "
          f"columns; states {', '.join(states)}; axis sets "
          + "; ".join(axis_label(a) for a in settings.axis_sets), flush=True)

    resolved, done, columns = resolve_recipe(recipe), 0, []
    for profiles in groups:
        absorptions = []
        for p in profiles:
            done += 1
            with _stage(f"absorption {done}/{len(everything)}, {p.name}"):
                absorptions.append(load_absorption(resolved, p, absorption.CACHE_DIR))
        columns.append((profiles, absorptions))
    all_axes = [_score_axes(recipe, settings, a, columns, scheme, jobs)
                for a in settings.axis_sets]
    del columns, absorptions

    fronts, messages, searched = [], [], []
    for axes in all_axes:
        for per_band_g in (False, True):
            kind = "g per band" if per_band_g else "one g"
            with _stage(f"axes {axis_label(axes.axis_set)}: search, {kind}, and its "
                        "convergence check"):
                front = _front(recipe, settings, axes, per_band_g)
            fronts.append(front)
            searched.append((front, axes))
            message = held_out_warning(front)
            if message:
                warnings.warn(message, stacklevel=2)
                messages.append(message)
    reference = None if scheme is None else _reference(scheme, all_axes[0])

    # Every output is replaced only now: a run that fails leaves those of the last
    # one. The recipes and front.csv, which lists them, are written back to back.
    for axes in all_axes:
        _save(out_dir / f"interval_table_{_file_label(axes.axis_set)}.npz", settings, axes, groups)
    _remove_old_recipes(out_dir)
    (out_dir / "recipes").mkdir(exist_ok=True)
    for front, axes in searched:
        if not front.per_band_g:
            _write_recipes(recipe, front, axes, out_dir)
            if front.not_written:
                messages.append(f"Axes {axis_label(axes.axis_set)}, one g for all bands: "
                                + front.not_written)
    write_csv(fronts, out_dir / "front.csv")
    write_markdown(fronts, reference, settings, recipe.name,
                   [[p.name for p in ps] for ps in groups], messages, out_dir / "front.md")
    draw(fronts, reference, out_dir / "front.png")
    return fronts
