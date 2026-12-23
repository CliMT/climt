"""The front of layouts as a table, a text, a figure and recipes.

- ``write_csv``: every layout of every front, one row each;
- ``write_markdown``: what the numbers mean, the fronts, convergence, warnings;
- ``draw``: error against cost;
- ``write_recipe``: a layout as a recipe that ``build`` accepts.
"""
from __future__ import annotations

import copy
import csv
import json
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..cork.build import nu_grid, sample_range
from ..socrates.recipe import resolve_path
from .intervals import Layout, additive_gases
from .objective import GROUPS, SPLIT_PA
from .settings import SUPPORTED_AXIS_SETS, OptimizeSettings

RECIPES_PER_AXIS_SET = 12
HELD_OUT_FACTOR = 1.5       # warn when the held-out error is this many times the searched one


@dataclass
class Point:
    """One layout of a front. Errors are ratios to their tolerances
    (objective.py): per group, and their mean."""
    layout: Layout
    gpoints: int                        # over all bands
    cost: float                         # cost.compute_cost
    ms_python: float
    ms_numba: float
    megabytes: float
    edges_cm1: list[float]              # as in the recipe (tidy_edges)
    quadratures: list                   # (ngpt, None or (g_s, n_low)) of each band
    stored: list[tuple[str, ...]]       # gases stored apart from the axes, per band
    searched: dict[str, float]
    error_searched: float
    held_out: dict[str, float] | None   # None: nothing held out
    error_held_out: float | None
    from_reference: float | None = None     # mean ratio of layout minus reference scheme
    recipe: str = ""                    # path from the output directory, or none

    @property
    def judged(self) -> dict[str, float]:
        """The ratios that count: held-out, or searched if nothing is held out."""
        return self.searched if self.held_out is None else self.held_out

    @property
    def within_tolerance(self) -> bool:
        return all(r <= 1.0 for r in self.judged.values())


@dataclass
class Front:
    """The layouts that no other beats in both cost and error, by rising cost."""
    axis_set: tuple[str, ...]
    per_band_g: bool                    # else one quadrature for all bands
    points: list[Point]
    convergence: float                  # of the best objective at half the beam width
    not_written: str = ""               # why recipes are missing


@dataclass
class Reference:
    """Another scheme on the same columns and states, scored like a layout."""
    label: str
    searched: dict[str, float]
    error_searched: float
    held_out: dict[str, float] | None
    error_held_out: float | None

    @property
    def judged(self) -> dict[str, float]:
        return self.searched if self.held_out is None else self.held_out

    @property
    def error(self) -> float:
        return self.error_searched if self.held_out is None else self.error_held_out


def _megabytes(x: float) -> str:
    return f"{x:.0f}" if x >= 10 else f"{x:.2g}"


def axis_label(axis_set) -> str:
    return ", ".join(axis_set) or "none"


def held_out_warning(front: Front) -> str | None:
    """A sentence if the held-out error is much larger than the searched one."""
    worse = [p for p in front.points if p.error_held_out is not None
             and p.error_held_out > HELD_OUT_FACTOR * p.error_searched]
    if not worse:
        return None
    return (f"Axes {axis_label(front.axis_set)}, {_g_label(front)}: at {len(worse)} of "
            f"{len(front.points)} layouts the held-out error is more than {HELD_OUT_FACTOR:g} "
            "times the searched one. The searched columns do not stand for the others: add more "
            "search profiles.")


def _g_label(front: Front) -> str:
    return "g chosen per band" if front.per_band_g else "one g for all bands"


def pick_spaced(costs, n: int = RECIPES_PER_AXIS_SET) -> list[int]:
    """Indices of at most ``n`` of the rising ``costs``, evenly spaced in log cost."""
    if len(costs) <= n:
        return list(range(len(costs)))
    x = np.log(costs)
    targets = np.linspace(x[0], x[-1], n)
    return sorted({int(np.argmin(np.abs(x - t))) for t in targets})


# --- recipes --------------------------------------------------------------------

def tidy_edges(edges_cm1, nu) -> list[float]:
    """Each inner edge rounded to 3 decimals if every wavenumber of ``nu`` then
    stays in its band, else as it is: an edge taken from the grid can carry a
    rounding error (600.0000000001). The outer edges set the grid and are kept."""
    out = [float(e) for e in edges_cm1]
    for k in range(1, len(out) - 1):
        r = round(out[k], 3)
        if np.searchsorted(nu, r) == np.searchsorted(nu, out[k]):
            out[k] = r
    return out


def recipe_grid(recipe) -> np.ndarray:
    """The wavenumbers ``build`` sorts into bands."""
    return nu_grid(*sample_range(recipe), recipe.dnu_cm1)


def _toml_value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(v)
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(map(_toml_value, v)) + "]"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_toml_key(k)} = {_toml_value(x)}" for k, x in v.items()) + "}"
    raise TypeError(f"cannot write {v!r} to a recipe")


def _toml_key(k: str) -> str:
    return k if re.fullmatch(r"[A-Za-z0-9_-]+", k) else json.dumps(k, ensure_ascii=False)


def _toml(raw: dict) -> str:
    """A recipe's dictionary as TOML: one table per section, and one per gas or
    pair in [lines] and [continua]."""
    def assignments(d):
        return [f"{_toml_key(k)} = {_toml_value(v)}" for k, v in d.items()]

    lines = assignments({k: v for k, v in raw.items() if not isinstance(v, dict)})
    for name, table in raw.items():
        if not isinstance(table, dict):
            continue
        if name in ("lines", "continua"):
            for entry, sub in table.items():
                lines += ["", f"[{name}.{_toml_key(entry)}]", *assignments(sub)]
        else:
            lines += ["", f"[{name}]", *assignments(table)]
    return "\n".join(lines) + "\n"


def write_recipe(base, layout, edges_cm1, quadrature, axis_set, stored, path) -> None:
    """Write ``base`` with the bands of ``layout``, one ``quadrature`` (ngpt, None
    or (g_s, n_low)) for all of them and the amount axes ``axis_set``, and without
    ``[optimize]``.

    ``stored`` (n, n + 1, additive gas) is the interval table's. A gas outside the
    axes and the composition that some band stores has no place in the table
    format yet: NotImplementedError. One that no band stores is left out, with a
    note. Relative paths are made absolute, as the file is in another directory."""
    if len({q for *_, q in layout}) != 1:
        raise ValueError("a recipe holds one g rule for all bands")
    settings = OptimizeSettings.from_recipe(base)
    gases = additive_gases(settings, axis_set)
    used = [g for a, g in enumerate(gases) if any(stored[i, j, a] for i, j, _ in layout)]
    if used:
        raise NotImplementedError(
            f"{', '.join(used)} would be stored apart from the amount axes "
            f"({axis_label(axis_set)}), which the table format cannot do yet")

    raw = copy.deepcopy(base.raw)
    del raw["optimize"]
    folder = os.path.dirname(base.path)
    for table in (*raw.get("continua", {}).values(), raw.get("weighting", {})):
        if "file" in table:
            table["file"] = os.path.abspath(resolve_path(table["file"], folder))
    notes = raw.get("notes", [])
    notes = [notes] if isinstance(notes, str) else list(notes)
    cork = raw["cork"]
    for g in gases:
        del raw["lines"][g]
        cork.pop(f"{g.lower()}_vmr_grid", None)
        notes.append(f"{g} is not in this table: leaving it out changes no band's flux by more "
                     f"than {settings.drop_gas_below_W_m2:g} W m-2 on the searched columns.")
    raw["notes"] = notes
    raw["name"] = Path(path).stem
    raw["description"] = (f"{len(layout)} bands x {quadrature[0]} g-points, chosen by the optimizer "
                          f"from {os.path.basename(base.path)}; amount axes: {axis_label(axis_set)}")
    cork.pop("source_attr", None)       # it named the base recipe
    edges = [edges_cm1[layout[0][0]], *(edges_cm1[j] for _, j, _ in layout)]
    raw["bands"] = {"edges_cm1": tidy_edges(edges, recipe_grid(base))}
    cork["ngpt"], split = int(quadrature[0]), quadrature[1]
    cork.pop("g_split", None)
    if split is not None:
        cork["g_split"] = [float(split[0]), int(split[1])]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(_toml(raw), encoding="utf-8")


# --- table ----------------------------------------------------------------------

def _rule(q):
    """A quadrature as the recipe's optimize.quadratures has it."""
    n, split = q
    return n if split is None else [n, *split]


def _row(front: Front, p: Point) -> dict:
    held = p.held_out or {}

    def ratio(x):
        return "" if x is None else f"{x:.4g}"

    return {
        "axis set": axis_label(front.axis_set),
        "one g or per band": "per band" if front.per_band_g else "one g",
        "bands": len(p.layout), "total g-points": p.gpoints, "cost": f"{p.cost:.2f}",
        "predicted ms (Python)": f"{p.ms_python:.2f}",
        "predicted ms (numba)": f"{p.ms_numba:.2f}", "MB": f"{p.megabytes:.4g}",
        "error on searched columns": ratio(p.error_searched),
        "error on held-out columns": ratio(p.error_held_out),
        **{f"{g} (held-out)": ratio(held.get(g)) for g in GROUPS},
        "within tolerance": "yes" if p.within_tolerance else "no",
        "edges": json.dumps(p.edges_cm1),
        "g per band": json.dumps([_rule(q) for q in p.quadratures]),
        "gases stored per band": json.dumps(p.stored), "recipe path": p.recipe}


def write_csv(fronts, path) -> None:
    rows = [_row(f, p) for f in fronts for p in f.points]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


# --- text -----------------------------------------------------------------------

def _closer(p: Point, reference: Reference) -> str:
    groups = [g for g, r in p.judged.items() if r < reference.judged[g]]
    return "all groups" if len(groups) == len(p.judged) else ", ".join(groups) or "none"


def _front_table(front: Front, reference: Reference | None) -> list[str]:
    def rule(p):
        n = sorted({q[0] for q in p.quadratures})
        if front.per_band_g:
            return f"{n[0]} to {n[-1]}" if len(n) > 1 else str(n[0])
        return json.dumps(_rule(p.quadratures[0]))

    def number(x):
        return "" if x is None else f"{x:.2f}"

    head = ["bands", "g in a band", "g-points", "cost", "ms", "MB", "searched", "held-out",
            "worst group", "within tolerance"]
    if reference:
        head += [f"closer than {reference.label} in", f"difference from {reference.label}"]
    head.append("recipe")
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for p in front.points:
        worst = max(p.judged, key=p.judged.get)
        cells = [str(len(p.layout)), rule(p), str(p.gpoints), f"{p.cost:.1f}",
                 f"{p.ms_python:.1f}", _megabytes(p.megabytes), number(p.error_searched),
                 number(p.error_held_out), f"{worst} {p.judged[worst]:.2f}",
                 "yes" if p.within_tolerance else "no"]
        if reference:
            cells += [_closer(p, reference), number(p.from_reference)]
        cells.append(Path(p.recipe).name)
        out.append("| " + " | ".join(cells) + " |")
    return out


def write_markdown(fronts, reference, settings, name, profiles, warnings, path) -> None:
    """``profiles``: (names of the searched columns, names of the held-out ones)."""
    searched, held_out = profiles
    t = settings.tolerances
    where = "held-out" if held_out else "searched"
    half = max(1, settings.beam_width // 2)
    out = [
        f"# Table layouts for {name}", "",
        "Bands exchange no radiation, so a layout's flux error is the sum of its bands' errors. "
        "A band errs for two reasons: its few g-points sample the spread of absorption coarsely, "
        "and they assume that the wavenumbers keep the same order of absorption at every height. "
        "More g-points reduce the first and narrower bands reduce both, and either costs run "
        "time. Each front below holds the layouts that no other found here beats in both error "
        "and cost.", "",
        "**Error.** Correlated-k minus line-by-line net flux, on the same columns, gas amounts "
        "and gas states, divided by a tolerance: "
        f"{t['flux_W_m2']:g} W m-2 at the top and at the surface; for the forcing of each gas "
        f"change, {t['forcing_W_m2']:g} W m-2 or {100 * t['forcing_fraction']:g} % of the "
        f"line-by-line forcing, whichever is larger; {t['heating_K_day']:g} K/day of heating, "
        f"below and above {SPLIT_PA / 100:g} hPa (the coldest layer, if the surface pressure is "
        "not close to Earth's). The number is the mean over these groups of the root mean square "
        "over columns. At 1 the error is as large as the tolerance on average; \"within "
        f"tolerance\" means at most 1 in every group on the {where} columns. It covers the bands "
        "and g-points only. The table's temperature, pressure and amount grids add their own "
        "error.", "",
        "**Cost.** Run time in g-points of the Python path. \"ms\" is the predicted time of one "
        "column of 30 layers on that path. MB is the size of the k arrays on the recipe's grids. "
        "`front.csv` has every edge, the g-points and separate gases of each band, and every "
        "group's ratio.", "",
        f"**Columns.** Searched: {', '.join(searched)}. " + (
            f"Held out: {', '.join(held_out)}. They had no part in choosing edges, g-points or "
            "where a gas is stored." if held_out else
            "Nothing was held out, so the error on other columns is unknown."), ""]
    if reference:
        out += [f"**Reference scheme.** {reference.label}: "
                + (f"{reference.error_held_out:.2f} on the held-out columns, " if held_out else "")
                + f"{reference.error_searched:.2f} on the searched, scored like a layout against "
                f"line-by-line. \"Closer\" compares each group on the {where} columns. "
                "\"Difference\" is layout minus scheme, in the same units. The search did not use "
                "the scheme.", ""]
    if half < settings.beam_width:
        out += [f"**Convergence.** The search keeps the best {settings.beam_width} partial layouts "
                "at each step, so it can miss the optimum. It was repeated at half the beam width. "
                "Each front gives the largest change, over the numbers of g-points, of what the "
                f"search minimises: the error plus {settings.cancellation_weight:g} times the sum "
                "of the bands' own errors, a charge for errors that cancel.", ""]
    out += ["## Warnings", "", *([f"- {w}" for w in warnings] or ["None."]), ""]
    for f in fronts:
        out += [f"## Amount axes: {axis_label(f.axis_set)}; {_g_label(f)}", ""]
        out.append(f"Convergence: {100 * f.convergence:.2g} %." if half < settings.beam_width else
                   "Convergence not checked: the beam holds one partial layout.")
        if f.per_band_g:
            out.append("Tables cannot vary g between bands yet, so there are no recipes.")
        out += ["", *_front_table(f, reference), ""]
    Path(path).write_text("\n".join(out), encoding="utf-8")


# --- figure ---------------------------------------------------------------------

# One colour per axis set, whichever sets a run has; told apart under colour
# blindness on white.
COLOURS = dict(zip(SUPPORTED_AXIS_SETS, ("#00b894", "#f47230", "#257de0")))
INK, SECOND_INK, GRID, SPINE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"


def draw(fronts, reference, path) -> None:
    """Error against cost: a panel for one g and one for g per band, a colour per
    axis set, filled markers for searched columns and open ones for held-out."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.patheffects import withStroke
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    kinds = [k for k in (False, True) if any(f.per_band_g == k for f in fronts)]
    fig = Figure(figsize=(1.0 + 5.2 * len(kinds), 5.2), dpi=150, facecolor="white",
                 layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(kinds), sharex=True, sharey=True, squeeze=False)[0]
    errors = [e for f in fronts for p in f.points for e in (p.error_searched, p.error_held_out)
              if e] + [1.0] + ([reference.error] if reference and reference.error else [])
    costs = [p.cost for f in fronts for p in f.points]

    for ax, kind in zip(axes, kinds):
        ax.set(xscale="log", yscale="log", xlim=(min(costs) / 1.4, max(costs) * 1.15),
               ylim=(min(errors) / 1.5, max(errors) * 1.5))
        lines = [(1.0, "tolerance, 1")]
        if reference and reference.error:
            lines.append((reference.error, f"{reference.label}, {reference.error:.2f}"))
        for (y, text), va in zip(sorted(lines, reverse=True), ("bottom", "top")):
            ax.axhline(y, color=SECOND_INK, lw=1.1, ls=(0, (6, 4)), zorder=1)
            if ax is axes[-1]:
                ax.annotate(text, (1.0, y), xycoords=("axes fraction", "data"), xytext=(4, 0),
                            textcoords="offset points", va=va if len(lines) > 1 else "center",
                            color=SECOND_INK, fontsize=8)
        here = [f for f in fronts if f.per_band_g == kind]
        written = [f for f in here if any(p.recipe for p in f.points)]
        lowest = min(written, key=lambda f: np.median([p.error_searched for p in f.points]),
                     default=None)
        for f in here:
            colour, x = COLOURS[f.axis_set], [p.cost for p in f.points]
            if f.points[0].error_held_out is not None:
                y = [p.error_held_out for p in f.points]
                ax.plot(x, y, color=colour, lw=0.8, zorder=2)
                ax.plot(x, y, "o", ms=5, mfc="white", mec=colour, mew=1.2, ls="none", zorder=3)
            y = [p.error_searched for p in f.points]
            ax.plot(x, y, color=colour, lw=1.5, zorder=4)
            ax.plot(x, y, "o", ms=6, mfc=colour, mec="white", mew=0.9, ls="none", zorder=5)
            # the sizes stand clear of both curves: under the lowest front, over the others
            side = -1 if f is lowest else 1
            for p in f.points:
                y = [p.error_searched, p.error_held_out or p.error_searched]
                if p.recipe and min(y) > 0:
                    ax.annotate(_megabytes(p.megabytes), (p.cost, min(y) if side < 0 else max(y)),
                                xytext=(2 * side, 5 * side), textcoords="offset points",
                                ha="right" if side < 0 else "left",
                                va="top" if side < 0 else "bottom", fontsize=7,
                                color=SECOND_INK, zorder=6,
                                path_effects=[withStroke(linewidth=2, foreground="white")])
        if written:
            ax.set_title("numbers: MB of layouts with a recipe", loc="right", fontsize=8,
                         color=SECOND_INK)
        ax.set_title("g chosen per band" if kind else "One g for all bands", loc="left",
                     fontsize=10, color=INK)
        ax.set_xlabel("Cost (g-points of the Python path)", color=SECOND_INK, fontsize=9)
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(SPINE)
        ax.tick_params(which="both", color=SPINE, labelcolor=SECOND_INK, labelsize=8)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
            axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            axis.set_minor_formatter(NullFormatter())
    axes[0].set_ylabel("Error / tolerance, mean over groups", color=SECOND_INK, fontsize=9)

    handles = [Line2D([], [], color=COLOURS[s], lw=2, label=f"amount axes: {axis_label(s)}")
               for s in SUPPORTED_AXIS_SETS if any(f.axis_set == s for f in fronts)]
    handles.append(Line2D([], [], ls="none", marker="o", ms=6, color=SECOND_INK,
                          label="searched columns"))
    if fronts[0].points[0].error_held_out is not None:
        handles.append(Line2D([], [], ls="none", marker="o", ms=5, mfc="white", mec=SECOND_INK,
                              mew=1.2, label="held-out columns"))
    fig.legend(handles=handles, loc="outside upper left", ncols=len(handles), frameon=False,
               fontsize=8, labelcolor=INK)
    fig.savefig(path)
