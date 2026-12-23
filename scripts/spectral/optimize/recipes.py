"""A layout as a recipe that ``build`` accepts (``write_recipe``)."""
from __future__ import annotations

import copy
import json
import os
import re
from pathlib import Path

import numpy as np

from ..cork.build import nu_grid, sample_range
from ..cork.recipe import MINOR_GASES
from ..socrates.recipe import resolve_path
from .intervals import additive_gases
from .report import axis_label
from .settings import OptimizeSettings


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


def _ranges(has, edges) -> list[list[float]]:
    """[lo, hi] of each run of neighbouring bands where ``has`` is true."""
    out = []
    for lo, hi, x in zip(edges[:-1], edges[1:], has):
        if x and out and out[-1][1] == lo:
            out[-1][1] = hi
        elif x:
            out.append([lo, hi])
    return out


def _check_separate(gases, axis_set) -> None:
    """Raise NotImplementedError unless CORK can hold ``gases`` apart from the axes."""
    apart = (f"{', '.join(gases)} would be stored apart from the amount axes "
             f"({axis_label(axis_set)})")
    if gases and "H2O" not in axis_set:
        raise NotImplementedError(f"{apart}, which needs an H2O axis in the table")
    others = [g for g in gases if g not in MINOR_GASES]
    if others:
        raise NotImplementedError(f"{', '.join(others)} would be stored apart from the amount "
                                  f"axes ({axis_label(axis_set)}), but CORK takes only "
                                  f"{', '.join(MINOR_GASES)} that way")


def write_recipe(base, layout, edges_cm1, quadrature, axis_set, stored, path) -> None:
    """Write ``base`` with the bands of ``layout``, one ``quadrature`` (ngpt, None
    or (g_s, n_low)) for all of them and the amount axes ``axis_set``, and without
    ``[optimize]``.

    ``stored`` (n, n + 1, additive gas) is the interval table's. The gases that
    some band stores go into ``cork.minor_gases``, in the order they were scored
    in, because CORK's result depends on it. NotImplementedError if CORK cannot
    hold them. A gas that no band stores is left out, with a note. Relative paths
    are made absolute, as the file is in another directory."""
    if len({q for *_, q in layout}) != 1:
        raise ValueError("a recipe holds one g rule for all bands")
    settings = OptimizeSettings.from_recipe(base)
    gases = additive_gases(settings, axis_set)
    used = [g for a, g in enumerate(gases) if any(stored[i, j, a] for i, j, _ in layout)]
    _check_separate(used, axis_set)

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
        if g in used:
            continue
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
    edges = tidy_edges(edges, recipe_grid(base))
    raw["bands"] = {"edges_cm1": edges}
    cork.pop("minor_gases", None)       # the base recipe's have its own bands
    if used:
        cork["minor_gases"] = {
            g: _ranges([stored[i, j, gases.index(g)] for i, j, _ in layout], edges) for g in used}
    cork["ngpt"], split = int(quadrature[0]), quadrature[1]
    cork.pop("g_split", None)
    if split is not None:
        cork["g_split"] = [float(split[0]), int(split[1])]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(_toml(raw), encoding="utf-8")
