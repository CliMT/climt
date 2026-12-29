"""The ``[optimize]`` section of a CORK recipe.

::

    [optimize]
    profiles_search = ["a.npz", ...]     # columns the search sees (profiles.py)
    profiles_held_out = ["b.npz", ...]   # columns it is judged on (default: none)
    axis_sets = [["H2O"], ["H2O", "CO2"]]   # default: every supported set the gases allow
    perturbations = {CO2 = [2.0, 4.0], O3 = [0.0]}  # multipliers of each gas's amount
                                         # (default [2.0] per runtime gas; [] for none)
    quadratures = [2, 4, [3, 0.9, 2]]    # n Gauss-Legendre nodes, or [ngpt, g_s, n_low]
                                         # (cork.g_split)
    candidate_edges_cm1 = [...]          # default: found automatically, n_cells cells
    fixed_edges_cm1 = [...]              # edges every layout must have
    n_cells = 60
    max_gpoints = 160                    # largest total over the bands
    beam_width = 500                     # partial layouts kept in the search
    cancellation_weight = 0.25           # charge for errors that cancel between bands
    tolerances = {flux_W_m2 = 1.0, forcing_W_m2 = 0.1, forcing_fraction = 0.03,
                  heating_K_day = 0.1, cloudy_flux_W_m2 = 1.0}
    drop_gas_below_W_m2 = 0.02           # leave a gas out of a band below this flux change
    reference_scheme = "rrtmg.npz"       # another scheme's fluxes, for the report

    [[optimize.clouds]]                  # one overcast cloud per table (default: none)
    name = "low"
    layers = [{spectrum = "drops.npz", p_top_Pa = 8e4, p_bottom_Pa = 9e4, water_path_kg_m2 = 0.02}]

Each cloud adds one state: the profile's own gas amounts and the cloud over the
whole sky. ``spectrum`` is a file of mass absorption coefficients (clouds.py). The
water path is spread by mass over the layers between the two pressures.

H2O that varies at runtime needs an axis if the recipe includes its MT_CKD
continuum: the self continuum grows as the square of the amount, which an
additive gas, one k per kg, cannot follow. Axis sets without H2O are then not
offered. The optimizer is longwave only for now.

The runtime gases are those with a ``[lines.GAS]`` table that are not in
``cork.composition``, also those the recipe has in ``cork.minor_gases``. Those
that are not axes are mixed in, and written, in the order of their tables. CORK
takes only some gases apart from the axes: a layout that needs others is scored
but gets no recipe (recipes.py). Relative paths resolve against the recipe's
directory.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..cork.k_distribution import g_quadrature
from ..recipe import check_keys
from ..socrates.recipe import resolve_path
from .profiles import gas_states

# The amount axes a CORK table can have.
SUPPORTED_AXIS_SETS = ((), ("H2O",), ("H2O", "CO2"))

DEFAULT_QUADRATURES = (2, 3, 4, 5, 6, 8, (3, 0.9, 2), (4, 0.9, 3))
DEFAULT_TOLERANCES = {"flux_W_m2": 1.0, "forcing_W_m2": 0.1, "forcing_fraction": 0.03,
                      "heating_K_day": 0.1, "cloudy_flux_W_m2": 1.0}
OPTIMIZE_KEYS = frozenset({
    "profiles_search", "profiles_held_out", "axis_sets", "perturbations", "quadratures",
    "candidate_edges_cm1", "fixed_edges_cm1", "n_cells", "max_gpoints", "beam_width",
    "cancellation_weight", "tolerances", "drop_gas_below_W_m2", "reference_scheme", "clouds",
})
CLOUD_KEYS = frozenset({"name", "layers"})
CLOUD_LAYER_KEYS = frozenset({"spectrum", "p_top_Pa", "p_bottom_Pa", "water_path_kg_m2"})


def _number(v, where: str, above: float | None = None) -> float:
    """A finite number >= 0, or > ``above``."""
    if (isinstance(v, bool) or not isinstance(v, (int, float)) or not np.isfinite(v)
            or v < 0 or (above is not None and v <= above)):
        need = ">= 0" if above is None else f"> {above:g}"
        raise ValueError(f"{where} must be a number {need}, got {v!r}")
    return float(v)


def _count(v, where: str) -> int:
    if isinstance(v, bool) or not isinstance(v, int) or v < 1:
        raise ValueError(f"{where} must be a positive integer, got {v!r}")
    return v


def _list(v, where: str) -> list:
    if not isinstance(v, (list, tuple)):
        raise ValueError(f"{where} must be a list, got {v!r}")
    return list(v)


def _path(v, where: str, base: str) -> Path:
    if not isinstance(v, str):
        raise ValueError(f"{where}: a path must be a string, got {v!r}")
    return Path(resolve_path(v, base))


def _profiles(o: dict, base: str) -> tuple[list[Path], list[Path]]:
    out = {}
    for k in ("profiles_search", "profiles_held_out"):
        paths = [_path(p, f"optimize.{k}", base) for p in _list(o.get(k, []), f"optimize.{k}")]
        real = [p.resolve() for p in paths]
        for p in real:
            if real.count(p) > 1:
                raise ValueError(f"optimize.{k} lists {p} twice")
        out[k] = paths, real
    search, held_out = out["profiles_search"], out["profiles_held_out"]
    if not search[0]:
        raise ValueError("optimize.profiles_search: give at least one profile")
    both = [str(p) for p in search[1] if p in held_out[1]]
    if both:
        raise ValueError("optimize.profiles_search and optimize.profiles_held_out both list "
                         + ", ".join(both))
    return search[0], held_out[0]


def _axis_sets(o: dict, gases: tuple[str, ...], mtckd: bool) -> list[tuple[str, ...]]:
    water_axis = mtckd and "H2O" in gases
    if "axis_sets" not in o:
        return [s for s in SUPPORTED_AXIS_SETS
                if set(s) <= set(gases) and ("H2O" in s or not water_axis)]
    where = "optimize.axis_sets"
    out = []
    for v in _list(o["axis_sets"], where):
        s = tuple(_list(v, where))
        if s not in SUPPORTED_AXIS_SETS:
            names = "; ".join(f"[{', '.join(a)}]" for a in SUPPORTED_AXIS_SETS)
            raise ValueError(f"{where}: {list(s)} is not supported by the table format; "
                             f"supported: {names}")
        for g in s:
            if g not in gases:
                raise ValueError(f"{where}: {g} is not a runtime gas of this recipe "
                                 f"(runtime gases: {', '.join(gases) or 'none'})")
        if water_axis and "H2O" not in s:
            raise ValueError(f"{where}: {list(s)} has no H2O, whose MT_CKD continuum this recipe "
                             "includes. The self continuum grows as the square of the amount, so "
                             "one k per kg of H2O cannot follow it")
        if s in out:
            raise ValueError(f"{where} lists {list(s)} twice")
        out.append(s)
    if not out:
        raise ValueError(f"{where} is empty")
    return out


def _perturbations(o: dict, gases: tuple[str, ...]) -> dict[str, tuple[float, ...]]:
    out = {g: (2.0,) for g in gases}
    given = o.get("perturbations", {})
    if not isinstance(given, dict):
        raise ValueError("optimize.perturbations must be a table {GAS = [multipliers]}")
    for g, v in given.items():
        where = f"optimize.perturbations.{g}"
        if g not in gases:
            raise ValueError(f"{where}: {g} is not a runtime gas of this recipe "
                             f"(runtime gases: {', '.join(gases) or 'none'})")
        m = tuple(_number(x, where) for x in _list(v, where))
        if 1.0 in m or len({f"{x:g}" for x in m}) < len(m):
            raise ValueError(f"{where}: multipliers must differ from 1 and from each other, "
                             f"got {v!r}")
        out[g] = m
    return out


def _quadratures(o: dict) -> list[tuple[int, tuple[float, int] | None]]:
    where = "optimize.quadratures"
    out = []
    for v in _list(o.get("quadratures", DEFAULT_QUADRATURES), where):
        if isinstance(v, (list, tuple)):
            if len(v) != 3:
                raise ValueError(f"{where}: give n or [ngpt, g_s, n_low], got {v!r}")
            q = (_count(v[0], where), (_number(v[1], where), _count(v[2], where)))
        else:
            q = (_count(v, where), None)
        try:
            g_quadrature(*q)
        except ValueError as e:
            raise ValueError(f"{where}: {v!r}: {e}") from None
        if q in out:
            raise ValueError(f"{where} lists {v!r} twice")
        out.append(q)
    if not out:
        raise ValueError(f"{where} is empty")
    return out


def _edges(o: dict, lo: float, hi: float) -> tuple[np.ndarray | None, tuple[float, ...]]:
    """Candidate and fixed edges; the recipe's bands span ``lo`` to ``hi``."""
    def ascending(key):
        where = f"optimize.{key}"
        e = np.array([_number(x, where) for x in _list(o[key], where)])
        if np.any(np.diff(e) <= 0):
            raise ValueError(f"{where} must be strictly ascending")
        return e

    candidates = None
    if "candidate_edges_cm1" in o:
        candidates = ascending("candidate_edges_cm1")
        if candidates.size < 2 or candidates[0] != lo or candidates[-1] != hi:
            raise ValueError("optimize.candidate_edges_cm1 must run from the first to the last "
                             f"edge of the recipe's bands, {lo:g} to {hi:g} cm-1")
    fixed = ascending("fixed_edges_cm1") if "fixed_edges_cm1" in o else np.array([])
    for e in fixed:
        if not lo <= e <= hi:
            raise ValueError(f"optimize.fixed_edges_cm1: {e:g} is outside the recipe's bands, "
                             f"{lo:g} to {hi:g} cm-1")
        if candidates is not None and e not in candidates:
            raise ValueError(f"optimize.fixed_edges_cm1: {e:g} is not in "
                             "optimize.candidate_edges_cm1")
    return candidates, tuple(float(e) for e in fixed)


def check_width(beam_width: int, per_band_g: bool) -> int:
    """The beam width of the repeat that checks a search's convergence.

    With one quadrature for all bands the search is repeated twice as wide: if
    that finds nothing better, the width suffices. With the quadrature chosen
    per band, twice the width needs about twice the memory (about 10 GB on
    Earth's 60 cells at width 1000), so the repeat is at half the width. That
    shows only that halving changes little, not that a wider search would find
    nothing better: the best value can level off over a range of widths and
    then drop again."""
    return max(1, beam_width // 2) if per_band_g else 2 * beam_width


@dataclass(frozen=True)
class CloudLayer:
    spectrum: Path              # file of mass absorption coefficients (clouds.py)
    p_top_Pa: float
    p_bottom_Pa: float
    water_path_kg_m2: float


@dataclass(frozen=True)
class Cloud:
    """One overcast cloud, in one or more layers."""
    name: str
    layers: tuple[CloudLayer, ...]


def parse_clouds(o: dict, base: str) -> tuple[Cloud, ...]:
    """``[[optimize.clouds]]`` of the section ``o``; ``base``: the recipe's directory."""
    out = []
    for v in _list(o.get("clouds", []), "optimize.clouds"):
        check_keys(v, CLOUD_KEYS, "optimize.clouds")
        name = v.get("name")
        if not isinstance(name, str) or not name:
            raise ValueError(f"optimize.clouds: each cloud needs a name, got {name!r}")
        if name in [c.name for c in out]:
            raise ValueError(f"optimize.clouds: two clouds are named {name!r}")
        where, layers = f"optimize.clouds, cloud {name}", []
        for x in _list(v.get("layers", []), f"{where}: layers"):
            check_keys(x, CLOUD_LAYER_KEYS, where)
            missing = sorted(CLOUD_LAYER_KEYS - set(x))
            if missing:
                raise ValueError(f"{where}: a layer has no {', '.join(missing)}")
            top, bottom = (_number(x[k], f"{where}: {k}") for k in ("p_top_Pa", "p_bottom_Pa"))
            if not top < bottom:
                raise ValueError(f"{where}: p_top_Pa must be below p_bottom_Pa, got {top:g} and "
                                 f"{bottom:g}")
            layers.append(CloudLayer(
                _path(x["spectrum"], f"{where}: spectrum", base), top, bottom,
                _number(x["water_path_kg_m2"], f"{where}: water_path_kg_m2", above=0.0)))
        if not layers:
            raise ValueError(f"{where} has no layers")
        out.append(Cloud(name, tuple(layers)))
    return tuple(out)


@dataclass(frozen=True)
class OptimizeSettings:
    profiles_search: list[Path]
    profiles_held_out: list[Path]
    runtime_gases: tuple[str, ...]          # in the order of the [lines.GAS] tables
    axis_sets: list[tuple[str, ...]]
    perturbations: dict[str, tuple[float, ...]]
    quadratures: list[tuple[int, tuple[float, int] | None]]   # g_quadrature arguments
    candidate_edges_cm1: np.ndarray | None  # None = find them
    fixed_edges_cm1: tuple[float, ...]
    n_cells: int
    max_gpoints: int
    beam_width: int
    cancellation_weight: float
    tolerances: dict[str, float]
    drop_gas_below_W_m2: float
    reference_scheme: Path | None = None
    decouple_continuum: bool = False        # cork.decouple_continuum: H2O continuum band-grey
    clouds: tuple[Cloud, ...] = ()          # one more state each

    @classmethod
    def from_recipe(cls, recipe) -> "OptimizeSettings":
        """Read and check ``[optimize]`` of a ``CorkRecipe``."""
        o = recipe.raw.get("optimize")
        if o is None:
            raise ValueError(f"recipe {recipe.path} has no [optimize] section")
        if recipe.kind == "sw":
            raise NotImplementedError(f"recipe {recipe.path}: the optimizer is longwave only "
                                      "for now")
        check_keys(o, OPTIMIZE_KEYS, "optimize")
        base = os.path.dirname(recipe.path)
        gases = tuple(g for g in recipe.raw.get("lines", {}) if g not in recipe.composition)
        search, held_out = _profiles(o, base)
        given = o.get("tolerances", {})
        check_keys(given, frozenset(DEFAULT_TOLERANCES), "optimize.tolerances")
        tolerances = {k: _number(given.get(k, v), f"optimize.tolerances.{k}", above=0.0)
                      for k, v in DEFAULT_TOLERANCES.items()}
        candidates, fixed = _edges(o, float(recipe.band_edges[0]), float(recipe.band_edges[-1]))
        scheme = o.get("reference_scheme")
        out = cls(
            profiles_search=search, profiles_held_out=held_out, runtime_gases=gases,
            axis_sets=_axis_sets(o, gases, recipe.include_mtckd_continuum),
            perturbations=_perturbations(o, gases),
            quadratures=_quadratures(o), candidate_edges_cm1=candidates, fixed_edges_cm1=fixed,
            n_cells=_count(o.get("n_cells", 60), "optimize.n_cells"),
            max_gpoints=_count(o.get("max_gpoints", 160), "optimize.max_gpoints"),
            beam_width=_count(o.get("beam_width", 500), "optimize.beam_width"),
            cancellation_weight=_number(o.get("cancellation_weight", 0.25),
                                        "optimize.cancellation_weight"),
            tolerances=tolerances,
            drop_gas_below_W_m2=_number(o.get("drop_gas_below_W_m2", 0.02),
                                        "optimize.drop_gas_below_W_m2"),
            reference_scheme=(None if scheme is None
                              else _path(scheme, "optimize.reference_scheme", base)),
            decouple_continuum=recipe.decouple_continuum, clouds=parse_clouds(o, base))
        for cloud in out.clouds:
            if cloud.name in gas_states(out):
                raise ValueError(f"optimize.clouds: {cloud.name!r} is already the name of a gas "
                                 "state")
        return out
