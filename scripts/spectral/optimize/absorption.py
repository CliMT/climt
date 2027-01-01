"""Line-by-line absorption of a column, gas by gas, for the table optimizer.

``load_absorption`` computes, at the temperature and pressure of each layer of
a profile, what each runtime gas absorbs at the profile's own amount, in m2 per
kg of the total gas, and what the rest does (the gases of ``cork.composition``
at the recipe's fixed amounts, and collision-induced absorption). The formulas
and the wavenumber grid are the table builder's (``data.kappa``,
``cork.build``), so with no gas changed the sum is ``kappa_grid`` at that layer
plus the builder's collision-induced absorption.

A gas state is a multiplier per gas. A multiplied gas's line absorption is the
stored array times the multiplier. This holds its line widths and the mean
molar mass (so the other gases' mass fractions) at the profile's values. The H2O
continuum is computed at the multiplied amount instead, because its self part
grows as the square of the amount. Measured on Earth columns against new
line-by-line sums: doubling CO2 is within 0.001 W m-2; doubling H2O is within
0.09 W m-2 in outgoing longwave and 0.18 W m-2 at the surface, where the
doubling itself changes them by up to 23 and 46 W m-2. The approximation fails
for steam-like layers, where the multiplied H2O passes a mixing ratio of 1: its
partial pressure stops at the layer's pressure while its mass keeps growing.

The arrays are cached, one file per column. The file's name carries a sha256 of
everything they depend on, so a change of any of it computes them again. Raise
``ENGINE_VERSION`` when the line-by-line code changes its results.
"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..cork.build import add_cia, kappa_call_args, resolve_data
from ..data import continua, mtckd
from ..data.kappa import _uniform, line_k, load_line_list, mass_fractions, mtckd_k
from ..data.lines import import_hapi

ENGINE_VERSION = 3        # 3: wings of lines interpolated over 0.2 cm-1, not 2 (kappa.WING_SPACING)
CACHE_DIR = Path(__file__).resolve().parents[3] / "spectral_build" / "optimize_cache"


@dataclass
class Absorption:
    """Absorption of one column, m2 per kg of the total gas, (layer, wavenumber)."""
    nu: np.ndarray                  # cm-1, the table builder's grid
    gas: dict[str, np.ndarray]      # {runtime gas: its lines, at the profile's amount}, float32
    background: np.ndarray          # fixed gases and collision-induced absorption, float32
    air_mass: np.ndarray            # kg m-2 of each layer
    T: np.ndarray                   # K
    p: np.ndarray                   # Pa
    h2o_vmr: np.ndarray | None      # None: no H2O continuum apart from ``background``
    h2o_mass_fraction: np.ndarray | None

    def h2o_continuum(self, multiplier: float = 1.0) -> np.ndarray:
        """MT_CKD absorption at ``multiplier`` times the profile's H2O. Zeros
        if the recipe has no MT_CKD, or no H2O among the runtime gases. The
        volume mixing ratio that sets the partial pressures stops at 1."""
        out = np.zeros((self.T.size, self.nu.size))
        if self.h2o_vmr is None or multiplier == 0:
            return out
        for i, (T, p) in enumerate(zip(self.T, self.p)):
            x = min(multiplier * self.h2o_vmr[i], 1.0)
            out[i] = multiplier * self.h2o_mass_fraction[i] * _continuum_k(self.nu, T, p, x)
        return out

    def lines(self, multipliers: dict[str, float]) -> np.ndarray:
        """Everything but ``h2o_continuum``, with each gas at its multiplier
        (1 if not given)."""
        for g in multipliers:
            if g not in self.gas:
                raise ValueError(f"{g} is not a runtime gas here (runtime gases: "
                                 f"{', '.join(self.gas) or 'none'})")
        out = self.background.astype(float)
        for g, k in self.gas.items():
            m = multipliers.get(g, 1.0)
            if m != 0:
                out += m * k.astype(float)
        return out

    def total(self, multipliers: dict[str, float]) -> np.ndarray:
        """All absorption, with each gas at its multiplier (1 if not given)."""
        out = self.lines(multipliers)
        if self.h2o_vmr is not None:
            out += self.h2o_continuum(multipliers.get("H2O", 1.0))
        return out


def _continuum_k(nu, T: float, p: float, x: float) -> np.ndarray:
    """MT_CKD absorption at the H2O volume mixing ratio ``x``, m2 per kg of H2O."""
    return mtckd_k(continua.mtckd_self_k(nu, T), continua.mtckd_foreign_k(nu, p, T), T, p, x)


def resolve_recipe(recipe):
    """``recipe`` with its line files found (or fetched) and pinned, and sampled
    on one wavenumber grid, the one the builder sorts on, even if it samples in
    two pieces. Gases it stores apart join ``lines``: the optimizer decides anew
    where they go. Prints the files and their citations, so do it once per recipe."""
    r = resolve_data(dataclasses.replace(recipe, kappa_split_cm1=None))[0]
    if r.minor_lines:
        every = {**r.lines, **r.minor_lines}
        r = dataclasses.replace(r, lines={g: every[g] for g in r.raw["lines"]}, minor_lines={},
                                minor_gases={})
    return r


def load_absorption(recipe, profile, cache_dir=CACHE_DIR) -> Absorption:
    """The absorption of ``profile``'s layers by the gases of ``recipe`` (from
    ``resolve_recipe``), from ``cache_dir`` or computed and written there."""
    if recipe.kappa_split_cm1 is not None or any(s.sha256 is None for s in recipe.lines.values()):
        raise ValueError(f"recipe {recipe.path}: its line files are not pinned, or it samples in "
                         "two pieces; pass what resolve_recipe returns")
    runtime = [g for g in recipe.lines if g not in recipe.composition]
    missing = [g for g in runtime if g not in profile.vmr]
    if missing:
        raise ValueError(f"profile {profile.name} has no {', '.join(missing)}, a runtime gas "
                         f"of recipe {recipe.path}")
    (call,) = kappa_call_args(recipe)
    nu, lines = call["nu_grid"], call["lines"]
    use_mtckd = call["mtckd"] and "H2O" in lines

    q = [mass_fractions(_vmr(recipe, profile, runtime, i), recipe.background_gas)
         for i in range(profile.p_mid.size)]
    path = Path(cache_dir) / (f"{profile.name}_"
                              f"{_digest(recipe, profile, runtime, nu, lines, use_mtckd)}.npz")
    if path.exists():
        with np.load(path) as f:
            arrays = {k: f[k] for k in f.files}
    else:
        arrays = _compute(recipe, profile, runtime, nu, lines, use_mtckd, q)
        _write(path, arrays)
    separate = use_mtckd and "H2O" in runtime
    return Absorption(
        nu=nu, gas={g: arrays[f"gas_{g}"] for g in runtime}, background=arrays["background"],
        air_mass=np.diff(profile.p_int) / profile.gravity, T=profile.T_mid, p=profile.p_mid,
        h2o_vmr=profile.vmr["H2O"] if separate else None,
        h2o_mass_fraction=np.array([x["H2O"] for x in q]) if separate else None)


def _vmr(recipe, profile, runtime, i: int) -> dict[str, float]:
    """Volume mixing ratio of every absorber in layer ``i``."""
    return {**recipe.composition, **{g: float(profile.vmr[g][i]) for g in runtime}}


def _compute(recipe, profile, runtime, nu, lines, use_mtckd: bool, q: list[dict]) -> dict:
    nu0, dnu, n = _uniform(nu)
    line_lists = {g: load_line_list(g, s, nu0, nu[-1]) for g, s in lines.items()}
    nlay = profile.p_mid.size
    gas = {g: np.zeros((nlay, n), np.float32) for g in runtime}
    # Collision-induced absorption per unit mass is proportional to pressure,
    # so one pressure serves every layer.
    p_ref = 1e5
    one = dataclasses.replace(recipe, T_grid=profile.T_mid, p_grid=np.array([p_ref]))
    background = add_cia(one, np.zeros((nlay, 1, n)), nu)[:, 0] * (profile.p_mid / p_ref)[:, None]
    for i, (T, p) in enumerate(zip(profile.T_mid, profile.p_mid)):
        vmr = _vmr(recipe, profile, runtime, i)
        for g, x in vmr.items():
            if x == 0:
                continue
            k = line_k(line_lists[g], lines[g], nu0, dnu, n, T, p, x)
            if g in gas:
                gas[g][i] = q[i][g] * k
                continue
            if g == "H2O" and use_mtckd:
                k = k + _continuum_k(nu, T, p, x)
            background[i] += q[i][g] * k
    return {"background": background.astype(np.float32),
            **{f"gas_{g}": k for g, k in gas.items()}}


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _digest(recipe, profile, runtime, nu, lines, use_mtckd: bool) -> str:
    """sha256 over everything the cached arrays depend on."""
    def array(a):
        return _sha256(np.ascontiguousarray(a, dtype=float).tobytes())

    parts = {
        "engine": ENGINE_VERSION,
        "hapi": str(getattr(import_hapi(), "HAPI_VERSION", "?")),   # partition sums
        "p_mid": array(profile.p_mid), "p_int": array(profile.p_int),
        "T_mid": array(profile.T_mid), "vmr": {g: array(profile.vmr[g]) for g in runtime},
        "nu": array(nu), "dnu": recipe.dnu_cm1,
        "lines": {g: s._asdict() for g, s in lines.items()},
        "composition": recipe.composition, "background_gas": recipe.background_gas,
        "mtckd": mtckd.MTCKD_SHA256 if use_mtckd else None,
        "cia": [[c.pair, c.vmr, _sha256(Path(c.file).read_bytes())] for c in recipe.cia],
    }
    return _sha256(json.dumps(parts, sort_keys=True).encode())


def _write(path: Path, arrays: dict) -> None:
    """Write under a temporary name, then rename: another process sees the
    whole file or none."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as f:
            np.savez(f, **arrays)
        os.replace(tmp, path)
    except BaseException:
        os.unlink(tmp)
        raise
