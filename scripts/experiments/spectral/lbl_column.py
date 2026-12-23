"""LW line-by-line reference on a test column from the SHARED engine (climt-dev).

Replaces ``scripts/experiments/socrates_phase3/lbl_reference.py``, which ran
linepyline's line kernels (forbidden: they race) on linepyline's line list.
Here the absorption is the one a CORK recipe's table is fitted to, computed
at each layer's own (p, T, composition) instead of on the table's grid:

    κ(ν) = Σ_g q_g · max(k_g(ν; T, p, f_g), 0)
           + q_H2O · max(k_self(ν, T) ρ_H2O + k_for(ν, p, T) (1 − f_H2O), 0)
           + Σ_CIA κ_CIA(ν; T, p)

with exactly the calls ``scripts.spectral.data.kappa.kappa_grid`` makes per
node (``lines.load_lines`` -> ``lines.adjust_lines`` -> ``lbl.absorption`` with
the recipe's cut-off, χ factor and H2O cut-off subtraction; ``continua.
mtckd_self_k`` / ``mtckd_foreign_k``) and the recipe's CIA pairs
(``cork.cia.cia_kappa_on_grid``, as ``cork.build.add_cia``). f_g is the gas's
VMR in the layer (its self-broadening fraction), q_g = x_g M_g / M_mix its mass
fraction (``kappa.mass_fractions``; the background fills the rest). H2O's VMR
comes from the column's specific humidity by CORK's own conversion,
x = q / (q + (1 − q) M_H2O / M_dry) with the planet's M_dry (28.97 on Earth), and CO2's from the column where the
recipe has a CO2 axis; every other absorber is at its ``composition`` VMR.
``--selftest`` checks that one layer's κ equals ``kappa_grid`` on a 1×1 grid.

Radiative transfer is lbl_reference.py's (linepyline's ``two_stream``),
re-implemented in numpy: no scattering, isothermal layers at the layer-mid
temperature, diffusivity D = 1.66 (CORK's), surface emissivity 1, Planck with
linepyline's constants; interfaces [0, midpoints of p_mid, p_s] (TOA first),
(``--interfaces climt``: the column's own interfaces instead, so a thin top
layer has climt's mass), optical depth Δτ = κ Δp / g with g the planet's (``--g`` overrides it:
lbl_reference.py used linepyline's default 9.81 m s^-2 on every planet).

Output ``<out>/lbl_<case>[_<tag>].npz`` in lbl_reference.py's layout, so
``accuracy.lbl_binned`` / ``lbl_heating`` work unchanged: nu (nnu,), lw_up,
lw_dn (nlev+1, nnu) W m^-2 (cm^-1)^-1 both positive, TOA first; p_int_lbl
(nlev+1,); olr; dnu; D; plus ``settings`` (JSON).

Usage (climt-dev, from the repo root):
    python scripts/experiments/spectral/lbl_column.py --case trappist1e_hab2 \
        --recipe trappist1e_hab2_lw_g8 [--iso1] [--cutoff CO2=25] [--g 9.81]
        [--profile CO2=co2_perrin_hartmann_1989]
        [--h2o-conversion cork|linepyline] [--self-width engine|linepyline]
        [--no-cia] [--nu LO HI] [--dnu 0.1]
        [--tag NAME] [--out DIR]
    python scripts/experiments/spectral/lbl_column.py --selftest --case mars --recipe mars_lw_g8
    python scripts/experiments/spectral/lbl_column.py --sanity
Columns come from ``debug_data/spectral/task10/columns_<case>.npz``
(``task10_columns.py``).
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
from scripts.spectral.recipe import load  # noqa: E402
from scripts.spectral.cork.build import line_settings  # noqa: E402
from scripts.spectral.cork.cia import cia_kappa_on_grid  # noqa: E402
from scripts.spectral.data import continua, lbl  # noqa: E402
from scripts.spectral.data import lines as lines_mod  # noqa: E402
from scripts.spectral.data.kappa import kappa_grid, mass_fractions, MOLAR_MASS_G  # noqa: E402

NU_MIN, NU_MAX, DNU = 10.0, 3250.0, 0.1
D_CORK = 1.66
OUT = REPO / "debug_data" / "spectral" / "task10"
RECIPES = REPO / "scripts" / "spectral" / "recipes" / "cork"
# linepyline's physical constants (phys.py), so the Planck function is the old reference's.
H_PL, C_PL, K_PL = 6.626075540e-34, 2.99792458e8, 1.38065812e-23
from climt._core.constants import dry_air_molar_mass  # noqa: E402
M_H2O_CORK = 18.015   # climt/_components/cork/common.py MOLAR_MASS["h2o"]


def planck(nu_cm1, T):
    """B(ν, T) in W m^-2 sr^-1 (cm^-1)^-1, linepyline's ``rtm.Planck``."""
    nu = np.asarray(nu_cm1, float)[None, :] * 100.0
    T = np.atleast_1d(np.asarray(T, float))[:, None]
    u = np.minimum(H_PL * C_PL * nu / K_PL / T, 500.0)
    return 2 * H_PL * C_PL**2 * nu**3 / np.expm1(u) * 100.0


def two_stream(B, Bs, tau_int, D=D_CORK):
    """linepyline ``heavy_lifting_numba.two_stream`` with emissivity 1, in numpy.

    B (nlay, nnu) layer Planck radiance, Bs (nnu,), tau_int (nlay+1, nnu) TOA
    first. Returns (F_up, F_dn) on interfaces, both positive, TOA first."""
    B, Bs = np.pi * B, np.pi * Bs
    dt = np.diff(D * tau_int, axis=0)
    tr = np.where(dt <= 0.0, 1.0, np.where(dt > 700.0, 0.0, np.exp(-np.minimum(dt, 700.0))))
    nlay = B.shape[0]
    dn = np.zeros((nlay + 1, B.shape[1]))
    up = np.zeros_like(dn)
    for k in range(nlay):
        dn[k + 1] = B[k] + (dn[k] - B[k]) * tr[k]
    up[nlay] = Bs
    for k in range(nlay - 1, -1, -1):
        up[k] = B[k] + (up[k + 1] - B[k]) * tr[k]
    return up, dn


def load_column(case):
    c = dict(np.load(OUT / f"columns_{case}.npz"))
    order = np.argsort(c["p_mid"])                      # TOA first
    for k in ("p_mid", "T_mid", "q", "co2_vmr"):
        c[k] = np.asarray(c[k])[order]
    return c


def h2o_vmr(q, conversion, recipe, co2):
    """H2O mole fraction from specific humidity."""
    q = np.asarray(q, float)
    if conversion == "cork":
        return q / np.maximum(q + (1.0 - q) * M_H2O_CORK / dry_air_molar_mass(), 1e-30)
    # linepyline get_number_fraction_from_specific_humidity with the other
    # absorbers at their VMR and the background filling the rest.
    m_b = MOLAR_MASS_G[recipe.background_gas] if recipe.background_gas else 0.0
    others = {g: v for g, v in recipe.composition.items() if g != "H2O"}
    if recipe.co2_vmr_grid is not None:
        others["CO2"] = co2
    f_o = sum(others.values()) if others else 0.0
    m_o = sum(MOLAR_MASS_G[g] * v for g, v in others.items()) if others else 0.0
    m_w = MOLAR_MASS_G["H2O"]
    return q * (m_o + (1 - f_o) * m_b) / (m_w - q * (m_w - m_b))


def layer_vmrs(recipe, c, conversion):
    """[{gas: VMR}] per layer (TOA first) for the recipe's absorbers."""
    out = []
    for i in range(c["p_mid"].size):
        v = dict(recipe.composition)
        if recipe.co2_vmr_grid is not None:
            v["CO2"] = float(c["co2_vmr"][i])
        if recipe.h2o_vmr_grid is not None or "H2O" in recipe.lines:
            v["H2O"] = float(h2o_vmr(c["q"][i], conversion, recipe, v.get("CO2", 0.0)))
        out.append(v)
    return out


def adjust_lines_linepyline_widths(lines, T, p, f):
    """``lines.adjust_lines`` with linepyline's Lorentz widths (validation only):
    γ = γ_air (p − p_self)/p₀ (296/T)^n_air + γ_self p_self/p₀, p₀ = 1.013e5 Pa,
    i.e. the self-broadened width is not scaled with temperature. linepyline
    built the old tables; the shared engine (SOCRATES's adjust_path.f90)
    scales both parts with (296/T)^n_air."""
    nu, S, aL, a_air, a_self, aD = lines_mod.adjust_lines(lines, T, p, f)
    k = lines_mod.P_REF / 1.013e5
    a_self = a_self / (lines_mod.T_REF / T) ** lines.n_air * k
    a_air = a_air * k
    return nu, S, a_air + a_self, a_air, a_self, aD


class LayerKappa:
    """κ(ν) of a recipe at one (T, p, VMRs): kappa_grid's per-node calls."""

    def __init__(self, recipe, nu0, dnu, n, cia=True, self_width="engine"):
        self.recipe, self.nu0, self.dnu, self.n = recipe, nu0, dnu, n
        self.adjust = (lines_mod.adjust_lines if self_width == "engine"
                       else adjust_lines_linepyline_widths)
        self.nu = nu0 + dnu * np.arange(n)
        self.mtckd = bool(recipe.include_mtckd_continuum) and "H2O" in recipe.lines
        self.settings = line_settings(recipe, recipe.include_mtckd_continuum)
        self.cia = cia
        self.line_lists = {}
        for g, s in self.settings.items():
            self.line_lists[g] = lines_mod.load_lines(
                g, max(0.0, nu0 - s.cutoff_cm1), self.nu[-1] + s.cutoff_cm1, "hitran",
                isotopologues=s.isotopologues, sha256=s.sha256)
            print(f"  {g}: {self.line_lists[g].nu.size} lines, cut-off {s.cutoff_cm1:g} cm^-1, "
                  f"isotopologues {s.isotopologues}, subtract_cutoff {s.subtract_cutoff}",
                  flush=True)

    def line_k(self, g, T, p, f):
        ll, s = self.line_lists[g], self.settings[g]
        if ll.nu.size == 0:
            return np.zeros(self.n)
        adj = self.adjust(ll, T, p, f)
        k = lbl.absorption(self.nu0, self.dnu, self.n, adj, s.cutoff_cm1,
                           chi_factor=s.chi_factor, subtract_cutoff=s.subtract_cutoff, T=T)
        return np.maximum(k, 0.0, out=k)

    def __call__(self, T, p, vmr):
        r = self.recipe
        q = mass_fractions(vmr, r.background_gas)
        kap = np.zeros(self.n)
        for g in self.settings:
            kg = self.line_k(g, T, p, float(vmr[g]))
            if g == "H2O" and self.mtckd:
                f = float(vmr["H2O"])
                rho = f * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
                kc = continua.mtckd_self_k(self.nu, T) * rho \
                    + continua.mtckd_foreign_k(self.nu, p, T) * (1.0 - f)
                kg = kg + np.maximum(kc, 0.0, out=kc)
            kap += q[g] * kg
        if self.cia and r.cia:
            bg = r.background_gas
            for c in r.cia:
                kap += cia_kappa_on_grid(
                    c.file, pair=c.pair, vmr_a=c.vmr[0], vmr_b=c.vmr[1], background_gas=bg,
                    absorbers={**r.composition, bg: 1.0 - sum(r.composition.values())},
                    T_grid=np.array([T]), p_grid=np.array([p]), nu_grid=self.nu)[0, 0]
        return kap


def apply_overrides(recipe, iso1=False, cutoffs=None, profiles=None):
    lines = {}
    for g, s in recipe.lines.items():
        s = s._replace(sha256=None)
        if iso1:
            s = s._replace(isotopologues=[1])
        if cutoffs and g in cutoffs:
            s = s._replace(cutoff_cm1=float(cutoffs[g]))
        if profiles and g in profiles:
            s = s._replace(chi_factor=None if profiles[g] == "voigt" else profiles[g])
        lines[g] = s
    return dataclasses.replace(recipe, lines=lines)


def run(case, recipe_stem, *, iso1=False, cutoffs=None, g=None, conversion="cork",
        cia=True, nu_range=(NU_MIN, NU_MAX), dnu=DNU, tag="", out=OUT, self_width="engine",
        profiles=None, interfaces="linepyline"):
    recipe = apply_overrides(load(str(RECIPES / f"{recipe_stem}.toml")), iso1, cutoffs,
                             profiles)
    c = load_column(case)
    g = float(c["g"]) if g is None else float(g)
    nu0, nu1 = nu_range
    n = int(round((nu1 - nu0) / dnu)) + 1
    print(f"[{case} / {recipe_stem}{'/' + tag if tag else ''}] {n} wavenumbers "
          f"{nu0:g}-{nu1:g} cm^-1 at {dnu:g}, g = {g:.4g} m/s^2", flush=True)
    t0 = time.time()
    lk = LayerKappa(recipe, nu0, dnu, n, cia=cia, self_width=self_width)
    vmrs = layer_vmrs(recipe, c, conversion)
    p_mid, T_mid = c["p_mid"], c["T_mid"]
    if interfaces == "climt":     # the column's own interfaces (top at climt's model top)
        p_int = np.sort(np.asarray(c["p_int"], float))
    else:                         # lbl_reference.py's: [0, midpoints of p_mid, p_s]
        p_int = np.concatenate(([0.0], (p_mid[1:] + p_mid[:-1]) / 2, [float(c["ps"])]))
    dp = np.diff(p_int)
    tau = np.zeros((p_mid.size + 1, n))
    for i in range(p_mid.size):
        tau[i + 1] = tau[i] + lk(float(T_mid[i]), float(p_mid[i]), vmrs[i]) * dp[i] / g
    up, dn = two_stream(planck(lk.nu, T_mid), planck(lk.nu, float(c["Ts"]))[0], tau)
    olr = float(up[0].sum() * dnu)
    sfc = float(dn[-1].sum() * dnu)
    settings = dict(case=case, recipe=recipe_stem, iso1=iso1, cutoffs=cutoffs or {}, g=g,
                    h2o_conversion=conversion, cia=cia, self_width=self_width,
                    interfaces=interfaces,
                    nu_range=list(nu_range), dnu=dnu,
                    D=D_CORK, lines={k: dict(cutoff=s.cutoff_cm1, iso=str(s.isotopologues),
                                             chi=s.chi_factor, subtract=s.subtract_cutoff)
                                     for k, s in lk.settings.items()},
                    mtckd=lk.mtckd, background=recipe.background_gas,
                    composition=recipe.composition)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"lbl_{case}{'_' + tag if tag else ''}.npz"
    np.savez(path, nu=lk.nu, lw_up=up, lw_dn=dn, p_int_lbl=p_int, olr=olr, dnu=dnu,
             D=D_CORK, tau_col=tau[-1], settings=json.dumps(settings))
    print(f"[{case}{'/' + tag if tag else ''}] LBL OLR {olr:.3f} W/m^2, surface down "
          f"{sfc:.3f} W/m^2 ({time.time() - t0:.0f} s) -> {os.path.relpath(path, REPO)}",
          flush=True)
    return path


def selftest(case, recipe_stem, layer=None):
    """One layer's κ against kappa_grid on a 1×1 (T, p) grid with the layer's VMRs."""
    recipe = apply_overrides(load(str(RECIPES / f"{recipe_stem}.toml")))
    c = load_column(case)
    i = c["p_mid"].size // 2 if layer is None else layer
    T, p = float(c["T_mid"][i]), float(c["p_mid"][i])
    v = layer_vmrs(recipe, c, "cork")[i]
    nu0, nu1, dnu = 600.0, 700.0, 0.1
    n = int(round((nu1 - nu0) / dnu)) + 1
    mine = LayerKappa(recipe, nu0, dnu, n, cia=False)(T, p, v)
    ref = kappa_grid(composition=v, background_gas=recipe.background_gas,
                     T_grid=np.array([T]), p_grid=np.array([p]),
                     nu_grid=nu0 + dnu * np.arange(n),
                     lines=line_settings(recipe, recipe.include_mtckd_continuum),
                     mtckd=recipe.include_mtckd_continuum)[0, 0]
    rel = np.max(np.abs(mine - ref)) / np.max(np.abs(ref))
    print(f"selftest {case} layer {i} (T {T:.1f} K, p {p:.4g} Pa, {v}): "
          f"max |Δκ| / max κ = {rel:.2e}")
    assert rel < 1e-12, rel
    return rel


def sanity():
    """(a) isothermal column and surface: F_up = πB(T) everywhere, whatever τ;
    (b) isothermal atmosphere at T_a over a surface at T_s with grey τ*:
    F_up,TOA = πB_s e^{−Dτ*} + πB_a (1 − e^{−Dτ*}) exactly for isothermal layers."""
    nu = NU_MIN + DNU * np.arange(int(round((NU_MAX - NU_MIN) / DNU)) + 1)
    rng = np.random.default_rng(0)
    nlay = 30
    tau = np.concatenate([np.zeros((1, nu.size)),
                          np.cumsum(rng.lognormal(0, 3, (nlay, nu.size)), axis=0)])
    T0 = 255.0
    up, dn = two_stream(planck(nu, np.full(nlay, T0)), planck(nu, T0)[0], tau)
    piB = np.pi * planck(nu, T0)[0]
    err_a = np.max(np.abs(up - piB[None, :]))
    olr = up[0].sum() * DNU
    sigma = 2 * np.pi**5 * K_PL**4 / (15 * H_PL**3 * C_PL**2)
    fine = np.linspace(NU_MIN, NU_MAX, 3_240_001)
    exact = np.trapezoid(np.pi * planck(fine, T0)[0], fine)
    print(f"(a) isothermal T = {T0} K, random τ up to {tau[-1].max():.3g}: "
          f"max |F_up − πB| = {err_a:.2e} W/m^2/cm^-1; OLR (Σ πB Δν) = {olr:.6f}, "
          f"∫πB dν over 10-3250 = {exact:.6f}, σT⁴ = {sigma * T0**4:.6f} W/m^2")
    Ta, Ts, ts = 220.0, 290.0, 0.7
    tau_g = np.linspace(0, ts, nlay + 1)[:, None] * np.ones((1, nu.size))
    up, dn = two_stream(planck(nu, np.full(nlay, Ta)), planck(nu, Ts)[0], tau_g)
    tr = np.exp(-D_CORK * ts)
    ref = np.pi * planck(nu, Ts)[0] * tr + np.pi * planck(nu, Ta)[0] * (1 - tr)
    ref_dn = np.pi * planck(nu, Ta)[0] * (1 - tr)
    print(f"(b) grey τ* = {ts}, T_a {Ta} K over T_s {Ts} K: OLR {up[0].sum() * DNU:.6f} vs "
          f"{ref.sum() * DNU:.6f}; surface down {dn[-1].sum() * DNU:.6f} vs "
          f"{ref_dn.sum() * DNU:.6f} W/m^2")
    return err_a


def _cutoffs(items):
    out = {}
    for it in items or []:
        g, v = it.split("=")
        out[g] = float(v)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case")
    ap.add_argument("--recipe")
    ap.add_argument("--iso1", action="store_true", help="every gas at isotopologue 1")
    ap.add_argument("--cutoff", nargs="*", metavar="GAS=CM1")
    ap.add_argument("--profile", nargs="*", metavar="GAS=PROFILE",
                    help="line profile override: voigt or co2_perrin_hartmann_1989")
    ap.add_argument("--g", type=float, help="gravity (default: the column's planet)")
    ap.add_argument("--h2o-conversion", choices=("cork", "linepyline"), default="cork")
    ap.add_argument("--no-cia", action="store_true")
    ap.add_argument("--interfaces", choices=("linepyline", "climt"), default="linepyline",
                    help="climt: the column's own interfaces (for thin top layers)")
    ap.add_argument("--self-width", choices=("engine", "linepyline"), default="engine",
                    help="linepyline: self width not scaled with T (old tables' rule)")
    ap.add_argument("--nu", nargs=2, type=float, default=(NU_MIN, NU_MAX))
    ap.add_argument("--dnu", type=float, default=DNU)
    ap.add_argument("--tag", default="")
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--layer", type=int)
    ap.add_argument("--sanity", action="store_true")
    a = ap.parse_args()
    if a.sanity:
        sanity()
    elif a.selftest:
        selftest(a.case, a.recipe, a.layer)
    else:
        run(a.case, a.recipe, iso1=a.iso1, cutoffs=_cutoffs(a.cutoff), g=a.g,
            conversion=a.h2o_conversion, cia=not a.no_cia, nu_range=tuple(a.nu), dnu=a.dnu,
            tag=a.tag, out=a.out, self_width=a.self_width,
            profiles={k: v for k, v in (x.split("=") for x in a.profile or [])},
            interfaces=a.interfaces)
