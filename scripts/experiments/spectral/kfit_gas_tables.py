"""Built Earth LW tables with O3, CH4 and N2O against line-by-line (climt-dev).

Two routes, both on the frozen RCE and MLS columns with the gases at
kfit_gases.py's amounts (O3 from init_ozone, CH4 1.79 ppm, N2O 0.32 ppm):

harness  the table read by climt's own interpolators on the line-by-line
         reference's layers (``kfit_screen.table_fluxes``'s route), with the
         minor gases added by climt's runtime (``minor_gases.minor_gas_tau``):
         fluxes, per-band errors, heating to the model top, the forcing of
         2x CO2, 2x CH4, 2x N2O and of each gas, and three overcast clouds
         (cloud radiative effect) against the same line-by-line column;
component  ``CorkLongwaveRadiation`` itself on a 1x1 state built from the
         column (``kfit_component_check.run``'s state), OLR and surface down.

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_gas_tables.py \
        --table small42=spectral_build/kfit_gases/earth_lw_small42_gases.nc
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
import kfit_gases as KG  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

lc = L.lc
ALL = {"O3": 1, "CH4": 1, "N2O": 1}
EXPERIMENTS = {   # label -> (base amounts, perturbed amounts, CO2 factor of the perturbed)
    "2xCO2": (ALL, ALL, 2),
    "O3": ({"CH4": 1, "N2O": 1}, ALL, 1),
    "CH4": ({"O3": 1, "N2O": 1}, ALL, 1),
    "N2O": ({"O3": 1, "CH4": 1}, ALL, 1),
    "2xCH4": (ALL, {"O3": 1, "CH4": 2, "N2O": 1}, 1),
    "2xN2O": (ALL, {"O3": 1, "CH4": 1, "N2O": 2}, 1),
}


def harness(G, path, amounts, x=1, tau_extra=None, recipe=None):
    """Per-band TOA up, surface down and net profile of a built table with the
    minor gases at ``amounts`` (times kfit_gases' amounts), CO2 x ``x``."""
    from climt._components.cork.optics.correlated_k import k_log_tp, load_k_table
    from climt._components.cork.optics import minor_gases as mg
    C = G.C
    recipe = recipe or lc.apply_overrides(load(str(L.RECIPE_PATH)))
    c = dict(C.c, co2_vmr=np.asarray(C.c["co2_vmr"]) * x)
    k, w, f_lay, f_sfc, edges = L.table_kg(path, c, recipe)       # k (nlay, nb, ng)
    nlay, nb, ng = k.shape
    tau = np.moveaxis(k * C.dmass[:, None, None], 0, -1)[..., None]  # (nb, ng, nlay, 1)
    table = load_k_table(str(path))
    names = mg.minor_gas_names(table)
    if names:
        arrays = dict(minor_k=np.asarray(table["minor_k_coefficients"], float),
                      T_grid=np.asarray(table["temperature_grid"], float),
                      p_grid_log=np.asarray(table["pressure_grid_log"], float),
                      weights=np.asarray(table["gpoint_weights"], float),
                      mask=mg.band_mask(table),
                      mass_ratio=np.array([mg.mass_ratio(g) for g in names]))
        vmr = np.stack([KG.vmr(C.c, g) * amounts.get(g, 0) for g in names])[:, :, None]
        tau = mg.minor_gas_tau(np, arrays, tau, C.c["T_mid"][:, None],
                               np.log(np.maximum(C.c["p_mid"], 1.0))[:, None], vmr,
                               C.dmass[:, None], k_log_tp(table))
    dtau = np.moveaxis(tau[..., 0], -1, 0)                       # (nlay, nb, ng)
    if tau_extra is not None:
        dtau = dtau + tau_extra[:, :, None]
    sig_l = L.SIGMA * c["T_mid"] ** 4
    sig_s = L.SIGMA * float(c["Ts"]) ** 4
    up, dn = L.rt(np.repeat(f_lay * sig_l[:, None], ng, axis=1), np.repeat(f_sfc * sig_s, ng),
                  dtau.reshape(nlay, nb * ng))
    ww = np.asarray(w, float).reshape(-1)
    return ((up[0] * ww).reshape(nb, ng).sum(1), (dn[-1] * ww).reshape(nb, ng).sum(1),
            up @ ww - dn @ ww, list(edges))


def lbl(G, edges, amounts, x=1, tau_nu=None):
    C = G.C
    extra = G.extra(amounts)
    if tau_nu is not None:
        extra = extra + tau_nu
    up, dn = L.rt(C.piB, C.piBs, (C.kl[x] + C.kc) * C.dmass[:, None] + extra)
    return C.lbl_bands(1, edges, (up, dn))


def component(case, path, amounts, co2_factor=1.0):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkLongwaveRadiation
    from climt._components.cork.optics.minor_gases import MINOR_GAS_STATE_NAME
    c = np.load(Path(L.LBL_DIR) / f"columns_{case}.npz")
    nz = c["p_mid"].size
    comp = CorkLongwaveRadiation(optics="correlated_k", table=str(path))
    state = get_default_state([comp], grid_state=get_grid(nx=1, ny=1, nz=nz,
                                                          p_surf_in_Pa=float(c["ps"])))
    state["air_pressure"].values[:, 0, 0] = c["p_mid"]
    state["air_pressure_on_interface_levels"].values[:, 0, 0] = c["p_int"]
    state["air_temperature"].values[:, 0, 0] = c["T_mid"]
    state["surface_temperature"].values[:] = float(c["Ts"])
    state["specific_humidity"].values[:, 0, 0] = c["q"]
    state["mole_fraction_of_carbon_dioxide_in_air"].values[:, 0, 0] = c["co2_vmr"] * co2_factor
    state["surface_longwave_emissivity"].values[:] = 1.0
    cb = L.column(case)
    for g, name in MINOR_GAS_STATE_NAME.items():
        if name in state:
            state[name].values[:, 0, 0] = KG.vmr(cb, g)[::-1] * amounts.get(g, 0)
    _, d = comp(state)
    up = np.asarray(d["upwelling_longwave_flux_in_air"].values).reshape(-1)
    dn = np.asarray(d["downwelling_longwave_flux_in_air"].values).reshape(-1)
    return float(up[-1]), float(dn[0])


def evaluate(G, case, path, spectra):
    import kfit_clouds as KC
    recipe = lc.apply_overrides(load(str(L.RECIPE_PATH)))
    ct, cs, cn, edges = harness(G, path, ALL, recipe=recipe)
    lt, ls, ln = lbl(G, edges, ALL)
    C = G.C
    r = dict(d_olr=ct.sum() - lt.sum(), d_sfc=cs.sum() - ls.sum(),
             abs_band_olr=np.abs(ct - lt).sum(), abs_band_sfc=np.abs(cs - ls).sum(),
             band_olr=(ct - lt).round(3).tolist(), band_sfc=(cs - ls).round(3).tolist(),
             olr_lbl=lt.sum(), sfc_lbl=ls.sum(), band_edges=edges)
    dq = C.heating(cn) - C.heating(ln)
    p = C.c["p_mid"]
    r["dq_profile"] = [[float(a), float(b)] for a, b in zip(p / 100.0, dq)]
    r["dq_max_upper"] = float(np.abs(dq[p < 55000]).max())
    r["dq_max_90_160"] = float(np.abs(dq[(p > 8000) & (p < 17000)]).max())
    r["dq_max_below_550"] = float(np.abs(dq[p >= 55000]).max())
    for lab, (a0, a1, x) in EXPERIMENTS.items():
        c0, s0, _, _ = harness(G, path, a0, recipe=recipe)
        c1, s1, _, _ = harness(G, path, a1, x=x, recipe=recipe)
        l0, m0, _ = lbl(G, edges, a0)
        l1, m1, _ = lbl(G, edges, a1, x=x)
        r[f"F_{lab}_lbl"] = float(l0.sum() - l1.sum())
        r[f"dF_{lab}"] = float((c0.sum() - c1.sum()) - (l0.sum() - l1.sum()))
        r[f"dFs_{lab}"] = float((s1.sum() - s0.sum()) - (m1.sum() - m0.sum()))
    r["clouds"] = {}
    for name in ("low_liquid", "thin_cirrus", "deep_overcast"):
        layers, f = KC.CLOUDS[name]
        paths = KC.cloud_paths(C, layers)
        tau_nu = sum(np.outer(paths[ph], spectra.spectrum(ph, C.nu)) for ph in paths)
        tau_b = sum(np.outer(paths[ph], spectra.band(ph, np.asarray(edges, float))) for ph in paths)
        cc = harness(G, path, ALL, tau_extra=KC.scaled_band_tau(tau_b, f), recipe=recipe)[:3]
        lcl = lbl(G, edges, ALL, tau_nu=tau_nu)
        r["clouds"][name] = KC.metrics(C, (lt, ls, ln), lcl, (ct, cs, cn), cc)
    olr, sdn = component(case, path, ALL)
    r["component_d_olr"], r["component_d_sfc"] = olr - lt.sum(), sdn - ls.sum()
    olr2 = component(case, path, ALL, 2.0)[0]
    r["component_dF_2xCO2"] = (olr - olr2) - r["F_2xCO2_lbl"]
    olr0 = component(case, path, {"CH4": 1, "N2O": 1})[0]
    r["component_dF_O3"] = (olr0 - olr) - r["F_O3_lbl"]
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}


def main():
    import kfit_clouds as KC
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="append", required=True, help="LABEL=PATH")
    ap.add_argument("--out", default=str(L.OUT / "gas_tables_eval.json"))
    a = ap.parse_args()
    spectra = KC.CloudSpectra()
    res = {}
    for case in KG.CASES:
        G = KG.GasCase(case)
        for spec in a.table:
            lab, path = spec.split("=", 1)
            r = evaluate(G, case, path, spectra)
            res[f"{lab}|{case}"] = r
            print(f"{lab:8s} {case:10s} OLR {r['d_olr']:+5.2f} sfc {r['d_sfc']:+5.2f} "
                  f"(component {r['component_d_olr']:+5.2f}/{r['component_d_sfc']:+5.2f})  "
                  f"|band| {r['abs_band_olr']:.2f}/{r['abs_band_sfc']:.2f}  "
                  + " ".join(f"{k} {r['dF_' + k]:+.2f}" for k in EXPERIMENTS)
                  + f"  dq {r['dq_max_upper']:.2f}/{r['dq_max_90_160']:.2f}/{r['dq_max_below_550']:.2f}",
                  flush=True)
            print("      clouds: " + "  ".join(
                f"{n} {v['d_olr']:+5.2f}/{v['d_sfc']:+5.2f} CRE {v['d_cre_toa']:+5.2f}/{v['d_cre_sfc']:+5.2f}"
                for n, v in r["clouds"].items()), flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
