"""Cloudy LW checks of Earth CORK band layouts against line-by-line (climt-dev).

The line-by-line reference is kfit_screen's monochromatic two-stream with each
cloudy layer's absorption optical depth added at every wavenumber,

    τ_cloud(ν) = LWP_layer · k_liq(ν) + IWP_layer · k_ice(ν),

k the mass absorption coefficient (m² kg⁻¹) of SOCRATES 25.11's monochromatic
files (droplets type 5, ice aggregates type 8): absorption / (volume fraction ·
density), averaged over the size distributions of one droplet radius, or over
the blocks of one ice-size bin, as scripts/cork_cloud_optics/build_table.py
averages them. CORK's side adds the band average of the same spectra
(build_table.band_average: 250 K Planck weight, i.e. what CorkCloudOptics
returns at that size node for an overcast layer) to every g-point. Both have
absorption only and the same diffusivity 1.66, so the difference is what
band-averaging the cloud and treating it as grey across g costs.

Clouds are overcast (fraction 1), except ``low_liquid_half``: fraction 0.5 in
CORK's emissivity scaling, against 0.5 · cloudy + 0.5 · clear line-by-line
(maximum overlap of one contiguous cloud).

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_clouds.py screen \\
        --layout high_res=gl8:10,250,... --out debug_data/spectral/kfit/clouds_screen.json
    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_clouds.py table \\
        --table small36=spectral_build/kfit_small/earth_lw_small36.nc
"""
import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import kfit_screen as S  # noqa: E402
from climt._components.cork.lw.kernels import DIFFUSIVITY_FACTOR  # noqa: E402

SOCRATES = os.environ.get("SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511")
LIQUID_RADIUS = 12e-6        # m, a node of the cloud optics table
ICE_BIN = (42e-6, 55e-6)     # m, the DE bin used for cirrus and deep anvils

# name: list of (phase, p_top Pa, p_bottom Pa, in-cloud water path kg m^-2), fraction
CLOUDS = {
    "low_liquid": ([("liquid", 80000, 90000, 0.02)], 1.0),
    "low_liquid_half": ([("liquid", 80000, 90000, 0.02)], 0.5),
    "thin_cirrus": ([("ice", 20000, 30000, 0.005)], 1.0),
    "deep_overcast": ([("liquid", 60000, 95000, 0.2), ("ice", 20000, 55000, 0.1)], 1.0),
}


def builder():
    spec = importlib.util.spec_from_file_location(
        "build_cloud_table", REPO / "scripts/cork_cloud_optics/build_table.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class CloudSpectra:
    """Mass absorption spectra of the two particle types, and their band means."""

    def __init__(self):
        self.B = builder()
        blocks = self.B.read_all(SOCRATES)
        liq = blocks[("liquid", "longwave")]
        ice = blocks[("ice", "longwave")]
        self.groups = {
            "liquid": [b for b in liq if np.isclose(b["size"], LIQUID_RADIUS, rtol=1e-3)],
            "ice": [b for b in ice if ICE_BIN[0] <= b["size"] < ICE_BIN[1]],
        }
        assert all(self.groups.values()), {k: len(v) for k, v in self.groups.items()}
        self.ice_de = 1.0 / np.mean([1.0 / b["size"] for b in self.groups["ice"]])

    def spectrum(self, phase, nu):
        out = []
        for block in self.groups[phase]:
            wavelength, absorption = block["data"][:, 0], block["data"][:, 1]
            nu_data = 0.01 / wavelength
            o = np.argsort(nu_data)
            mass = block["volume_fraction"] * self.B.DENSITY[phase]
            out.append(np.interp(nu, nu_data[o], absorption[o]) / mass)
        return np.mean(out, axis=0)

    def band(self, phase, edges):
        limits = np.stack([edges[:-1], edges[1:]], axis=1)
        return np.mean([self.B.band_average(b, self.B.DENSITY[phase], limits, "longwave")["absorption"]
                        for b in self.groups[phase]], axis=0)


def cloud_paths(C, layers):
    """Per-layer in-cloud (liquid, ice) water paths, kg m^-2, TOA first."""
    p = C.c["p_mid"]
    paths = {"liquid": np.zeros(p.size), "ice": np.zeros(p.size)}
    for phase, top, bottom, total in layers:
        m = (p >= top) & (p <= bottom)
        assert m.any(), (phase, top, bottom)
        paths[phase][m] += total * C.dmass[m] / C.dmass[m].sum()
    return paths


def scaled_band_tau(tau, fraction):
    """CorkCloudOptics' longwave overlap scaling of an in-cloud band τ."""
    d = DIFFUSIVITY_FACTOR
    return -np.log((1.0 - fraction) + fraction * np.exp(-d * tau)) / d


class CloudCase:
    def __init__(self, C, spectra, name):
        layers, self.fraction = CLOUDS[name]
        self.C, self.spectra = C, spectra
        self.paths = cloud_paths(C, layers)
        tau_nu = sum(np.outer(self.paths[ph], spectra.spectrum(ph, C.nu)) for ph in self.paths)
        cloudy = C.lbl_profiles(1, tau_nu)
        if self.fraction < 1.0:
            clear = C.lbl_profiles(1)
            cloudy = tuple(self.fraction * a + (1.0 - self.fraction) * b for a, b in zip(cloudy, clear))
        self.lbl = cloudy

    def band_tau(self, edges):
        edges = np.asarray(edges, float)
        tau = sum(np.outer(self.paths[ph], self.spectra.band(ph, edges)) for ph in self.paths)
        return scaled_band_tau(tau, self.fraction)


def metrics(C, lbl_clear, lbl_cloudy, ck_clear, ck_cloudy):
    """Each tuple is (per-band TOA up, per-band surface down, net profile)."""
    lt, ls, ln = lbl_cloudy
    ct, cs, cn = ck_cloudy
    r = dict(d_olr=ct.sum() - lt.sum(), d_sfc=cs.sum() - ls.sum(),
             abs_band_olr=np.abs(ct - lt).sum(), abs_band_sfc=np.abs(cs - ls).sum())
    # cloud radiative effect, LW, positive warming: clear OLR - cloudy OLR;
    # surface: cloudy down - clear down
    r["cre_toa_lbl"] = lbl_clear[0].sum() - lt.sum()
    r["cre_sfc_lbl"] = ls.sum() - lbl_clear[1].sum()
    r["d_cre_toa"] = (ck_clear[0].sum() - ct.sum()) - r["cre_toa_lbl"]
    r["d_cre_sfc"] = (cs.sum() - ck_clear[1].sum()) - r["cre_sfc_lbl"]
    dq = C.heating(cn) - C.heating(ln)
    r["dq_max"] = float(np.abs(dq).max())
    # the part of the heating error the cloud adds to the clear-sky one
    ddq = dq - (C.heating(ck_clear[2]) - C.heating(lbl_clear[2]))
    r["ddq_max"] = float(np.abs(ddq).max())
    r["band_olr"] = (ct - lt).round(3).tolist()
    r["band_sfc"] = (cs - ls).round(3).tolist()
    return {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in r.items()}


def run(layouts, tables):
    spectra = CloudSpectra()
    out = {"ice_effective_dimension_um": spectra.ice_de * 1e6,
           "liquid_radius_um": LIQUID_RADIUS * 1e6, "clouds": {k: [list(map(str, l)) for l in v[0]] + [v[1]]
                                                               for k, v in CLOUDS.items()}}
    recipe = S.lc.apply_overrides(S.load(str(S.L.RECIPE_PATH)))
    for case in S.CASES:
        C = S.Case(case)
        clouds = {name: CloudCase(C, spectra, name) for name in CLOUDS}
        for label, spec in layouts.items():
            qn, edges = spec
            gq = S.quad(qn)
            clear = C.ck(1, edges, gq)
            lbl_clear = C.lbl_bands(1, edges)
            for name, cc in clouds.items():
                cloudy = C.ck(1, edges, gq, cc.band_tau(edges))
                out.setdefault(label, {}).setdefault(case, {})[name] = metrics(
                    C, lbl_clear, C.lbl_bands(1, edges, cc.lbl), clear, cloudy)
        for label, path in tables.items():
            ct, cs, cn, edges = S.table_fluxes(C, path, recipe=recipe)
            lbl_clear = C.lbl_bands(1, edges)
            for name, cc in clouds.items():
                cloudy = S.table_fluxes(C, path, tau_extra=cc.band_tau(edges), recipe=recipe)[:3]
                out.setdefault(label, {}).setdefault(case, {})[name] = metrics(
                    C, lbl_clear, C.lbl_bands(1, edges, cc.lbl), (ct, cs, cn), cloudy)
                out[label][case][name]["band_edges"] = [float(e) for e in edges]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["screen", "table"])
    ap.add_argument("--layout", action="append", default=[],
                    help="label=quad:e0,e1,... (exact state)")
    ap.add_argument("--table", action="append", default=[], help="label=path (built table)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    layouts = {}
    for spec in a.layout:
        label, rest = spec.split("=", 1)
        qn, edges = rest.split(":", 1)
        layouts[label] = (qn, [float(e) for e in edges.split(",")])
    tables = dict(spec.split("=", 1) for spec in a.table)
    out = run(layouts, tables)
    for label in [*layouts, *tables]:
        for case, rows in out[label].items():
            for name, r in rows.items():
                print(f"{label:>10} {case:>9} {name:>16}  OLR {r['d_olr']:+6.2f} sfc {r['d_sfc']:+6.2f}"
                      f"  |band| {r['abs_band_olr']:5.2f}/{r['abs_band_sfc']:5.2f}"
                      f"  CRE lbl {r['cre_toa_lbl']:6.2f}/{r['cre_sfc_lbl']:6.2f}"
                      f" err {r['d_cre_toa']:+6.2f}/{r['d_cre_sfc']:+6.2f}  dq {r['dq_max']:.2f}"
                      f" cloud dq {r['ddq_max']:.2f}")
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
