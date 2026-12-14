"""Command line: ``python -m scripts.spectral.socrates <command>``.

- ``build <recipe.toml> [--out DIR] [--bands 1,2]``: build a spectral file;
  ``DIR`` defaults to ``debug_data/socrates_spectral/<recipe file stem>/``.
- ``inspect <file>``: bands, absorbers and k-term counts of a spectral file.
- ``compare <a> <b> [--fluxes ...]``: k-term counts side by side and,
  with ``--fluxes``, SOCRATES (harness) fluxes of both files on one column,
  with the same gas-overlap method on both sides.
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

from .recipe import REPO, Recipe
from .specfile import GAS_NAMES, read_spectral_file

SHORT = {1: "H2O", 2: "CO2", 3: "O3", 4: "N2O", 5: "CO", 6: "CH4", 7: "O2", 13: "N2",
         23: "H2", 24: "He", 37: "Ar"}


def _gas_name(type_id: int) -> str:
    return SHORT.get(type_id, GAS_NAMES[type_id - 1] if 0 < type_id <= len(GAS_NAMES)
                     else f"gas{type_id}")


def _cm1(bands_m):
    b = np.asarray(bands_m, float)
    return 0.01 / b.max(axis=1), 0.01 / b.min(axis=1)


def _kterms(spec):
    """{band: [(label, n_k), ...]} in block 4 then block 18 order."""
    gas_n = {(g.band, g.gas_index): len(g.k) for g in spec.gas_k}
    cont_n = {(c.band, c.cont_index): (len(c.k), c.overlap) for c in spec.cont_k}
    out = {}
    for i in range(spec.n_band):
        row = [(_gas_name(spec.gases[g - 1]), gas_n.get((i + 1, g), 0))
               for g in spec.band_gases[i]]
        for c in (spec.band_continua[i] if spec.band_continua else []):
            g1, g2 = spec.continua[c - 1]
            n, ov = cont_n.get((i + 1, c), (0, 0))
            label = f"{_gas_name(spec.gases[g1 - 1])}-{_gas_name(spec.gases[g2 - 1])}"
            row.append((label + (f"(ov{ov})" if ov else ""), n))
        out[i + 1] = row
    return out


def inspect(path: str) -> str:
    spec = read_spectral_file(path)
    lo, hi = _cm1(spec.bands_m)
    lines = [f"{path}",
             f"bands: {spec.n_band}; gases: "
             + ", ".join(f"{i}={_gas_name(t)}" for i, t in enumerate(spec.gases, 1))]
    if spec.continua:
        lines.append("continua: " + ", ".join(
            f"{j}={_gas_name(spec.gases[a - 1])}-{_gas_name(spec.gases[b - 1])}"
            for j, (a, b) in enumerate(spec.continua, 1)))
    if spec.lookup_t is not None:
        n_p, n_t = np.asarray(spec.lookup_t).shape
        lines.append(f"lookup: {n_p} p x {n_t} T"
                     + (f", gas fractions {np.asarray(spec.gas_fractions).tolist()}"
                        if spec.gas_fractions is not None else ""))
    if spec.cont_lookup_t is not None:
        t = np.asarray(spec.cont_lookup_t)
        lines.append(f"continuum lookup: {t.size} T ({t.min():g}-{t.max():g} K)")
    extras = [n for n, x in (("Planck", spec.planck), ("solar", spec.solar_fraction),
                             ("Rayleigh", spec.rayleigh)) if x is not None]
    if spec.exclusions:
        extras.append("exclusions")
    if spec.verbatim_blocks:
        extras.append(f"{len(spec.verbatim_blocks)} verbatim blocks")
    lines.append("also: " + (", ".join(extras) or "-"))
    lines.append(f"{'band':>4} {'cm-1':>15}  absorbers (k-terms), block 4 order first")
    total = 0
    for b, row in _kterms(spec).items():
        total += sum(n for _, n in row)
        lines.append(f"{b:4d} {lo[b - 1]:7.1f}-{hi[b - 1]:<7.1f}  "
                     + "  ".join(f"{name}:{n}" for name, n in row))
    lines.append(f"total k-terms: {total}")
    return "\n".join(lines)


def compare(a: str, b: str, fluxes: bool = False, r_gas: float = 287.05,
            gases: dict | None = None, overlap: str = "k_eqv_scl") -> str:
    sa, sb = read_spectral_file(a), read_spectral_file(b)
    out = [f"A: {a}", f"B: {b}"]
    if sa.n_band != sb.n_band or not np.allclose(sa.bands_m, sb.bands_m, rtol=1e-6):
        out.append("bands differ: per-band comparison skipped")
        return "\n".join(out)
    ka, kb = _kterms(sa), _kterms(sb)
    out.append(f"{'band':>4}  k-terms A | B")
    for band in ka:
        da, db = dict(ka[band]), dict(kb[band])
        keys = list(da) + [k for k in db if k not in da]
        out.append(f"{band:4d}  " + "  ".join(f"{k}:{da.get(k, '-')}|{db.get(k, '-')}"
                                              for k in keys))
    if fluxes:
        from .harness import harness
        source = "sw" if sa.solar_fraction is not None else "lw"
        p0 = 1e5
        p = np.linspace(100.0, p0, 61)
        t = np.clip(288.0 * (p / p0) ** (287.05 * 0.0065 / 9.80665), 200.0, 300.0)
        gases = gases or {"co2": 6.07e-4, "h2o": 3e-3}
        res = [harness.column_fluxes(source, f, p, t, gases, r_gas=r_gas, gas_overlap=overlap)
               for f in (a, b)]
        out.append(f"fluxes ({source}, gas_overlap={overlap}, r_gas={r_gas}, gases={gases}):")
        out.append(f"  TOA up A {res[0]['flux_up'][0]:.3f}  B {res[1]['flux_up'][0]:.3f}  "
                   f"diff {res[1]['flux_up'][0] - res[0]['flux_up'][0]:+.3f} W m-2")
        out.append(f"  surface down A {res[0]['flux_down'][-1]:.3f}  "
                   f"B {res[1]['flux_down'][-1]:.3f}  "
                   f"diff {res[1]['flux_down'][-1] - res[0]['flux_down'][-1]:+.3f} W m-2")
        ua, ub = res[0]["flux_up_band"][0], res[1]["flux_up_band"][0]
        out.append("  TOA up per band B-A: " + " ".join(f"{d:+.2f}" for d in ub - ua))
    return "\n".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m scripts.spectral.socrates")
    sub = ap.add_subparsers(dest="cmd", required=True)
    pb = sub.add_parser("build", help="build a spectral file from a recipe")
    pb.add_argument("recipe")
    pb.add_argument("--out", help="output directory "
                    "(default debug_data/socrates_spectral/<recipe stem>)")
    pb.add_argument("--bands", help="comma-separated 1-based bands (a checking subset)")
    pi = sub.add_parser("inspect", help="summarise a spectral file")
    pi.add_argument("file")
    pc = sub.add_parser("compare", help="compare two spectral files")
    pc.add_argument("a")
    pc.add_argument("b")
    pc.add_argument("--fluxes", action="store_true", help="also compare harness fluxes")
    pc.add_argument("--r-gas", type=float, default=287.05, help="J kg-1 K-1")
    pc.add_argument("--gas", action="append", default=[], metavar="NAME=MMR",
                    help="gas mass mixing ratio (repeatable), e.g. co2=6.07e-4")
    pc.add_argument("--overlap", default="k_eqv_scl",
                    choices=["k_eqv_scl", "random", "random_resort_rebin"],
                    help="SOCRATES gas overlap on both files (default k_eqv_scl); "
                         "random_resort_rebin does not rebin here (the harness leaves "
                         "n_esft_red unset), so it is random overlap with resorting only")
    args = ap.parse_args(argv)

    if args.cmd == "build":
        from .build import build
        recipe = Recipe.load(args.recipe)
        out = args.out or os.path.join(REPO, "debug_data", "socrates_spectral", recipe.stem)
        bands = [int(x) for x in args.bands.split(",")] if args.bands else None
        path = build(recipe, out, bands=bands)
        print(inspect(path))
    elif args.cmd == "inspect":
        print(inspect(args.file))
    else:
        gases = {k.lower(): float(v) for k, v in (g.split("=") for g in args.gas)}
        print(compare(args.a, args.b, args.fluxes, args.r_gas, gases or None, args.overlap))
    return 0


if __name__ == "__main__":
    sys.exit(main())
