"""The ``earth_sw`` table against RRTMG's shortwave on saved AMIP radiation states.

The six global snapshots, helpers and cases of ``cork_vs_rrtmg_amip_states.py``,
shortwave only, for two CORK set-ups:

- ``earth_sw``: ``earth_sw`` with ``earth_sw_cloud_optics`` (H2O, CO2, O3, O2 and
  CH4 from the saved state);
- ``low_res``: ``earth_low_res_sw`` with ``earth_default_cloud_optics``.

``overcast`` sets every cloudy layer's fraction to 1 with the same water, which
takes McICA overlap and CORK's fraction scaling out of the comparison.

    python scripts/experiments/cork_earth_sw_amip_states.py STATES --month 2005-01   # one process per month
    python scripts/experiments/cork_earth_sw_amip_states.py STATES --summary
"""
import argparse
import os

import numpy as np

import cork_vs_rrtmg_amip_states as V

climt = V.climt
OUT = os.path.join(V.OUTPUT, "earth_sw")
SETUPS = {"earth_sw": ("earth_sw", "earth_sw_cloud_optics"),
          "low_res": ("earth_low_res_sw", "earth_default_cloud_optics")}
UP, DOWN = "upwelling_shortwave_flux_in_air", "downwelling_shortwave_flux_in_air"
HEATING = "air_temperature_tendency_from_shortwave"


def zonal(up, down, heating):
    net = down - up
    return np.concatenate([[x.mean(-1) for x in (net[-1], net[0], down[-1])], heating.mean(-1)])


def run(states, month):
    seed = V.offline.run_attributes(states)["seed_base"]
    rrtmg = V.RRTMG().components[0]
    base = V.CORK()
    setups = {k: (climt.CorkShortwaveRadiation(optics="correlated_k", table=t), climt.CorkCloudOptics(table=c))
              for k, (t, c) in SETUPS.items()}
    out = {}
    for index in V.SAMPLES:
        number, _, state, saved = V.read_sample(states, month, index)
        out.setdefault("pressure", []).append(state["air_pressure"].values.mean(2))
        for suffix, inputs in (("", state), ("_overcast", V.overcast(state))):
            np.random.seed(seed + number)
            d = rrtmg(inputs)[1]
            sky = {s: {n: np.asarray(d[n + x].values) for n in (UP, DOWN)}
                   for s, x in (("cloudy", ""), ("clear", V.CLEAR))}
            for s, x in (("cloudy", ""), ("clear", V.CLEAR)):
                out.setdefault(f"rrtmg{suffix}/{s}", []).append(zonal(
                    sky[s][UP], sky[s][DOWN], d[HEATING + x].to_units("degK day^-1").values))
            if not suffix:
                off = max(abs(sky[s][n][-1] - saved[n + x]).max() for n in (UP, DOWN)
                          for s, x in (("cloudy", ""), ("clear", V.CLEAR)) if n + x in saved)
                assert off < 1e-3, off
            factor = V.earth_sun_factor(sky, inputs)
            cork = base.state(inputs, factor)
            for name, (shortwave, clouds) in setups.items():
                optics = clouds(cork)
                for s in ("cloudy", "clear"):
                    x = {**cork, **optics}
                    if s == "clear":
                        tau = "shortwave_optical_thickness_due_to_cloud"
                        x[tau] = optics[tau] * 0.0
                    d2 = shortwave(x)[1]
                    out.setdefault(f"{name}{suffix}/{s}", []).append(zonal(
                        *(np.asarray(d2[n].values) for n in (UP, DOWN, HEATING))))
        print(month, index, "done", flush=True)
    os.makedirs(OUT, exist_ok=True)
    np.savez(os.path.join(OUT, f"{month}.npz"), **{k: np.array(v) for k, v in out.items()})


def summary():
    files = [np.load(os.path.join(OUT, f"{m}.npz")) for m in V.MONTHS]
    data = {k: np.concatenate([f[k] for f in files]) for k in files[0].files}
    nlat = data["pressure"].shape[-1]
    w = np.polynomial.legendre.leggauss(nlat)[1]
    w = w / w.sum()
    p = data.pop("pressure").mean(0) @ w
    z = {k: v.mean(0) for k, v in data.items()}
    m = {k: v @ w for k, v in z.items()}
    print("global means, W m-2; air = absorbed at the top - at the surface; cre = cloudy - clear")
    print(f"{'':20s}" + "".join(f"{a + ' ' + b:>14s}" for a in ("clear", "cloudy", "cre") for b in ("top", "sfc", "air")))
    for suffix in ("", "_overcast"):
        for name in ("rrtmg", *SETUPS):
            rows = [np.array([m[f"{name}{suffix}/{s}"][0], m[f"{name}{suffix}/{s}"][1]]) for s in ("clear", "cloudy")]
            rows.append(rows[1] - rows[0])
            print(f"{name + suffix:20s}" + "".join(f"{x:14.2f}" for r in rows for x in (r[0], r[1], r[0] - r[1])))
    print("sunlight at the top:", {k: round(m[f"{k}/clear"][2], 2) for k in ("rrtmg", *SETUPS)})
    for name in SETUPS:
        for s in ("clear", "cloudy"):
            d = z[f"{name}/{s}"] - z[f"rrtmg/{s}"]
            dq = m[f"{name}/{s}"][3:] - m[f"rrtmg/{s}"][3:]
            trop = p > V.TROPOPAUSE
            print(f"{name:9s}{s:7s} largest zonal-mean difference: top {abs(d[0]).max():.2f}, surface "
                  f"{abs(d[1]).max():.2f} W m-2; heating {np.round(dq[trop][abs(dq[trop]).argmax()], 2)} K/day below "
                  f"100 hPa, {np.round(dq[~trop][abs(dq[~trop]).argmax()], 2)} above, at "
                  f"{p[~trop][abs(dq[~trop]).argmax()] / 100:.1f} hPa")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("states")
    parser.add_argument("--month", choices=V.MONTHS)
    parser.add_argument("--summary", action="store_true")
    a = parser.parse_args()
    if a.month:
        run(a.states, a.month)
    if a.summary:
        summary()
