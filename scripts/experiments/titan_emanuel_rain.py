"""Why EmanuelConvectionPython's methane on Titan does not reach the ground.

Each column is held fixed and the scheme is called repeatedly, feeding its
cloud-base mass flux back, until that flux stops changing: the scheme's
quasi-equilibrium response to a fixed unstable column. One call from a zero
mass flux is no use here, because so little condensate falls that any
evaporation takes all of it, on Earth as well.

The column: temperature on the dry adiabat from the surface, floored at a
tropopause temperature; humidity at ``rh_bl`` of saturation in the lowest
``n_bl`` levels and ``rh_ft`` of saturation above. The test in
tests/test_condensibles.py uses rh_ft = 0 (q = 1e-6), which is drier than
Titan (Huygens measured methane near saturation above ~8 km).

Each row reports the surface precipitation P (mm/day of liquid) and the
precipitation efficiency P / P(no evaporation), where P(no evaporation) has
COEFFR = COEFFS = 0, so all the condensate the updraught sheds reaches the
ground.

    conda run -n climt python scripts/experiments/titan_emanuel_rain.py
"""
from datetime import timedelta

import numpy as np

import climt
from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython
from climt._core.condensibles import compute_qs, get_condensible_params

NLEV = 30


def column(p_surf, T_surf, T_trop, rh_bl, rh_ft, n_bl=5):
    p = np.linspace(p_surf, 10.0, NLEV)
    ph = np.empty(NLEV + 1)
    ph[1:-1] = 0.5 * (p[1:] + p[:-1])
    ph[0] = p_surf + 0.5 * (p[0] - p[1])
    ph[-1] = 5.0
    cond = get_condensible_params()
    conv = EmanuelConvectionPython()
    kappa = conv._params.RD / conv._params.CPD
    T = np.maximum(T_surf * (p / p_surf) ** kappa, T_trop)
    qs = compute_qs(T.reshape(-1, 1), p.reshape(-1, 1), cond, conv._params.RD).ravel()
    q = rh_ft * qs
    q[:n_bl] = rh_bl * qs[:n_bl]
    q = np.maximum(q, 1e-6)
    return {
        "air_temperature": T.reshape(-1, 1),
        "specific_humidity": q.reshape(-1, 1),
        "eastward_wind": np.zeros((NLEV, 1)),
        "northward_wind": np.zeros((NLEV, 1)),
        "air_pressure": p.reshape(-1, 1),
        "air_pressure_on_interface_levels": ph.reshape(-1, 1),
        "cloud_base_mass_flux": np.zeros(1),
    }


def settled(state, n_calls=400, **params):
    conv = EmanuelConvectionPython(**params)
    state = {k: v.copy() for k, v in state.items()}
    for _ in range(n_calls):
        _, diag = conv.array_call(state, timedelta(minutes=5))
        state["cloud_base_mass_flux"] = np.asarray(diag["cloud_base_mass_flux"]).copy()
    return float(np.ravel(diag["convective_precipitation_rate"])[0]), \
        float(state["cloud_base_mass_flux"][0])


def report(label, state, **params):
    p, mb = settled(state, **params)
    p0, _ = settled(state, **{**params, "COEFFR": 0.0, "COEFFS": 0.0})
    eff = p / p0 if p0 > 0 else float("nan")
    print(f"  {label:<46s} P = {p:8.3f}  P(no evap) = {p0:8.3f}  "
          f"efficiency = {eff:5.2f}  M_b = {mb:.2e}")


def main():
    print("Earth (300 K surface, 1000 hPa)")
    earth = dict(p_surf=1000.0, T_surf=300.0, T_trop=200.0, rh_bl=0.9)
    for rh_ft in (0.0, 0.5, 0.8):
        report(f"defaults, rh_ft = {rh_ft}", column(**earth, rh_ft=rh_ft))
    report("everything falls as snow (OMTRAIN = 5.5)", column(**earth, rh_ft=0.5),
           OMTRAIN=5.5, COEFFR=0.8)

    climt.load_atmospheric_properties("titan")
    try:
        cond = get_condensible_params()
        print(f"\nTitan (94 K surface, 1467 hPa); methane freezes at {cond.T_freeze} K, "
              "so 'rain' is only the air warmer than that")
        titan = dict(p_surf=1467.0, T_surf=94.0, T_trop=70.0, rh_bl=0.9)
        for rh_ft in (0.0, 0.5, 0.8):
            report(f"defaults, rh_ft = {rh_ft}", column(**titan, rh_ft=rh_ft))
        # A methane drop on Titan falls at ~1.6 m/s (Lorenz 1993); with the
        # surface air density p/(R T) = 5.1 kg/m3 and g = 1.352, omega =
        # rho g w ~ 11 Pa/s. Earth's OMTRAIN = 50 Pa/s is ~4 m/s at 1.2 kg/m3.
        state = column(**titan, rh_ft=0.5)
        report("liquid all the way (OMTSNOW = 50, COEFFS = 1)", state,
               OMTSNOW=50.0, COEFFS=1.0)
        report("liquid, Titan fall speed (11 Pa/s)", state,
               OMTRAIN=11.0, OMTSNOW=11.0, COEFFS=1.0)
        report("liquid, Titan fall speed, rh_ft = 0.8",
               column(**titan, rh_ft=0.8), OMTRAIN=11.0, OMTSNOW=11.0, COEFFS=1.0)
        report("defaults, SIGS = 0 (no rain outside cloud)", state, SIGS=0.0)
        report("defaults, ELCRIT = 0.01", state, ELCRIT=0.01)
    finally:
        climt.reset_atmospheric_properties()


if __name__ == "__main__":
    main()
