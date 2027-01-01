"""First-principles check of Emanuel's falling-precipitation closure, Earth vs Titan.

Emanuel (1991) treats rain in the unsaturated downdraft shaft as a mixing ratio
q_r falling at a constant pressure velocity ω (OMTRAIN / OMTSNOW, Pa/s) and
evaporating at

    E = COEFF · (1 − S) / (2e3 + 1e4 / (p_hPa · qs)) · sqrt(q_r)      [s⁻¹]

(the code writes it as p(qs − q̄)/(1e4 + 2e3 p qs)).  This script builds both
ω and the coefficient from single-drop physics:

* fall speed: drag balance on an oblate drop, Loftus & Wordsworth (2021) Eqs 2, 6-8;
* evaporation: Maxwell diffusional mass loss with thermal (F_k) and vapour
  diffusion (F_d) resistances and the Beard-Pruppacher ventilation factor
  (Loftus & Wordsworth 2021 Eq 12);
* both integrated over an exponential (Marshall-Palmer) size distribution.

The drops themselves are ``climt._core.raindrops``; the numbers for the air are this
script's own. Property values are near-surface values; Titan gas properties of N2 at ~92 K are
from standard tables to about ±10%.
"""
import numpy as np

from climt._core import raindrops

RGAS = 8.314462

EARTH = dict(
    name="Earth", g=9.81, p=850e2, T=285.0, R_air=287.0, cp_air=1004.0,
    eta=1.77e-5, K=0.0250, M_v=0.018015, L=2.47e6, rho_l=1000.0, sigma=0.0742,
    fuller=(13.1, 18.015, 19.7, 28.97),  # diffusion volume, molar mass of vapour / air
    x_cond=1.0,
)
TITAN = dict(
    name="Titan", g=1.352, p=1400e2, T=92.0, R_air=303.4, cp_air=1040.0,
    eta=6.3e-6, K=8.8e-3, M_v=0.016043, L=5.36e5, rho_l=451.0, sigma=0.0187,
    fuller=(25.14, 16.043, 18.5, 28.013),
    x_cond=1.0,  # CH4 mole fraction in the drop; set < 1 for dissolved N2
)


def e_sat(P, T):
    if P["name"] == "Earth":
        TC = T - 273.15
        return 611.2 * np.exp(17.67 * TC / (243.5 + TC))
    # Rankine-Kirchhoff, anchored at the CH4 triple point (90.694 K, 11.696 kPa)
    Ttr, ptr, Rv = 90.694, 11696.0, RGAS / 0.016043
    dcp = 2232.0 - 3469.0  # cp_vapour - c_liquid
    L0 = 5.36e5  # at the triple point
    return ptr * (T / Ttr) ** (dcp / Rv) * np.exp((L0 - dcp * Ttr) / Rv * (1 / Ttr - 1 / T))


def drop_constants(P):
    vapour, molar_vapour, air, molar_air = P["fuller"]
    return raindrops.DropConstants(
        gravity=P["g"], liquid_density=P["rho_l"], surface_tension=P["sigma"], viscosity=P["eta"],
        conductivity=P["K"], r_vap=RGAS / P["M_v"], volume_vapour=vapour, volume_air=air,
        molar_mass_vapour=molar_vapour, molar_mass_air=molar_air)


def derived(P):
    P = dict(P)
    P["rho_a"] = P["p"] / (P["R_air"] * P["T"])
    P["Rv"] = RGAS / P["M_v"]
    P["drop"] = c = drop_constants(P)
    P["D"] = raindrops.diffusivity(P["p"], P["T"], c)
    P["es"] = e_sat(P, P["T"])
    eps = P["M_v"] / (RGAS / P["R_air"])
    P["qs"] = eps * P["es"] / (P["p"] - (1 - eps) * P["es"])
    P["F_k"] = raindrops.heat_resistance(P["T"], P["L"], c)
    P["F_d"] = raindrops.vapour_resistance(P["T"], P["es"] * P["x_cond"], P["D"], c)
    P["l_cap"] = raindrops.capillary_length(P["rho_a"], c)
    P["Sc"] = P["eta"] / (P["D"] * P["rho_a"])
    return P


def axis_ratio(r, P):
    return raindrops.axis_ratio(r, P["l_cap"])


def v_terminal(r, P):
    return raindrops.terminal_speed(r, P["rho_a"], P["drop"])


def ventilation(r, v, P):
    return raindrops.ventilation(r, v, P["rho_a"], P["D"], P["drop"])


# ---------------------------------------------------------------- bulk closure
def bulk(P, N0, rain_flux):
    """Mass-weighted fall speed and evaporation coefficient for an MP spectrum
    carrying `rain_flux` (kg m⁻² s⁻¹), solving for the slope λ."""
    s = raindrops.rain_sums(rain_flux, N0, raindrops.drops_of_all_sizes(P["rho_a"], P["D"], P["drop"]))
    q_r = s.content / P["rho_a"]
    # dm/dt = 2π D f_v (S−1)/(F_k+F_d) per drop  →  per unit (1−S)
    evap = s.evaporation / (P["F_k"] + P["F_d"]) / P["rho_a"]
    evap_noV = s.unventilated / (P["F_k"] + P["F_d"]) / P["rho_a"]
    return dict(lam=s.slope, Dm=4 / s.slope, q_r=q_r, w=s.fall_speed, omega=P["rho_a"] * P["g"] * s.fall_speed,
                K_phys=evap / np.sqrt(q_r), K_noV=evap_noV / np.sqrt(q_r),
                fv_mean=evap / evap_noV)


def emanuel_K(P):
    """Emanuel's AFAC / (1 − S) with COEFF = 1, s⁻¹."""
    p_hPa = P["p"] / 100.0
    return 1.0 / (2e3 + 1e4 / (p_hPa * P["qs"]))


def fall_to_evaporate(D0, P, S):
    """Distance (m) a single drop falls while shrinking from D0 to 20 µm."""
    D = np.geomspace(20e-6, D0, 400)
    v = np.array([v_terminal(d / 2, P) for d in D])
    fv = np.array([ventilation(d / 2, vi, P) for d, vi in zip(D, v)])
    # D dD/dt = −4 f_v (1−S) / (ρ_l F)
    dDdt = 4 * fv * (1 - S) / (P["rho_l"] * (P["F_k"] + P["F_d"]) * D)
    return np.trapezoid(v / dDdt, D)


def main():
    E, T = derived(EARTH), derived(TITAN)
    for P in (E, T):
        print(f"\n== {P['name']}: p={P['p']/100:.0f} hPa T={P['T']} K rho_a={P['rho_a']:.2f} kg/m³")
        print(f"  e_s={P['es']/100:.1f} hPa  qs={P['qs']*1e3:.1f} g/kg  D_v={P['D']:.2e} m²/s  Sc={P['Sc']:.2f}")
        print(f"  F_k={P['F_k']:.2e}  F_d={P['F_d']:.2e} m s/kg   F_d/F_k={P['F_d']/P['F_k']:.2f}")
        ratio_em = (1e4 / (P['p'] / 100 * P['qs'])) / 2e3
        print(f"  Emanuel diffusion/thermal = {ratio_em:.2f}")
        print(f"  capillary length={P['l_cap']*1e3:.2f} mm, D_max = π l_cap = {np.pi*P['l_cap']*1e3:.1f} mm")
        for Dmm in (0.5, 1, 2, 4, 6, 9):
            r = Dmm / 2e3
            if 2 * r > np.pi * P["l_cap"] * 1.05:
                continue
            v = v_terminal(r, P)
            print(f"    D={Dmm:>4} mm  v={v:5.2f} m/s  ω={P['rho_a']*P['g']*v:6.1f} Pa/s  f_v={ventilation(r, v, P):.1f}")
        print(f"  large-drop limit 2(σΔρg)^¼ρ_a^-½ = "
              f"{2*(P['sigma']*(P['rho_l']-P['rho_a'])*P['g'])**0.25/np.sqrt(P['rho_a']):.2f} m/s")

    s = T["l_cap"] / E["l_cap"]
    print(f"\ncapillary-length ratio Titan/Earth s = {s:.2f}")
    flux = 10.0 / 3600.0  # 10 mm/h of water-equivalent mass flux, kg m⁻² s⁻¹
    print(f"\nBulk closure at rain mass flux {flux*3600:.0f} kg m⁻² h⁻¹ (in the shaft):")
    cases = [("Earth MP N0=8e6", E, 8e6),
             ("Titan N0=8e6", T, 8e6),
             (f"Titan N0=8e6/s⁴={8e6/s**4:.1e}", T, 8e6 / s ** 4)]
    for label, P, N0 in cases:
        b = bulk(P, N0, flux)
        print(f"  {label:<26} D_m={b['Dm']*1e3:4.2f} mm  q_r={b['q_r']*1e3:5.2f} g/kg  "
              f"w={b['w']:4.2f} m/s  ω={b['omega']:5.1f} Pa/s  <f_v>={b['fv_mean']:4.1f}  "
              f"K_phys={b['K_phys']:.2e}  K_Emanuel={emanuel_K(P):.2e}  ratio={b['K_phys']/emanuel_K(P):.2f}")

    print("\nFall distance to evaporate (S = 0.5 relative to the drop surface):")
    for P in (E, T):
        row = ", ".join(f"{Dmm} mm: {fall_to_evaporate(Dmm/1e3, P, 0.5)/1e3:.2f} km"
                        for Dmm in (0.5, 1, 2, 4))
        print(f"  {P['name']}: {row}")

    print("\nRaoult effect of dissolved N2 on Titan (x_CH4 in drop):")
    for x in (1.0, 0.8, 0.7):
        Tx = derived(dict(TITAN, x_cond=x))
        S_drop = 0.5 / x  # air RH 0.5 relative to pure CH4
        print(f"  x_CH4={x}: 1 − S_drop = {1-S_drop:.2f};  1 mm drop falls "
              f"{fall_to_evaporate(1e-3, Tx, S_drop)/1e3:.2f} km")


if __name__ == "__main__":
    main()
