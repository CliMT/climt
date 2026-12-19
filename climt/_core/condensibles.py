from typing import NamedTuple

import numpy as np
from sympl import get_constant, set_constant

from .atmospheric_properties import get_active_condensible, get_active_svp_formula
from .backend import jit_compile, prange

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

    def njit(x, **kwargs):
        return x

SPECIES_ID = {"h2o": 0, "ch4": 1, "co2": 2}

# Saturation vapour pressure formulas (``[condensible] saturation_vapor_pressure``).
WATER_EMPIRICAL = 0    # Magnus over liquid, Tetens over ice; Bolton's LCL (H2O only)
RANKINE_KIRCHHOFF = 1  # ideal vapour, constant heat capacities (any condensible)
SVP_FORMULAS = {"water_empirical": WATER_EMPIRICAL, "rankine_kirchhoff": RANKINE_KIRCHHOFF}

UNIVERSAL_GAS_CONSTANT = 8.314462618  # J/mol/K

# Register H2O condensible constants as sympl defaults.
# load_atmospheric_properties() overrides these when a profile is loaded.
_H2O_DEFAULTS = {
    "gas_constant_of_condensible_vapor":       (461.5,   "J/kg/K"),
    "heat_capacity_of_condensible_vapor":      (1870.0,  "J/kg/K"),
    "heat_capacity_of_condensible_liquid":     (2500.0,  "J/kg/K"),
    "latent_heat_of_condensible_vaporization": (2.501e6, "J/kg"),
    "latent_heat_reference_temperature_of_condensible": (273.15, "degK"),
    "latent_heat_of_condensible_fusion":       (333550.0, "J/kg"),
    "density_of_condensible_liquid":           (1000.0,  "kg/m^3"),
    "freezing_point_of_condensible":           (273.15,  "degK"),
    "homogeneous_freezing_temperature_of_condensible": (233.15, "degK"),
    # Water's triple point; used only by the Rankine-Kirchhoff formula.
    "saturation_reference_temperature_of_condensible": (273.16, "degK"),
    "saturation_reference_pressure_of_condensible": (611.657, "Pa"),
    "surface_tension_of_condensible_liquid":   (0.0735,  "N/m"),
}
# Earth's near-surface reference state, against which fall speeds calibrated on
# Earth are carried to other planets.
_REFERENCE_STATE_DEFAULTS = {
    "reference_surface_air_pressure":    (101325.0, "Pa"),
    "reference_surface_air_temperature": (288.15,   "degK"),
    "reference_surface_air_density":     (101325.0 / (287.0 * 288.15), "kg/m^3"),
}


def register_condensible_defaults():
    """Set water's condensible constants and Earth's reference state in sympl."""
    for name, (val, units) in {**_H2O_DEFAULTS, **_REFERENCE_STATE_DEFAULTS}.items():
        set_constant(name, val, units)


register_condensible_defaults()

# Offset of a derived default from the freezing point: water's homogeneous
# freezing (233.15 K) lies 40 K below its melting point. An assumption for
# condensibles whose profile states no value.
_HOMOGENEOUS_FREEZING_DEPTH = 40.0


def derive_condensible_constants(raw, constants, species):
    """Fill the condensible constants a profile leaves out, and check the rest.

    ``raw`` is the parsed TOML, ``constants`` its ``{name: (value, units)}``
    entries; returns the derived entries to set alongside them. The profile
    states measured quantities; this computes what follows from them, as
    CliMA's Thermodynamics.jl does from ClimaParams:

    * gas constant R_v = R*/M from ``molar_mass_of_condensible``;
    * the temperature the latent heat is stated at defaults to the freezing
      point (the meaning ``latent_heat_of_condensible_vaporization`` had before);
    * homogeneous freezing defaults to 40 K below the freezing point (water's gap);
    * the saturation formula: ``water_empirical`` for H2O unless stated,
      ``rankine_kirchhoff`` otherwise, which needs a reference point
      (T, p) on the saturation curve.
    """
    derived = {}

    def value(name, units):
        if name not in constants:
            return None
        v, u = constants[name]
        if u != units:
            raise ValueError(f"State {name} in {units!r}, not {u!r}")
        return v

    M = value("molar_mass_of_condensible", "g/mol")
    Rv = value("gas_constant_of_condensible_vapor", "J/kg/K")
    if M is not None:
        Rv_from_M = UNIVERSAL_GAS_CONSTANT / (M * 1e-3)
        if Rv is None:
            derived["gas_constant_of_condensible_vapor"] = (Rv_from_M, "J/kg/K")
        elif abs(Rv - Rv_from_M) > 1e-3 * Rv_from_M:
            raise ValueError(
                f"gas_constant_of_condensible_vapor = {Rv} J/kg/K disagrees with "
                f"molar mass {M} g/mol, which gives R*/M = {Rv_from_M:.2f} J/kg/K. "
                "State one of them.")

    freeze = value("freezing_point_of_condensible", "degK")
    if freeze is not None:
        if "latent_heat_reference_temperature_of_condensible" not in constants:
            derived["latent_heat_reference_temperature_of_condensible"] = (freeze, "degK")
        if "homogeneous_freezing_temperature_of_condensible" not in constants:
            derived["homogeneous_freezing_temperature_of_condensible"] = (
                freeze - _HOMOGENEOUS_FREEZING_DEPTH, "degK")

    formula = raw.get("condensible", {}).get(
        "saturation_vapor_pressure",
        "water_empirical" if species == "h2o" else "rankine_kirchhoff")
    if formula not in SVP_FORMULAS:
        raise ValueError(
            f"saturation_vapor_pressure = {formula!r}; choose one of {sorted(SVP_FORMULAS)}")
    if formula == "water_empirical" and species != "h2o":
        raise ValueError("saturation_vapor_pressure = 'water_empirical' is a fit to water only")
    if formula == "rankine_kirchhoff":
        missing = [n for n in ("saturation_reference_temperature_of_condensible",
                               "saturation_reference_pressure_of_condensible")
                   if n not in constants]
        if missing:
            raise ValueError(
                "saturation_vapor_pressure = 'rankine_kirchhoff' needs a point on the "
                f"saturation curve; the profile lacks {missing}")

    # Planetary reference state -> near-surface air density.
    ps = value("reference_surface_air_pressure", "Pa")
    Ts = value("reference_surface_air_temperature", "degK")
    if (ps is None) != (Ts is None):
        raise ValueError("State both reference_surface_air_pressure and "
                         "reference_surface_air_temperature, or neither")
    if ps is not None:
        Rd = value("gas_constant_of_dry_air", "J/kg/K")
        if Rd is None:
            Rd = get_constant("gas_constant_of_dry_air", "J/kg/K")
        derived["reference_surface_air_density"] = (ps / (Rd * Ts), "kg/m^3")
    return derived, SVP_FORMULAS[formula]


class CondensibleParams(NamedTuple):
    species_id: int
    RV: float        # gas constant of condensible vapor (J/kg/K)
    CPV: float       # heat capacity of condensible vapor (J/kg/K)
    CL: float        # heat capacity of the condensed phase (J/kg/K)
    LV0: float       # latent heat of condensation at T_lv_ref (J/kg)
    ROWL: float      # density of the condensed phase (kg/m^3)
    T_freeze: float  # condensate (cloud and precipitation) freezes below this (K)
    T_lv_ref: float  # temperature LV0 is stated at (K)
    T_homogeneous_freeze: float  # no liquid condensate survives below this (K)
    LF: float        # latent heat of fusion (J/kg)
    svp_formula: int  # WATER_EMPIRICAL or RANKINE_KIRCHHOFF
    T_sat_ref: float  # a point on the saturation curve: temperature (K) ...
    p_sat_ref: float  # ... and pressure (hPa)


def get_condensible_params() -> CondensibleParams:
    """Read active condensible constants from sympl and return a CondensibleParams.

    Call once per component __init__. Requires either H2O defaults (registered
    at module import) or a profile loaded via load_atmospheric_properties().
    """
    species = get_active_condensible()
    return CondensibleParams(
        species_id=SPECIES_ID.get(species, -1),
        RV=get_constant("gas_constant_of_condensible_vapor", "J/kg/K"),
        CPV=get_constant("heat_capacity_of_condensible_vapor", "J/kg/K"),
        CL=get_constant("heat_capacity_of_condensible_liquid", "J/kg/K"),
        LV0=get_constant("latent_heat_of_condensible_vaporization", "J/kg"),
        ROWL=get_constant("density_of_condensible_liquid", "kg/m^3"),
        T_freeze=get_constant("freezing_point_of_condensible", "degK"),
        T_lv_ref=get_constant("latent_heat_reference_temperature_of_condensible", "degK"),
        T_homogeneous_freeze=get_constant(
            "homogeneous_freezing_temperature_of_condensible", "degK"),
        LF=get_constant("latent_heat_of_condensible_fusion", "J/kg"),
        svp_formula=get_active_svp_formula(),
        T_sat_ref=get_constant("saturation_reference_temperature_of_condensible", "degK"),
        p_sat_ref=get_constant("saturation_reference_pressure_of_condensible", "Pa") / 100.0,
    )


@njit
def _water_sat_vap_pressure(T):
    """Water's saturation vapour pressure in hPa: Magnus over liquid, Tetens over ice."""
    TC = T - 273.15
    if TC >= 0.0:
        return 6.112 * np.exp(17.67 * TC / (243.5 + TC))
    # Tetens ice coefficients (23.33086, 6111.72784, 0.15215) produce hPa natively.
    return np.exp(23.33086 - 6111.72784 / T + 0.15215 * np.log(T))


@njit
def _sat_vap_pressure(T, cond):
    """Saturation vapour pressure (hPa) of the active condensible at T (K).

    Rankine-Kirchhoff (Romps 2021): ideal vapour, constant heat capacities, so
    L(T) = L(T_lv_ref) + (c_pv - c_l)(T - T_lv_ref) and Clausius-Clapeyron
    integrates exactly through the reference point (T_r, p_r):

        e_s = p_r (T/T_r)^((c_pv - c_l)/R_v)
              * exp[(L(T_r) - (c_pv - c_l) T_r)/R_v * (1/T_r - 1/T)]
    """
    if cond.svp_formula == 0:
        return _water_sat_vap_pressure(T)
    dcp = cond.CPV - cond.CL
    L_r = cond.LV0 + dcp * (cond.T_sat_ref - cond.T_lv_ref)
    return cond.p_sat_ref * (T / cond.T_sat_ref) ** (dcp / cond.RV) * np.exp(
        (L_r - dcp * cond.T_sat_ref) / cond.RV * (1.0 / cond.T_sat_ref - 1.0 / T))


# Emanuel's convect43c skips convection when the parcel origin is colder than
# 250 K, a check "whether parcel level temperature and specific humidity are
# reasonable": water vapour that cold is too scarce for convection to matter.
# Stated as the saturation vapour pressure water has at 250 K (~0.759 hPa), the
# same rule applies to any condensible: ~61.5 K for CH4, ~133 K for CO2. The
# pure-Python body is called so that importing this module compiles nothing.
MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA = float(
    getattr(_water_sat_vap_pressure, "py_func", _water_sat_vap_pressure)(250.0)
)


@njit
def _parcel_too_cold(T, cond):
    """True if a parcel origin at T (K) holds too little vapour to convect.

    Compares vapour pressures, not temperatures: with water a parcel at exactly
    250 K gives the cut-off itself and convects, as in Emanuel's original test.
    """
    return bool(_sat_vap_pressure(T, cond) < MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA)

@njit
def _lv(T, cond):
    """Latent heat of vaporization/sublimation (J/kg) as a function of temperature."""
    return cond.LV0 - (cond.CL - cond.CPV) * (T - cond.T_lv_ref)


@njit
def _lcl_pressure(P_nk, RH, T_nk, cond):
    """Lifting Condensation Level pressure (hPa).

    Water's empirical fits: Bolton/Bohren formula.
    Otherwise Clausius-Clapeyron approximation PLCL = P * RH^(Rv*T/L(T)).
    """
    if cond.svp_formula == 0:  # H2O empirical
        CHI = T_nk / (1669.0 - 122.0 * RH - T_nk)
        return P_nk * (RH ** CHI)
    else:  # Clausius-Clapeyron
        chi = cond.RV * T_nk / _lv(T_nk, cond)
        return P_nk * (RH ** chi)


@jit_compile(backend=np, parallel=True)
def compute_qs(T, P, cond, RD):
    """Saturation specific humidity (kg/kg) for a 2-D (nlev, ncol) array.

    Args:
        T:   air temperature (K), shape (nlev, ncol)
        P:   air pressure in **hPa** (not Pa), shape (nlev, ncol)
        cond: CondensibleParams for the active condensible
        RD:  specific gas constant of dry air (J/kg/K)

    Returns:
        qs array with same shape as T.

    Where e_s >= p a saturated parcel would be pure vapour, so e_s is capped at p
    and q_s = 1 (continuous at e_s = p); uncapped, the denominator goes negative.
    This happens in Titan's stratosphere (warmer than methane's 90.7 K triple
    point below its 117 hPa vapour pressure) and near a warm Earth stratopause.
    """
    nlev, ncol = T.shape
    qs = np.zeros_like(T)
    EPS = RD / cond.RV
    for i in prange(ncol):
        for k in range(nlev):
            es = min(_sat_vap_pressure(T[k, i], cond), P[k, i])
            qs[k, i] = EPS * es / (P[k, i] - (1.0 - EPS) * es)
    return qs


@njit
def _rk_es_and_dlnes_dT(T, T_r, p_r, a, b):
    """Rankine-Kirchhoff saturation vapour pressure (in p_r's units) and
    d ln e_s / dT, from plain numbers, for kernels that cannot take a
    CondensibleParams (numba's parallel loops flatten nested tuples):

        e_s = p_r (T/T_r)^a exp[b (1/T_r - 1/T)],   a = (c_pv - c_l)/R_v,
        b = (L(T_r) - (c_pv - c_l) T_r)/R_v,   d ln e_s/dT = a/T + b/T² = L(T)/(R_v T²).
    """
    return p_r * (T / T_r) ** a * np.exp(b * (1.0 / T_r - 1.0 / T)), a / T + b / (T * T)


def rankine_kirchhoff_coefficients(cond):
    """(T_r in K, p_r in Pa, a, b) of the condensible's saturation curve; see
    _rk_es_and_dlnes_dT."""
    dcp = cond.CPV - cond.CL
    L_r = cond.LV0 + dcp * (cond.T_sat_ref - cond.T_lv_ref)
    return (float(cond.T_sat_ref), 100.0 * float(cond.p_sat_ref),
            float(dcp / cond.RV), float((L_r - dcp * cond.T_sat_ref) / cond.RV))


class CondensibleConstants(NamedTuple):
    """Constants a component without its own condensible physics needs.

    For water (``water_empirical``) these are the generic sympl constants the
    components have always read, so Earth results do not change; for any other
    condensible they come from its profile. ``Lv`` is a constant latent heat,
    for components whose energy bookkeeping assumes one: for a non-water
    condensible, L at its saturation reference temperature. ``T_min`` and
    ``T_max`` bound the liquid-to-ice ramp of mixed-phase condensate.
    ``sat_T_ref``, ``sat_p_ref`` (Pa), ``sat_a`` and ``sat_b`` are the
    Rankine-Kirchhoff curve for _rk_es_and_dlnes_dT; components use it only
    when ``is_water`` is False.
    """
    is_water: bool
    Lv: float
    Lf: float
    Rv: float
    rho_l: float
    T_min: float
    T_max: float
    sat_T_ref: float
    sat_p_ref: float
    sat_a: float
    sat_b: float
    cond: CondensibleParams


def get_condensible_constants() -> CondensibleConstants:
    cond = get_condensible_params()
    T_max = cond.T_freeze - (cond.T_freeze - cond.T_homogeneous_freeze) / 8.0
    curve = rankine_kirchhoff_coefficients(cond)
    if cond.svp_formula == WATER_EMPIRICAL:
        return CondensibleConstants(
            True,
            float(get_constant("latent_heat_of_condensation", "J/kg")),
            float(get_constant("latent_heat_of_fusion", "J/kg")),
            float(get_constant("gas_constant_of_vapor_phase", "J/kg/K")),
            float(get_constant("density_of_liquid_water", "kg/m^3")),
            float(cond.T_homogeneous_freeze),
            float(T_max),
            *curve,
            cond,
        )
    return CondensibleConstants(
        False,
        float(getattr(_lv, "py_func", _lv)(cond.T_sat_ref, cond)),
        float(cond.LF),
        float(cond.RV),
        float(cond.ROWL),
        float(cond.T_homogeneous_freeze),
        float(T_max),
        *curve,
        cond,
    )
