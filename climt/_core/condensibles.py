from typing import NamedTuple

import numpy as np
from sympl import get_constant
from sympl import get_condensible_map

from .atmospheric_properties import get_active_condensible, get_active_svp_formula
from .backend import jit_compile, prange
from .constants import CLIMT_CONSTANTS

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

    def njit(x, **kwargs):
        return x

# Species are named as sympl names them (``set_condensible_name``): its
# ``*_phase`` aliases resolve to ``<constant>_of_<species>`` entries.
SPECIES_ID = {"water": 0, "methane": 1, "carbon_dioxide": 2}

# Saturation vapour pressure formulas (``[condensible] saturation_vapor_pressure``).
WATER_EMPIRICAL = 0    # Magnus over liquid, Tetens over ice; Bolton's LCL (H2O only)
RANKINE_KIRCHHOFF = 1  # ideal vapour, constant heat capacities (any condensible)
SVP_FORMULAS = {"water_empirical": WATER_EMPIRICAL, "rankine_kirchhoff": RANKINE_KIRCHHOFF}

UNIVERSAL_GAS_CONSTANT = 8.314462618  # J/mol/K

# Condensible constants sympl has no alias for. Each is stored once per species,
# under the species' name, like sympl's own (density_of_liquid_water, ...);
# condensible_constant() reads the active species' entry.
_SPECIES_CONSTANTS = {
    "molar_mass": ("molar_mass_of_{gas}", "g/mol"),
    "diffusion_volume": ("diffusion_volume_of_{gas}", "cm^3/mol"),
    "latent_heat_reference_temperature": ("latent_heat_reference_temperature_of_{}", "degK"),
    "homogeneous_freezing_temperature": ("homogeneous_freezing_temperature_of_{}", "degK"),
    "saturation_reference_temperature": ("saturation_reference_temperature_of_{}", "degK"),
    "saturation_reference_pressure": ("saturation_reference_pressure_of_{}", "Pa"),
    "surface_tension_of_liquid": ("surface_tension_of_liquid_{}", "N/m"),
    "triple_point_pressure": ("triple_point_pressure_of_{}", "Pa"),
    "latent_heat_of_sublimation": ("latent_heat_of_sublimation_of_{}", "J/kg"),
}
# The gas's name where it differs from the species' (climt's molar masses
# predate this table: molar_mass_of_water_vapor).
_GAS_NAMES = {"water": "water_vapor"}

# Names the profiles used before the condensible went through sympl, and the
# names that replace them (for species s; water's shown).
LEGACY_SPECIES = {"h2o": "water", "ch4": "methane", "co2": "carbon_dioxide"}
LEGACY_CONSTANTS = {
    "gas_constant_of_condensible_vapor": "gas_constant_of_{}_vapor",
    "heat_capacity_of_condensible_vapor": "heat_capacity_of_{}_vapor_at_constant_pressure",
    "heat_capacity_of_condensible_liquid": "heat_capacity_of_liquid_{}",
    "latent_heat_of_condensible_vaporization": "latent_heat_of_vaporization_of_{}",
    "latent_heat_of_condensible_fusion": "latent_heat_of_fusion_of_{}",
    "density_of_condensible_liquid": "density_of_liquid_{}",
    "freezing_point_of_condensible": "freezing_temperature_of_liquid_{}",
    "molar_mass_of_condensible": "molar_mass_of_{}",
    "latent_heat_reference_temperature_of_condensible": "latent_heat_reference_temperature_of_{}",
    "homogeneous_freezing_temperature_of_condensible": "homogeneous_freezing_temperature_of_{}",
    "saturation_reference_temperature_of_condensible": "saturation_reference_temperature_of_{}",
    "saturation_reference_pressure_of_condensible": "saturation_reference_pressure_of_{}",
    "surface_tension_of_condensible_liquid": "surface_tension_of_liquid_{}",
    "reference_surface_air_pressure": "reference_air_pressure",
    "reference_surface_air_temperature": "reference_air_temperature",
}


def condensible_constant_name(kind, species=None):
    """The registry name of a condensible constant sympl has no alias for, for
    ``species`` (default: the active condensible)."""
    species = species or get_active_condensible()
    template, _ = _SPECIES_CONSTANTS[kind]
    return template.format(species, gas=_GAS_NAMES.get(species, species))


def condensible_constant(kind, species=None):
    """The value, in the units of ``_SPECIES_CONSTANTS``, of such a constant."""
    return get_constant(condensible_constant_name(kind, species), _SPECIES_CONSTANTS[kind][1])


def _registered(name, units):
    try:
        get_constant(name, units)
        return True
    except (KeyError, ValueError):
        return False


def check_legacy_names(raw, path):
    """Refuse a profile written with the names climt used before its condensible
    went through sympl, naming the replacement."""
    species = raw.get("condensible", {}).get("species")
    if species in LEGACY_SPECIES:
        raise ValueError(
            f"{path}: [condensible] species = {species!r} is now named as sympl names it: "
            f"species = {LEGACY_SPECIES[species]!r}")
    new_species = LEGACY_SPECIES.get(species, species) or "water"
    for section in raw.values():
        if not isinstance(section, dict):
            continue
        for key in section:
            if key in LEGACY_CONSTANTS:
                new = LEGACY_CONSTANTS[key].format(_GAS_NAMES.get(new_species, new_species)
                                                   if key == "molar_mass_of_condensible"
                                                   else new_species)
                raise ValueError(
                    f"{path}: {key} is no longer a constant; state it as {new} "
                    "(one value per constant, under the species' own name)")


# Offset of a derived default from the freezing point: water's homogeneous
# freezing (233.15 K) lies 40 K below its melting point. An assumption for
# condensibles whose profile states no value.
_HOMOGENEOUS_FREEZING_DEPTH = 40.0


# What a profile must state about a condensible other than water, since nothing derives it:
# always, and for the phase that it condenses to at the ground.
_MEASURED = ("heat_capacity_of_vapor_phase", "freezing_temperature_of_liquid_phase",
             "latent_heat_of_fusion", "surface_tension_of_liquid")
_MEASURED_LIQUID = ("heat_capacity_of_liquid_phase", "density_of_liquid_phase",
                    "latent_heat_of_vaporization")
_MEASURED_SOLID = ("heat_capacity_of_solid_phase_as_ice", "density_of_solid_phase_as_ice",
                   "latent_heat_of_sublimation")


def derive_condensible_constants(raw, constants, species):
    """Fill the condensible constants a profile leaves out, and check the rest.

    ``raw`` is the parsed TOML, ``constants`` its ``{name: (value, units)}``
    entries; returns the derived entries to set alongside them and the
    saturation formula's id. A constant that sympl or ``CLIMT_CONSTANTS`` holds
    (water's, and a gas's molar mass) is checked, never re-derived. Another
    species' entries in the registry do not count: a planet loaded before may
    have left them there. The
    profile states measured quantities; this computes what follows from them,
    as CliMA's Thermodynamics.jl does from ClimaParams:

    * gas constant R_v = R*/M from the molar mass;
    * the temperature the latent heat is stated at defaults to the freezing point;
    * homogeneous freezing defaults to 40 K below the freezing point (water's gap);
    * the saturation formula: ``water_empirical`` for water unless stated,
      ``rankine_kirchhoff`` otherwise, which needs a point (T, p) on the
      saturation curve;
    * the triple-point pressure must be known: it says whether the condensate
      is liquid or solid at the planet's surface pressure;
    * a condensible other than water must come with the measured constants of
      its vapour and of the phase it condenses to (``_MEASURED``...).
    """
    derived = {}
    aliases = get_condensible_map(species)

    def name_of(kind):
        if kind in _SPECIES_CONSTANTS:
            return condensible_constant_name(kind, species)
        return aliases[kind]

    def value(name, units):
        if name in constants:
            v, u = constants[name]
            if u != units:
                raise ValueError(f"State {name} in {units!r}, not {u!r}")
            return v
        if name in derived:
            return derived[name][0]
        if (species == "water" or name in CLIMT_CONSTANTS) and _registered(name, units):
            return float(get_constant(name, units))
        return None

    def stated_or_registered(name, units):
        return value(name, units) is not None

    M = value(name_of("molar_mass"), "g/mol")
    rv_name = name_of("gas_constant_of_vapor_phase")
    Rv = value(rv_name, "J/kg/K")
    if M is not None:
        Rv_from_M = UNIVERSAL_GAS_CONSTANT / (M * 1e-3)
        if Rv is None:
            derived[rv_name] = (Rv_from_M, "J/kg/K")
        elif abs(Rv - Rv_from_M) > 1e-3 * Rv_from_M:
            raise ValueError(
                f"{rv_name} = {Rv} J/kg/K disagrees with molar mass {M} g/mol, which "
                f"gives R*/M = {Rv_from_M:.2f} J/kg/K. State one of them.")

    freeze = value(name_of("freezing_temperature_of_liquid_phase"), "degK")
    if freeze is not None:
        for kind, default in (("latent_heat_reference_temperature", freeze),
                              ("homogeneous_freezing_temperature",
                               freeze - _HOMOGENEOUS_FREEZING_DEPTH)):
            if not stated_or_registered(name_of(kind), "degK"):
                derived[name_of(kind)] = (default, "degK")

    formula = raw.get("condensible", {}).get(
        "saturation_vapor_pressure",
        "water_empirical" if species == "water" else "rankine_kirchhoff")
    if formula not in SVP_FORMULAS:
        raise ValueError(
            f"saturation_vapor_pressure = {formula!r}; choose one of {sorted(SVP_FORMULAS)}")
    if formula == "water_empirical" and species != "water":
        raise ValueError("saturation_vapor_pressure = 'water_empirical' is a fit to water only")
    if formula == "rankine_kirchhoff":
        missing = [name_of(k) for k, u in (("saturation_reference_temperature", "degK"),
                                           ("saturation_reference_pressure", "Pa"))
                   if not stated_or_registered(name_of(k), u)]
        if missing:
            raise ValueError(
                "saturation_vapor_pressure = 'rankine_kirchhoff' needs a point on the "
                f"saturation curve; the profile lacks {missing}")
    if not stated_or_registered(name_of("triple_point_pressure"), "Pa"):
        raise ValueError(
            f"State {name_of('triple_point_pressure')}: it says whether {species} "
            "condenses as a liquid or as ice at the planet's surface pressure")
    surface_pressure = value("reference_air_pressure", "Pa")
    if species != "water" and surface_pressure is not None:  # without it the profile is refused anyway
        liquid = value(name_of("triple_point_pressure"), "Pa") < surface_pressure
        missing = [name_of(kind) for kind in _MEASURED + (_MEASURED_LIQUID if liquid else _MEASURED_SOLID)
                   if name_of(kind) not in constants]
        if missing:
            raise ValueError(
                f"State the measured constants of {species}, which condenses as a "
                f"{'liquid' if liquid else 'solid'} at {surface_pressure:g} Pa. "
                f"Missing: {', '.join(missing)}")
    return derived, SVP_FORMULAS[formula]


def condensible_has_liquid():
    """True if the active condensible has a liquid phase at the planet's
    reference surface pressure: above its triple-point pressure. Below it (CO2
    on Mars: 610 Pa against 5.18e5 Pa) the condensate is the solid, which forms
    by deposition and is lost by sublimation."""
    return bool(condensible_constant("triple_point_pressure")
                < get_constant("reference_air_pressure", "Pa"))


def require_liquid_condensible(component_name):
    """Refuse to build a component whose physics melts ice to liquid when the
    active condensible has no liquid phase at the planet's surface pressure."""
    if not condensible_has_liquid():
        species = get_active_condensible()
        raise ValueError(
            f"{component_name} melts its ice to liquid, but {species} has no liquid "
            f"phase here: its triple point ({condensible_constant('triple_point_pressure'):g} Pa) "
            f"lies above the reference surface pressure "
            f"({get_constant('reference_air_pressure', 'Pa'):g} Pa), so its ice forms by "
            "deposition and is lost by sublimation. No climt component models that yet.")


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
    """The active condensible's constants, read from sympl through its
    ``*_phase`` aliases. Where the condensible has no liquid phase at the
    surface (condensible_has_liquid), the condensed phase is the solid: its
    heat capacity and density, and the latent heat of sublimation.

    Call once per component __init__.
    """
    species = get_active_condensible()
    if condensible_has_liquid():
        CL = get_constant("heat_capacity_of_liquid_phase", "J/kg/K")
        LV0 = get_constant("latent_heat_of_vaporization", "J/kg")
        ROWL = get_constant("density_of_liquid_phase", "kg/m^3")
    else:
        CL = get_constant("heat_capacity_of_solid_phase_as_ice", "J/kg/K")
        LV0 = condensible_constant("latent_heat_of_sublimation")
        ROWL = get_constant("density_of_solid_phase_as_ice", "kg/m^3")
    return CondensibleParams(
        species_id=SPECIES_ID.get(species, -1),
        RV=get_constant("gas_constant_of_vapor_phase", "J/kg/K"),
        CPV=get_constant("heat_capacity_of_vapor_phase", "J/kg/K"),
        CL=CL,
        LV0=LV0,
        ROWL=ROWL,
        T_freeze=get_constant("freezing_temperature_of_liquid_phase", "degK"),
        T_lv_ref=condensible_constant("latent_heat_reference_temperature"),
        T_homogeneous_freeze=condensible_constant("homogeneous_freezing_temperature"),
        LF=get_constant("latent_heat_of_fusion", "J/kg"),
        svp_formula=get_active_svp_formula(),
        T_sat_ref=condensible_constant("saturation_reference_temperature"),
        p_sat_ref=condensible_constant("saturation_reference_pressure") / 100.0,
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

    All come from sympl's entries for the active condensible. ``Lv`` is a constant latent heat,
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
    is_water = cond.svp_formula == WATER_EMPIRICAL
    return CondensibleConstants(
        is_water,
        # Water's components assume a constant latent heat; another condensible's
        # is L at its saturation reference temperature.
        float(cond.LV0) if is_water else float(getattr(_lv, "py_func", _lv)(cond.T_sat_ref, cond)),
        float(cond.LF),
        float(cond.RV),
        float(cond.ROWL),
        float(cond.T_homogeneous_freeze),
        float(T_max),
        *curve,
        cond,
    )
