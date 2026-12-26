# -*- coding: utf-8 -*-
import copy
from typing import NamedTuple

import numpy as np
from sympl import (
    ImplicitTendencyComponent,
    get_constant,
)

from ..._core import ensure_contiguous_state
from ..._core.backend import _renamed, prange
from ..._core.parameters import PARALLEL_MIN_COLUMNS, per_column
from ..._core.atmospheric_properties import get_active_condensible
from ..._core.condensibles import condensible_constant, get_condensible_params, _lcl_pressure, _parcel_too_cold, _sat_vap_pressure, compute_qs
from ..._core.jax_support import is_jax_array, require_x64
from ..._core.tracers import check_no_later_tracers, registered_tracer_properties

try:
    from numba import njit

    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

    def njit(x, **kwargs):
        return x


# Earth values Emanuel's OMTRAIN = 50 Pa/s and OMTSNOW = 5.5 Pa/s belong to:
# gravity, near-surface air density, and water's density and surface tension.
# Earth, where Emanuel's fall speeds were calibrated: sympl's and climt's
# defaults (g, reference_air_pressure / (R_d reference_air_temperature),
# density_of_liquid_water, surface_tension_of_liquid_water).
_EARTH_FALL_SPEED_REFERENCE = dict(
    g=9.80665,
    rho_air=1.0132e5 / (287.0 * 288.15),
    rho_liquid=1000.0,
    sigma=0.0735,
)


def emanuel_fall_speeds(omtrain=50.0, omtsnow=5.5):
    """Emanuel's rain and snow fall speeds (Pa/s), carried to the loaded planet.

    In pressure units a particle falling at w falls at ω = ρ_a g w. Raindrops
    grow until they break up, at D_max ≈ π √(σ / (Δρ g)) (Rayleigh-Taylor;
    Loftus & Wordsworth 2021), where drag balances weight at
    w ≈ 2 (σ Δρ g)^(1/4) ρ_a^(-1/2). So

        ω_rain ∝ g^(5/4) ρ_a^(1/2) (σ Δρ)^(1/4).

    Snow is taken as particles of Earth's size and density in the same
    inertial drag regime, w ∝ (g/ρ_a)^(1/2), so ω_snow ∝ g^(3/2) ρ_a^(1/2);
    this is a conjecture, since ice habits on other planets are unknown.
    Δρ = ρ_liquid − ρ_air. On Earth both factors are exactly 1.
    """
    ref = _EARTH_FALL_SPEED_REFERENCE
    g = get_constant("gravitational_acceleration", "m/s^2")
    rho_a = get_constant("reference_air_pressure", "Pa") / (
        get_constant("gas_constant_of_dry_air", "J/kg/K")
        * get_constant("reference_air_temperature", "degK"))
    rho_l = get_condensible_params().ROWL
    sigma = condensible_constant("surface_tension_of_liquid")
    g_ratio = g / ref["g"]
    rho_ratio = rho_a / ref["rho_air"]
    capillary_ratio = (sigma * (rho_l - rho_a)) / (
        ref["sigma"] * (ref["rho_liquid"] - ref["rho_air"]))
    rain = omtrain * g_ratio ** 1.25 * rho_ratio ** 0.5 * capillary_ratio ** 0.25
    snow = omtsnow * g_ratio ** 1.5 * rho_ratio ** 0.5
    return float(rain), float(snow)


#: Emanuel's heat capacity of condensate for water (convect43c's CL), J/kg/K.
EMANUEL_WATER_CONDENSATE_HEAT_CAPACITY = 2500.0


def emanuel_condensible_params(condensate_heat_capacity=None):
    """The active condensible's CondensibleParams with Emanuel's condensate heat
    capacity: ``condensate_heat_capacity`` if given, else 2500 J/kg/K for water
    (Emanuel's) and the condensed phase's own for any other condensible."""
    cond = get_condensible_params()
    if condensate_heat_capacity is None:
        if get_active_condensible() != "water":
            return cond
        condensate_heat_capacity = EMANUEL_WATER_CONDENSATE_HEAT_CAPACITY
    return cond._replace(CL=float(condensate_heat_capacity))


def emanuel_tracer_properties(own_tendencies, detrain_condensate):
    """``(input_properties, tendency_properties)`` of the registered tracers the
    scheme transports: all but those in ``own_tendencies`` (specific humidity)."""
    inputs = registered_tracer_properties(own_tendencies, dims=("*", "mid_levels"))
    if detrain_condensate:
        # The detrained source is added to their transport, in its own units.
        for name in CLOUD_CONDENSATE:
            if name in inputs:
                inputs[name]["units"] = "kg/kg"
    return inputs, {name: {"units": properties["units"] + " s^-1"} for name, properties in inputs.items()}


#: Where ``detrain_condensate=True`` puts the condensate that does not precipitate.
CLOUD_CONDENSATE = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")


#: The values of ``mass_flux_closure``.
MASS_FLUX_CLOSURES = ("explicit", "implicit")


class EmanuelParams(NamedTuple):
    IPBL: int
    MINORIG: int
    ELCRIT: float
    TLCRIT: float
    ENTP: float
    SIGD: float
    SIGS: float
    OMTRAIN: float
    OMTSNOW: float
    COEFFR: float
    COEFFS: float
    CU: float
    BETA: float
    DTMAX: float
    ALPHA: float
    DAMP: float
    CPD: float
    RD: float
    G: float
    DELT0: float


#: EmanuelParams fields that are physical constants, read from the registry.
_PHYSICAL_CONSTANTS = {
    "CPD": "heat_capacity_of_dry_air_at_constant_pressure",
    "RD": "gas_constant_of_dry_air",
    "G": "gravitational_acceleration",
}

#: EmanuelParams fields traced by the JAX kernel (all float fields, excluding integer indices).
_JAX_PARAMETER_FIELDS = tuple(
    name for name, annotation in EmanuelParams.__annotations__.items()
    if annotation is float
)


class EmanuelConvectionPython(ImplicitTendencyComponent):
    """Pure-Python / Numba / JAX implementation of Emanuel (1991) 4.3c convection.

    When ``detrain_condensate=True``, retained (non-precipitating) condensate in
    detraining mixtures is routed into ``cloud_liquid_water_mixing_ratio`` and
    ``cloud_ice_mixing_ratio`` tendencies (split by SimCloud's linear liquid
    ramp between 233.15 K and 268.15 K) rather than being implicitly evaporated
    into ``specific_humidity``, with the corresponding latent heating and
    frozen-moist-enthalpy conservation correction.

    Every tracer registered with ``sympl.register_tracer`` before the component
    is built, any number of them, is carried by the scheme's updraughts,
    downdraughts and compensating subsidence, as the winds are. The transport
    conserves the column's mass of each tracer; rain does not wash tracers out.
    Cloud water and ice are transported when they are registered, and with
    ``detrain_condensate=True`` the detrained source is added to that.

    The diagnostic ``atmosphere_convective_available_potential_energy`` is the
    positive area of the parcel the scheme lifts, from cloud base up. The parcel
    keeps its condensate, so this is usually less than pseudoadiabatic CAPE. It is zero
    where the scheme returns before it has lifted the parcel.

    The condensible's properties, the dry-air heat capacity and gas constant
    (``CPD``, ``RD``) and gravity (``G``) are read from the loaded planet
    profile when the component is built; a profile loaded afterwards does not
    change them. They are physical constants, so no keyword sets them: change
    them with ``sympl.set_constant`` or a profile.
    """

    has_jax_kernel = True
    per_column_parameters = tuple(
        name for name in EmanuelParams._fields
        if name not in ("IPBL", "MINORIG", "DELT0", "RD"))

    input_properties = {
        "air_temperature": {"dims": ["*", "mid_levels"], "units": "degK"},
        "specific_humidity": {"dims": ["*", "mid_levels"], "units": "kg/kg"},
        "eastward_wind": {"dims": ["*", "mid_levels"], "units": "m s^-1"},
        "northward_wind": {"dims": ["*", "mid_levels"], "units": "m s^-1"},
        "air_pressure": {"dims": ["*", "mid_levels"], "units": "mbar"},
        "air_pressure_on_interface_levels": {
            "dims": ["*", "interface_levels"],
            "units": "mbar",
        },
        "cloud_base_mass_flux": {"dims": ["*"], "units": "kg m^-2 s^-1"},
    }

    diagnostic_properties = {
        "convective_state": {
            "dims": ["*"],
            "units": "dimensionless",
            "dtype": np.int32,
        },
        "convective_precipitation_rate": {"dims": ["*"], "units": "mm day^-1"},
        "convective_downdraft_velocity_scale": {"dims": ["*"], "units": "m s^-1"},
        "convective_downdraft_temperature_scale": {"dims": ["*"], "units": "degK"},
        "convective_downdraft_specific_humidity_scale": {
            "dims": ["*"],
            "units": "kg/kg",
        },
        "cloud_base_mass_flux": {"dims": ["*"], "units": "kg m^-2 s^-1"},
        "atmosphere_convective_available_potential_energy": {
            "dims": ["*"],
            "units": "J kg^-1",
        },
        "air_temperature_tendency_from_convection": {
            "dims": ["*", "mid_levels"],
            "units": "degK day^-1",
        },
    }

    tendency_properties = {
        "air_temperature": {"units": "degK s^-1"},
        "specific_humidity": {"units": "kg/kg s^-1"},
        "eastward_wind": {"units": "m s^-2"},
        "northward_wind": {"units": "m s^-2"},
    }

    def __init__(self, detrain_condensate=False, condensate_heat_capacity=None,
                 minimum_convecting_layer=1, mass_flux_closure="explicit", **kwargs):
        """
        Args:
            minimum_convecting_layer (int): the lowest layer (counted from 1 at
                the bottom) from which a convecting parcel may originate, as in
                ``EmanuelConvection``.
            condensate_heat_capacity (float or None): the heat capacity (J/kg/K)
                Emanuel's energetics give the condensate. None: Emanuel's 2500
                for water (between liquid water's 4186 and ice's 2108, for
                condensate that is part ice), and the condensed phase's own heat
                capacity for any other condensible.
            mass_flux_closure (str): how the cloud-base mass flux is stepped.
                ``"explicit"``: Emanuel's update. Its damping grows with the
                timestep but its forcing does not, so convection weakens as the
                step grows beyond ``DELT0`` (300 s).
                ``"implicit"``: the same relaxation, solved with the instability
                that convection leaves at the end of the step, so that it depends
                much less on the step. The scheme runs twice per call.
        """
        if mass_flux_closure not in MASS_FLUX_CLOSURES:
            raise ValueError("mass_flux_closure must be one of {}, not {!r}".format(
                ", ".join(repr(name) for name in MASS_FLUX_CLOSURES), mass_flux_closure))
        self._implicit_closure = mass_flux_closure == "implicit"
        self.IPBL = 0
        self.MINORIG = minimum_convecting_layer
        self.ELCRIT = 0.0011
        self.TLCRIT = -55.0
        self.ENTP = 1.5
        self.SIGD = 0.05
        self.SIGS = 0.12
        # Emanuel's fall speeds are calibrated on Earth; carried to the loaded
        # planet by the drag balance (see emanuel_fall_speeds).
        self.OMTRAIN, self.OMTSNOW = emanuel_fall_speeds()
        self.COEFFR = 1.0
        self.COEFFS = 0.8
        self.CU = 0.7
        self.BETA = 10.0
        self.DTMAX = 0.9
        self.ALPHA = 0.1
        self.DAMP = 0.1
        # Dry-air constants and gravity come from the loaded planet profile,
        # read once here (as the condensible's properties are).
        self.CPD = float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"))
        self.RD = float(get_constant("gas_constant_of_dry_air", "J/kg/K"))
        self.G = float(get_constant("gravitational_acceleration", "m/s^2"))
        self.DELT0 = 300.0
        # Tuning keywords set the parameters above; everything else (name,
        # tendencies_in_diagnostics, or an unknown keyword, which raises)
        # goes to the base class. Match on the parameter names, not hasattr:
        # name and tendencies_in_diagnostics are sympl class attributes, and
        # hasattr would swallow them.
        super_kwargs = {}
        for key, value in kwargs.items():
            if key in _PHYSICAL_CONSTANTS:
                raise TypeError(
                    "{} is the physical constant {}; set it with "
                    "sympl.set_constant (or a planet profile), not as a keyword "
                    "of EmanuelConvectionPython".format(key, _PHYSICAL_CONSTANTS[key]))
            if key in EmanuelParams._fields:
                setattr(self, key, value)
            else:
                super_kwargs[key] = value
        self._detrain_condensate = bool(detrain_condensate)
        cond = emanuel_condensible_params(condensate_heat_capacity)
        # Detrained condensate is all ice below homogeneous freezing and all
        # liquid above t_max. For water Emanuel's 233.15 K and 268.15 K: the
        # ramp spans the colder 7/8 of the supercooling range, which this
        # carries to the condensible's own freezing temperatures.
        self._lf = float(cond.LF)
        self._t_min = float(cond.T_homogeneous_freeze)
        self._t_max = float(cond.T_freeze) - (
            float(cond.T_freeze) - float(cond.T_homogeneous_freeze)) / 8.0
        # Per-instance copies: sympl's tendencies_in_diagnostics adds entries
        # to diagnostic_properties, which would otherwise be the class dict
        # and leak into every later instance.
        self.diagnostic_properties = dict(self.diagnostic_properties)
        self.tendency_properties = dict(self.tendency_properties)
        if self._detrain_condensate:
            self.tendency_properties["cloud_liquid_water_mixing_ratio"] = {
                "dims": ["*", "mid_levels"],
                "units": "kg/kg s^-1",
            }
            self.tendency_properties["cloud_ice_mixing_ratio"] = {
                "dims": ["*", "mid_levels"],
                "units": "kg/kg s^-1",
            }
        tracer_inputs, tracer_tendencies = emanuel_tracer_properties(
            type(self).tendency_properties, self._detrain_condensate)
        self._tracers = tuple(tracer_inputs)
        self.input_properties = {**self.input_properties, **tracer_inputs}
        self.tendency_properties.update(tracer_tendencies)
        self._params = EmanuelParams(
            IPBL=int(self.IPBL),
            MINORIG=int(self.MINORIG),
            ELCRIT=float(self.ELCRIT),
            TLCRIT=float(self.TLCRIT),
            ENTP=float(self.ENTP),
            SIGD=float(self.SIGD),
            SIGS=float(self.SIGS),
            OMTRAIN=float(self.OMTRAIN),
            OMTSNOW=float(self.OMTSNOW),
            COEFFR=float(self.COEFFR),
            COEFFS=float(self.COEFFS),
            CU=float(self.CU),
            BETA=float(self.BETA),
            DTMAX=float(self.DTMAX),
            ALPHA=float(self.ALPHA),
            DAMP=float(self.DAMP),
            CPD=float(self.CPD),
            RD=float(self.RD),
            G=float(self.G),
            DELT0=float(self.DELT0),
        )
        self._cond = cond
        # (params, ncol, per_column(params, ncol)) from the last call.
        self._column_params = None
        super(EmanuelConvectionPython, self).__init__(**super_kwargs)

    #: Traced fields that are physical constants read from the registry when the
    #: component is built. They stay out of ``jax_parameters()`` (so a model's
    #: ``params`` hold only tunable numbers) but ``with_jax_parameters`` accepts them.
    jax_constant_fields = tuple(_PHYSICAL_CONSTANTS)

    def jax_parameters(self):
        """Return the EmanuelParams fields traced by the JAX kernel."""
        return {name: float(getattr(self._params, name)) for name in _JAX_PARAMETER_FIELDS
                if name not in self.jax_constant_fields}

    def with_jax_parameters(self, values):
        """Return a shallow copy with the named JAX parameters replaced."""
        cls = type(self)
        for name in values:
            if name not in _JAX_PARAMETER_FIELDS:
                raise ValueError(
                    "{} does not declare {!r} as a JAX parameter; "
                    "declared: {}".format(cls.__name__, name, ", ".join(_JAX_PARAMETER_FIELDS))
                )
        new = copy.copy(self)
        new._params = self._params._replace(**values)
        new._column_params = None
        return new

    def _per_column_params(self, ncol):
        """``per_column(self._params, ncol)``, rebuilt only when ncol or
        ``_params`` changes."""
        cached = self._column_params
        if cached is None or cached[0] is not self._params or cached[1] != ncol:
            cached = (self._params, ncol, per_column(self._params, ncol))
            self._column_params = cached
        return cached[2]

    @ensure_contiguous_state
    def array_call(self, state, timestep):
        check_no_later_tracers(self)
        t = state["air_temperature"]
        q = state["specific_humidity"]
        u = state["eastward_wind"]
        v = state["northward_wind"]
        p = state["air_pressure"]
        ph = state["air_pressure_on_interface_levels"]
        tracers = [state[name] for name in self._tracers]
        transposed = False
        if t.shape[0] != ph.shape[0] - 1:
            t = t.T
            q = q.T
            u = u.T
            v = v.T
            p = p.T
            ph = ph.T
            tracers = [tracer.T for tracer in tracers]
            transposed = True
        nlev, ncol = t.shape
        ntra = len(tracers)
        # A plain float, not the unyt_quantity UnytTimeDelta.total_seconds()
        # returns: numba strips the units on the way in, but Pyodide has no
        # numba, and the pure-Python kernel then subtracts a seconds-valued
        # DTMA term from the dimensionless CBMF in _numpy_vectorized_convect.
        # Same coercion, same reason, as sea_ice/component.py.
        delt = float(timestep.total_seconds())
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            if any(np.ndim(value) > 0 for value in self._params):
                raise NotImplementedError(
                    "EmanuelConvectionPython's JAX kernel takes one value per "
                    "parameter for all columns; this component has per-column "
                    "parameters (from with_parameters). Use NumPy inputs for "
                    "per-column parameters.")
            import jax.numpy as jnp
            from .kernel_jax import compute_qs_jax, emanuel_convect_jax

            t = jnp.asarray(t)
            q = jnp.asarray(q)
            u = jnp.asarray(u)
            v = jnp.asarray(v)
            p = jnp.asarray(p)
            ph = jnp.asarray(ph)
            qs = compute_qs_jax(t, p, self._cond, self._params.RD)
            cbmf_val = state.get("cloud_base_mass_flux", None)
            cbmf = jnp.zeros(ncol) if cbmf_val is None else jnp.asarray(cbmf_val)
            results = emanuel_convect_jax(
                t, q, qs, u, v, p, ph,
                nlev, nlev - 3, ntra, delt, cbmf, self._params, self._cond,
                detrain_condensate=self._detrain_condensate,
                lf=self._lf,
                t_min=self._t_min,
                t_max=self._t_max,
                tracers=jnp.stack(tracers, axis=1) if tracers else None,
                implicit_closure=self._implicit_closure,
            )
        else:
            params = self._per_column_params(ncol)
            # RD is not a per-column parameter, but with_parameters stores every
            # field as an (ncol,) array; it holds one value, passed as a scalar.
            qs = compute_qs(t, p, self._cond, float(np.ravel(self._params.RD)[0]))
            cbmf = state.get("cloud_base_mass_flux", np.zeros(ncol)).copy()
            tra_vector = np.empty((nlev, ntra, ncol))
            for i, tracer in enumerate(tracers):
                tra_vector[:, i] = tracer
            results = _numpy_vectorized_convect(
                t,
                q,
                qs,
                u,
                v,
                p,
                ph,
                nlev,
                nlev - 3,
                ntra,
                delt,
                cbmf,
                tra_vector,
                params,
                self._cond,
                self._detrain_condensate,
                self._lf,
                self._t_min,
                self._t_max,
                self._implicit_closure,
            )
        if tracers:
            ftra, results = results[-1], results[:-1]
        if self._detrain_condensate:
            ft, fq, fu, fv, precip, wd, tprime, qprime, cbmf_new, outcape, iflag, fql, fqi = results
        else:
            ft, fq, fu, fv, precip, wd, tprime, qprime, cbmf_new, outcape, iflag = results
            fql = None
            fqi = None
        if transposed:
            ft = ft.T
            fq = fq.T
            fu = fu.T
            fv = fv.T
            if fql is not None:
                fql = fql.T
                fqi = fqi.T
        tendencies = {
            "air_temperature": ft,
            "specific_humidity": fq,
            "eastward_wind": fu,
            "northward_wind": fv,
        }
        if self._detrain_condensate:
            tendencies["cloud_liquid_water_mixing_ratio"] = fql
            tendencies["cloud_ice_mixing_ratio"] = fqi
        for i, name in enumerate(self._tracers):
            transport = ftra[:, i].T if transposed else ftra[:, i]
            # Detrained cloud water and ice add to the transport of what was there.
            tendencies[name] = tendencies[name] + transport if name in tendencies else transport
        diagnostics = {
            "convective_state": iflag,
            "convective_precipitation_rate": precip,
            "convective_downdraft_velocity_scale": wd,
            "convective_downdraft_temperature_scale": tprime,
            "convective_downdraft_specific_humidity_scale": qprime,
            "cloud_base_mass_flux": cbmf_new,
            "atmosphere_convective_available_potential_energy": outcape,
        }
        diagnostics["air_temperature_tendency_from_convection"] = ft * 86400.0
        return tendencies, diagnostics


@njit
def _tlift_functional_np(P, T, Q, QS, GZ, ICB, NK, ND, NL, KK, TVP, TPK, CLW, params, cond):
    CPVMCL = cond.CL - cond.CPV
    EPS = params.RD / cond.RV
    EPSI = 1.0 / EPS
    AH0 = (
        (params.CPD * (1.0 - Q[NK]) + cond.CL * Q[NK]) * T[NK]
        + Q[NK] * (cond.LV0 - CPVMCL * (T[NK] - cond.T_lv_ref))
        + GZ[NK]
    )
    CPP = params.CPD * (1.0 - Q[NK]) + Q[NK] * cond.CPV
    CPINV = 1.0 / CPP
    if KK == 1:
        for i in range(ICB):
            CLW[i] = 0.0
        for i in range(NK, ICB):
            TPK[i] = T[NK] - (GZ[i] - GZ[NK]) * CPINV
            TVP[i] = TPK[i] * (1.0 + Q[NK] * EPSI)
    NST = NL if KK == 2 else ICB
    NSB = ICB + 1 if KK == 2 else ICB
    for i in range(NSB, NST + 1):
        TG = T[i]
        QG = QS[i]
        ALV = cond.LV0 - CPVMCL * (T[i] - cond.T_lv_ref)
        for j in range(2):
            S = 1.0 / (params.CPD + ALV * ALV * QG / (cond.RV * T[i] * T[i]))
            AHG = (
                params.CPD * TG
                + (cond.CL - params.CPD) * Q[NK] * T[i]
                + ALV * QG
                + GZ[i]
            )
            # 35 K is below every species' convective cut-off (CH4 ~61.5 K), so it
            # never binds for a parcel allowed to convect.
            TG = max(TG + S * (AH0 - AHG), 35.0)
            ES = _sat_vap_pressure(TG, cond)
            QG = EPS * ES / (P[i] - ES * (1.0 - EPS))
        TPK[i] = (
            AH0 - (cond.CL - params.CPD) * Q[NK] * T[i] - GZ[i] - ALV * QG
        ) / params.CPD
        CLW[i] = max(0.0, Q[NK] - QG)
        TVP[i] = TPK[i] * (1.0 + (QG / (1.0 - Q[NK])) * EPSI)
    return TVP, TPK, CLW


@njit
def _cloud_base_instability(TV, TVP, P, PH, PLCL, CPN_below, NK, ICB, params):
    """The instability (K) that drives the closure: the lifted parcel's buoyancy
    at its condensation level plus its mean below cloud base, plus DTMAX.
    ``CPN_below`` is the heat capacity of the air of level ICB - 1."""
    TVPPLCL = TVP[ICB - 1] - params.RD * TVP[ICB - 1] * (P[ICB - 1] - PLCL) / (
        CPN_below * P[ICB - 1]
    )
    TVAPLCL = TV[ICB] + (TVP[ICB] - TVP[ICB + 1]) * (PLCL - P[ICB]) / (
        P[ICB] - P[ICB + 1]
    )
    DTPBL = 0.0
    for i in range(NK, ICB):
        DTPBL += (TVP[i] - TV[i]) * (PH[i] - PH[i + 1])
    DTPBL /= PH[NK] - PH[ICB]
    return TVPPLCL - TVAPLCL + params.DTMAX + DTPBL


@njit
def _implicit_mass_flux(CBMF, DTMA, REMOVAL, DELT, params):
    """The cloud-base mass flux M at the end of the step that solves

        DELT0 (M - CBMF) / DELT = -DAMP M + 0.1 ALPHA (DTMA - REMOVAL M DELT)

    where ``REMOVAL`` (K s^-1 per kg m^-2 s^-1) is the rate at which a unit of
    mass flux uses up the instability."""
    ratio = DELT / params.DELT0
    forcing = 0.1 * params.ALPHA * ratio
    return max((CBMF + forcing * DTMA)
               / (1.0 + params.DAMP * ratio + forcing * REMOVAL * DELT), 0.0)


@njit
def _convect_functional_np(
    T_in,
    Q_in,
    QS_in,
    U_in,
    V_in,
    P_in,
    PH_in,
    ND,
    NL,
    NTRA,
    DELT,
    CBMF_in,
    TRA_in,
    params,
    cond,
    detrain_condensate=False,
    lf=333550.0,
    t_min=233.15,
    t_max=268.15,
    implicit_closure=False,
    mass_flux=-1.0,
):
    """One column. The cloud-base mass flux is ``mass_flux`` if that is not
    negative, and the closure's otherwise. After the outputs come what
    ``_convect_implicit_np`` needs: the closure's instability DTMA (K), the
    parcel's level NK and the cloud-base level ICB."""
    T = T_in.copy()
    Q = Q_in.copy()
    QS = QS_in.copy()
    U = U_in.copy()
    V = V_in.copy()
    P = P_in.copy()
    PH = PH_in.copy()
    TRA = TRA_in.copy()
    CBMF = CBMF_in
    FT = np.zeros(ND)
    FQ = np.zeros(ND)
    FU = np.zeros(ND)
    FV = np.zeros(ND)
    FQL = np.zeros(ND)
    FQI = np.zeros(ND)
    FTRA = np.zeros((ND, NTRA))
    CPVMCL = cond.CL - cond.CPV
    EPS = params.RD / cond.RV
    EPSI = 1.0 / EPS
    GINV = 1.0 / params.G
    DELTI = 1.0 / DELT
    PRECIP = 0.0
    WD = 0.0
    TPRIME = 0.0
    QPRIME = 0.0
    IFLAG = 0
    OUTCAPE = 0.0
    # TH (potential temperature) is computed but never used in this function.
    # It is a carry-over from the original Fortran code. Commented out rather
    # than deleted to preserve the original structure. The 1000 hPa reference
    # pressure is Earth-specific; generalisation deferred to a future pass.
    # TH = np.zeros(NL + 1)
    # for i in range(NL + 1):
    #     RDCP = (params.RD * (1.0 - Q[i]) + Q[i] * params.RV) / (
    #         params.CPD * (1.0 - Q[i]) + Q[i] * params.CPV
    #     )
    #     TH[i] = T[i] * (1000.0 / P[i]) ** RDCP
    GZ = np.zeros(ND + 1)
    CPN = np.zeros(ND + 1)
    H = np.zeros(ND + 1)
    LV = np.zeros(ND + 1)
    HM = np.zeros(ND + 1)
    TV = np.zeros(ND + 1)
    GZ[0] = 0.0
    CPN[0] = params.CPD * (1.0 - Q[0]) + Q[0] * cond.CPV
    H[0] = T[0] * CPN[0]
    LV[0] = cond.LV0 - CPVMCL * (T[0] - cond.T_lv_ref)
    HM[0] = LV[0] * Q[0]
    TV[0] = T[0] * (1.0 + Q[0] * EPSI - Q[0])
    AHMIN = 1.0e12
    IHMIN = NL
    for i in range(1, NL + 1):
        TVX = T[i] * (1.0 + Q[i] * EPSI - Q[i])
        TVY = T[i - 1] * (1.0 + Q[i - 1] * EPSI - Q[i - 1])
        GZ[i] = GZ[i - 1] + 0.5 * params.RD * (TVX + TVY) * (P[i - 1] - P[i]) / PH[i]
        CPN[i] = params.CPD * (1.0 - Q[i]) + cond.CPV * Q[i]
        H[i] = T[i] * CPN[i] + GZ[i]
        LV[i] = cond.LV0 - CPVMCL * (T[i] - cond.T_lv_ref)
        HM[i] = (
            (params.CPD * (1.0 - Q[i]) + cond.CL * Q[i]) * (T[i] - T[0])
            + LV[i] * Q[i]
            + GZ[i]
        )
        TV[i] = T[i] * (1.0 + Q[i] * EPSI - Q[i])
        if (i + 1) >= params.MINORIG and HM[i] < AHMIN and HM[i] < HM[i - 1]:
            AHMIN = HM[i]
            IHMIN = i
    IHMIN = min(IHMIN, NL - 1)
    AHMAX = 0.0
    NK = 0
    for i in range(params.MINORIG - 1, IHMIN + 1):
        if HM[i] > AHMAX:
            NK = i
            AHMAX = HM[i]
    if _parcel_too_cold(T[NK], cond) or Q[NK] <= 0.0 or IHMIN == (NL - 1):
        CBMF = 0.0
        return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, 0.0, 0, 0
    RH = Q[NK] / QS[NK]
    PLCL = _lcl_pressure(P[NK], RH, T[NK], cond)
    if PLCL < 200.0 or PLCL >= 2000.0:
        IFLAG = 2
        CBMF = 0.0
        return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, 0.0, 0, 0
    ICB = NL - 1
    for i in range(NK + 1, NL + 1):
        if P[i] < PLCL:
            ICB = min(ICB, i)
    if ICB >= (NL - 1):
        IFLAG = 3
        CBMF = 0.0
        return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, 0.0, 0, 0
    TVP = np.zeros(ND)
    TP = np.zeros(ND)
    CLW = np.zeros(ND)
    TVP, TP, CLW = _tlift_functional_np(
        P, T, Q, QS, GZ, ICB, NK, ND, NL, 1, TVP, TP, CLW, params, cond
    )
    for i in range(NK, ICB + 1):
        TVP[i] -= TP[i] * Q[NK]
    if CBMF == 0.0 and TVP[ICB] <= (TV[ICB] - params.DTMAX):
        return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, 0.0, 0, 0
    if IFLAG != 4:
        IFLAG = 1
    TVP, TP, CLW = _tlift_functional_np(
        P, T, Q, QS, GZ, ICB, NK, ND, NL, 2, TVP, TP, CLW, params, cond
    )
    EP = np.zeros(ND)
    SIGP = np.zeros(ND)
    for i in range(NK + 1):
        EP[i] = 0.0
        SIGP[i] = params.SIGS
    for i in range(NK + 1, NL + 1):
        TCA = TP[i] - cond.T_freeze
        ELACRIT = (
            params.ELCRIT if TCA >= 0.0 else params.ELCRIT * (1.0 - TCA / params.TLCRIT)
        )
        ELACRIT = max(ELACRIT, 0.0)
        EPMAX = 0.999
        EP[i] = EPMAX * (1.0 - ELACRIT / max(CLW[i], 1.0e-8))
        EP[i] = max(min(EP[i], EPMAX), 0.0)
        SIGP[i] = params.SIGS
    for i in range(ICB + 1, NL + 1):
        TVP[i] -= TP[i] * Q[NK]
    HP = H.copy()
    NENT = np.zeros(ND + 1, dtype=np.int32)
    WATER = np.zeros(ND + 1)
    EVAP = np.zeros(ND + 1)
    WT = np.full(ND + 1, params.OMTSNOW)
    MP = np.zeros(ND + 1)
    M = np.zeros(ND + 1)
    LVCP = np.zeros(ND + 1)
    for i in range(NL + 1):
        LVCP[i] = LV[i] / CPN[i]
    QENT = np.zeros((ND + 1, ND + 1))
    ELIJ = np.zeros((ND + 1, ND + 1))
    MENT = np.zeros((ND + 1, ND + 1))
    SIJ = np.zeros((ND + 1, ND + 1))
    UENT = np.zeros((ND + 1, ND + 1))
    VENT = np.zeros((ND + 1, ND + 1))
    TRAENT = np.zeros((ND + 1, ND + 1, max(1, NTRA)))
    for i in range(NL + 1):
        for j in range(NL + 1):
            QENT[i, j] = Q[j]
            UENT[i, j] = U[j]
            VENT[i, j] = V[j]
            for k in range(NTRA):
                TRAENT[i, j, k] = TRA[j, k]
    QP = np.zeros(ND + 1)
    UP = np.zeros(ND + 1)
    VP = np.zeros(ND + 1)
    TRAP = np.zeros((ND + 1, max(1, NTRA)))
    QP[0] = Q[0]
    UP[0] = U[0]
    VP[0] = V[0]
    for i in range(NTRA):
        TRAP[0, i] = TRA[0, i]
    for i in range(1, NL + 1):
        QP[i] = Q[i - 1]
        UP[i] = U[i - 1]
        VP[i] = V[i - 1]
        for j in range(NTRA):
            TRAP[i, j] = TRA[i - 1, j]
    CAPE = 0.0
    CAPEM = 0.0
    INB = ICB + 1
    INB1 = INB
    BYP = 0.0
    for i in range(ICB + 1, NL):
        BY = (TVP[i] - TV[i]) * (PH[i] - PH[i + 1]) / P[i]
        CAPE += BY
        if BY >= 0.0:
            INB1 = i + 1
        if CAPE > 0.0:
            INB = i + 1
            BYP = (TVP[i + 1] - TV[i + 1]) * (PH[i + 1] - PH[i + 2]) / P[i + 1]
            CAPEM = CAPE
    INB = max(INB, INB1)
    CAPE = CAPEM + BYP
    DEFRAC = max(CAPEM - CAPE, 0.001)
    FRAC = min(max(-CAPE / DEFRAC, 0.0), 1.0)
    # CAPE above is the scheme's own sum (K), which sets the cloud top. The
    # diagnostic is the parcel's positive area from cloud base up, in J/kg.
    for i in range(ICB, NL):
        OUTCAPE += params.RD * max(TVP[i] - TV[i], 0.0) * (PH[i] - PH[i + 1]) / P[i]
    for i in range(ICB, INB + 1):
        HP[i] = H[NK] + (LV[i] + (params.CPD - cond.CPV) * T[i]) * EP[i] * CLW[i]
    DTMA = _cloud_base_instability(TV, TVP, P, PH, PLCL, CPN[ICB - 1], NK, ICB, params)
    CBMFOLD = CBMF
    if mass_flux >= 0.0:
        CBMF = mass_flux
    elif implicit_closure:
        CBMF = _implicit_mass_flux(CBMF, DTMA, 0.0, DELT, params)
    else:
        DAMPS = params.DAMP * DELT / params.DELT0
        CBMF = (1.0 - DAMPS) * CBMF + 0.1 * params.ALPHA * DTMA
        CBMF = max(CBMF, 0.0)
    if CBMF == 0.0 and CBMFOLD == 0.0:
        return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, DTMA, NK, ICB
    M[ICB] = 0.0
    DBOSUM = 0.0
    for i in range(ICB + 1, INB + 1):
        k = min(i, INB1)
        DBO = abs(TV[k] - TVP[k]) + params.ENTP * 0.02 * (PH[k] - PH[k + 1])
        DBOSUM += DBO
        M[i] = CBMF * DBO
    if DBOSUM > 0:
        for i in range(ICB + 1, INB + 1):
            M[i] /= DBOSUM
    for i in range(ICB + 1, INB + 1):
        QTI = Q[NK] - EP[i] * CLW[i]
        for j in range(ICB, INB + 1):
            BF2 = 1.0 + LV[j] * LV[j] * QS[j] / (cond.RV * T[j] * T[j] * params.CPD)
            ANUM = H[j] - HP[i] + (cond.CPV - params.CPD) * T[j] * (QTI - Q[j])
            DENOM = H[i] - HP[i] + (params.CPD - cond.CPV) * (Q[i] - QTI) * T[j]
            DEI = DENOM
            if abs(DEI) < 0.01:
                DEI = 0.01
            SIJ[i, j] = ANUM / DEI
            SIJ[i, i] = 1.0
            ALTEM = (SIJ[i, j] * Q[i] + (1.0 - SIJ[i, j]) * QTI - QS[j]) / BF2
            CWAT = CLW[j] * (1.0 - EP[j])
            if (SIJ[i, j] < 0.0 or SIJ[i, j] > 1.0 or ALTEM > CWAT) and j > i:
                ANUM -= LV[j] * (QTI - QS[j] - CWAT * BF2)
                DENOM += LV[j] * (Q[i] - QTI)
                if abs(DENOM) < 0.01:
                    DENOM = 0.01
                SIJ[i, j] = ANUM / DENOM
                ALTEM = (
                    SIJ[i, j] * Q[i]
                    + (1.0 - SIJ[i, j]) * QTI
                    - QS[j]
                    - (BF2 - 1.0) * CWAT
                )
            if 0.0 < SIJ[i, j] < 0.9:
                QENT[i, j] = SIJ[i, j] * Q[i] + (1.0 - SIJ[i, j]) * QTI
                UENT[i, j] = SIJ[i, j] * U[i] + (1.0 - SIJ[i, j]) * U[NK]
                VENT[i, j] = SIJ[i, j] * V[i] + (1.0 - SIJ[i, j]) * V[NK]
                for k in range(NTRA):
                    TRAENT[i, j, k] = (
                        SIJ[i, j] * TRA[i, k] + (1.0 - SIJ[i, j]) * TRA[NK, k]
                    )
                ELIJ[i, j] = max(0.0, ALTEM)
                MENT[i, j] = M[i] / (1.0 - SIJ[i, j])
                NENT[i] += 1
            SIJ[i, j] = min(max(SIJ[i, j], 0.0), 1.0)
        if NENT[i] == 0:
            MENT[i, i] = M[i]
            QENT[i, i] = Q[NK] - EP[i] * CLW[i]
            UENT[i, i] = U[NK]
            VENT[i, i] = V[NK]
            for k in range(NTRA):
                TRAENT[i, i, k] = TRA[NK, k]
            ELIJ[i, i] = CLW[i]
            SIJ[i, i] = 1.0
    SIJ[INB, INB] = 1.0
    for i in range(ICB + 1, INB + 1):
        if NENT[i] != 0:
            QP1 = Q[NK] - EP[i] * CLW[i]
            ANUM = H[i] - HP[i] - LV[i] * (QP1 - QS[i])
            DENOM = H[i] - HP[i] + LV[i] * (Q[i] - QP1)
            if abs(DENOM) < 0.01:
                DENOM = 0.01
            SCRIT = ANUM / DENOM
            ALT = QP1 - QS[i] + SCRIT * (Q[i] - QP1)
            if ALT < 0.0:
                SCRIT = 1.0
            SCRIT = max(SCRIT, 0.0)
            ASIJ = 0.0
            SMIN = 1.0
            for j in range(ICB, INB + 1):
                if 0.0 < SIJ[i, j] < 0.9:
                    if j > i:
                        SMID = min(SIJ[i, j], SCRIT)
                        SJMAX = SMID
                        SJMIN = SMID
                        if SMID < SMIN and SIJ[i, j + 1] < SMID:
                            SMIN = SMID
                            SJMAX = min(min(SIJ[i, j + 1], SIJ[i, j]), SCRIT)
                            SJMIN = min(max(SIJ[i, j - 1], SIJ[i, j]), SCRIT)
                    else:
                        SJMAX = max(SIJ[i, j + 1], SCRIT)
                        SMID = max(SIJ[i, j], SCRIT)
                        SJMIN = max(SIJ[i, j - 1] if j > 0 else 0.0, SCRIT)
                    ASIJ += (abs(SJMAX - SMID) + abs(SJMIN - SMID)) * (
                        PH[j] - PH[j + 1]
                    )
                    MENT[i, j] *= (abs(SJMAX - SMID) + abs(SJMIN - SMID)) * (
                        PH[j] - PH[j + 1]
                    )
            ASIJ = max(1.0e-21, ASIJ)
            for j in range(ICB, INB + 1):
                MENT[i, j] /= ASIJ
            s = 0.0
            for j in range(ICB, INB + 1):
                s += MENT[i, j]
            if s < 1.0e-18:
                NENT[i] = 0
                MENT[i, i] = M[i]
                QENT[i, i] = Q[NK] - EP[i] * CLW[i]
                UENT[i, i] = U[NK]
                VENT[i, i] = V[NK]
                for k in range(NTRA):
                    TRAENT[i, i, k] = TRA[NK, k]
                ELIJ[i, i] = CLW[i]
                SIJ[i, i] = 1.0
    if EP[INB] >= 0.0001:
        JTT = 0
        for i in range(INB, -1, -1):
            WDTRAIN = params.G * EP[i] * M[i] * CLW[i]
            if i > 0:
                for j in range(i):
                    WDTRAIN += (
                        params.G
                        * max(0.0, ELIJ[j, i] - (1.0 - EP[i]) * CLW[i])
                        * MENT[j, i]
                    )
            COEFF = params.COEFFR if T[i] > cond.T_freeze else params.COEFFS
            WT[i] = params.OMTRAIN if T[i] > cond.T_freeze else params.OMTSNOW
            AFAC = max(
                COEFF
                * PH[i]
                * (QS[i] - 0.5 * (Q[i] + QP[i + 1]))
                / (1.0e4 + 2.0e3 * PH[i] * QS[i]),
                0.0,
            )
            SIGT = min(max(SIGP[i], 0.0), 1.0)
            B6 = 100.0 * (PH[i] - PH[i + 1]) * SIGT * AFAC / WT[i]
            C6 = (WATER[i + 1] * WT[i + 1] + WDTRAIN / params.SIGD) / WT[i]
            REVAP = 0.5 * (-B6 + np.sqrt(B6 * B6 + 4.0 * C6))
            EVAP[i] = SIGT * AFAC * REVAP
            WATER[i] = REVAP * REVAP
            if i > 0:
                DHDP = max((H[i] - H[i - 1]) / (P[i - 1] - P[i]), 10.0)
                MP[i] = 100.0 * GINV * LV[i] * params.SIGD * EVAP[i] / DHDP
                FAC = 20.0 / (PH[i - 1] - PH[i])
                MP[i] = (FAC * MP[i + 1] + MP[i]) / (1.0 + FAC)
                if P[i] > (0.949 * P[0]):
                    JTT = max(JTT, i)
                    MP[i] = MP[JTT] * (P[0] - P[i]) / (P[0] - P[JTT])
            if i != INB:
                QSTM = QS[0] if i == 0 else QS[i - 1]
                if MP[i] > MP[i + 1]:
                    RAT = MP[i + 1] / MP[i]
                    QP[i] = (
                        QP[i + 1] * RAT
                        + Q[i] * (1.0 - RAT)
                        + 100.0
                        * GINV
                        * params.SIGD
                        * (PH[i] - PH[i + 1])
                        * (EVAP[i] / MP[i])
                    )
                    UP[i] = UP[i + 1] * RAT + U[i] * (1.0 - RAT)
                    VP[i] = VP[i + 1] * RAT + V[i] * (1.0 - RAT)
                    for k in range(NTRA):
                        TRAP[i, k] = TRAP[i + 1, k] * RAT + TRA[i, k] * (1.0 - RAT)
                elif MP[i + 1] > 0.0:
                    QP[i] = (
                        GZ[i + 1]
                        - GZ[i]
                        + QP[i + 1] * (LV[i + 1] + T[i + 1] * (cond.CL - params.CPD))
                        + params.CPD * (T[i + 1] - T[i])
                    ) / (LV[i] + T[i] * (cond.CL - params.CPD))
                    UP[i] = UP[i + 1]
                    VP[i] = VP[i + 1]
                    for k in range(NTRA):
                        TRAP[i, k] = TRAP[i + 1, k]
                QP[i] = max(min(QP[i], QSTM), 0.0)
        PRECIP += (
            WT[0] * params.SIGD * WATER[0] * 3600.0 * 24000.0 / (cond.ROWL * params.G)
        )
    WD = params.BETA * abs(MP[ICB]) * 0.01 * params.RD * T[ICB] / (params.SIGD * P[ICB])
    QPRIME = 0.5 * (QP[0] - Q[0])
    TPRIME = cond.LV0 * QPRIME / params.CPD
    DPINV = 0.01 / (PH[0] - PH[1])
    AM = 0.0
    if NK == 0:
        for ii in range(1, INB + 1):
            AM += M[ii]
    if (2.0 * params.G * DPINV * AM) >= DELTI:
        IFLAG = 4
    FT[0] += (
        params.G * DPINV * AM * (T[1] - T[0] + (GZ[1] - GZ[0]) / CPN[0])
        - LVCP[0] * params.SIGD * EVAP[0]
        + params.SIGD
        * WT[1]
        * (cond.CL - params.CPD)
        * WATER[1]
        * (T[1] - T[0])
        * DPINV
        / CPN[0]
    )
    FQ[0] += (
        params.G * MP[1] * (QP[1] - Q[0]) * DPINV
        + params.SIGD * EVAP[0]
        + params.G * AM * (Q[1] - Q[0]) * DPINV
    )
    FU[0] += params.G * DPINV * (MP[1] * (UP[1] - U[0]) + AM * (U[1] - U[0]))
    FV[0] += params.G * DPINV * (MP[1] * (VP[1] - V[0]) + AM * (V[1] - V[0]))
    for j in range(NTRA):
        FTRA[0, j] += (
            params.G
            * DPINV
            * (MP[1] * (TRAP[1, j] - TRA[0, j]) + AM * (TRA[1, j] - TRA[0, j]))
        )
    for j in range(1, INB + 1):
        if detrain_condensate:
            ret = ELIJ[j, 0]
            detr = params.G * DPINV * MENT[j, 0] * ret
            f_liq = min(max((T[0] - t_min) / (t_max - t_min), 0.0), 1.0)
            FQL[0] += f_liq * detr
            FQI[0] += (1.0 - f_liq) * detr
            FQ[0] += params.G * DPINV * MENT[j, 0] * (QENT[j, 0] - ret - Q[0])
        else:
            FQ[0] += params.G * DPINV * MENT[j, 0] * (QENT[j, 0] - Q[0])
        FU[0] += params.G * DPINV * MENT[j, 0] * (UENT[j, 0] - U[0])
        FV[0] += params.G * DPINV * MENT[j, 0] * (VENT[j, 0] - V[0])
        for k in range(NTRA):
            FTRA[0, k] += params.G * DPINV * MENT[j, 0] * (TRAENT[j, 0, k] - TRA[0, k])
    for i in range(1, INB + 1):
        DPINV = 0.01 / (PH[i] - PH[i + 1])
        CPINV = 1.0 / CPN[i]
        AMP1 = 0.0
        if i >= NK:
            for ii in range(i + 1, INB + 2):
                AMP1 += M[ii]
        for k in range(i + 1):
            for jj in range(i + 1, INB + 2):
                AMP1 += MENT[k, jj]
        if (2.0 * params.G * DPINV * AMP1) >= DELTI:
            IFLAG = 4
        AD = 0.0
        for k in range(i):
            for jj in range(i, INB + 1):
                AD += MENT[jj, k]
        FT[i] += (
            params.G
            * DPINV
            * (
                AMP1 * (T[i + 1] - T[i] + (GZ[i + 1] - GZ[i]) * CPINV)
                - AD * (T[i] - T[i - 1] + (GZ[i] - GZ[i - 1]) * CPINV)
            )
            - params.SIGD * LVCP[i] * EVAP[i]
        )
        FT[i] += (
            params.G
            * DPINV
            * MENT[i, i]
            * (HP[i] - H[i] + T[i] * (cond.CPV - params.CPD) * (Q[i] - QENT[i, i]))
            * CPINV
        )
        FT[i] += (
            params.SIGD
            * WT[i + 1]
            * (cond.CL - params.CPD)
            * WATER[i + 1]
            * (T[i + 1] - T[i])
            * DPINV
            * CPINV
        )
        FQ[i] += params.G * DPINV * (AMP1 * (Q[i + 1] - Q[i]) - AD * (Q[i] - Q[i - 1]))
        FU[i] += params.G * DPINV * (AMP1 * (U[i + 1] - U[i]) - AD * (U[i] - U[i - 1]))
        FV[i] += params.G * DPINV * (AMP1 * (V[i + 1] - V[i]) - AD * (V[i] - V[i - 1]))
        for k in range(NTRA):
            FTRA[i, k] += (
                params.G
                * DPINV
                * (
                    AMP1 * (TRA[i + 1, k] - TRA[i, k])
                    - AD * (TRA[i, k] - TRA[i - 1, k])
                )
            )
        for k in range(i):
            AWAT = max(ELIJ[k, i] - (1.0 - EP[i]) * CLW[i], 0.0)
            if detrain_condensate:
                ret = min(ELIJ[k, i], (1.0 - EP[i]) * CLW[i])
                detr = params.G * DPINV * MENT[k, i] * ret
                f_liq = min(max((T[i] - t_min) / (t_max - t_min), 0.0), 1.0)
                FQL[i] += f_liq * detr
                FQI[i] += (1.0 - f_liq) * detr
                FQ[i] += params.G * DPINV * MENT[k, i] * (QENT[k, i] - AWAT - ret - Q[i])
            else:
                FQ[i] += params.G * DPINV * MENT[k, i] * (QENT[k, i] - AWAT - Q[i])
            FU[i] += params.G * DPINV * MENT[k, i] * (UENT[k, i] - U[i])
            FV[i] += params.G * DPINV * MENT[k, i] * (VENT[k, i] - V[i])
            for j in range(NTRA):
                FTRA[i, j] += (
                    params.G * DPINV * MENT[k, i] * (TRAENT[k, i, j] - TRA[i, j])
                )
        for k in range(i, INB + 1):
            if detrain_condensate:
                ret = ((1.0 - EP[i]) * CLW[i]) if k == i else ELIJ[k, i]
                detr = params.G * DPINV * MENT[k, i] * ret
                f_liq = min(max((T[i] - t_min) / (t_max - t_min), 0.0), 1.0)
                FQL[i] += f_liq * detr
                FQI[i] += (1.0 - f_liq) * detr
                FQ[i] += params.G * DPINV * MENT[k, i] * (QENT[k, i] - ret - Q[i])
            else:
                FQ[i] += params.G * DPINV * MENT[k, i] * (QENT[k, i] - Q[i])
            FU[i] += params.G * DPINV * MENT[k, i] * (UENT[k, i] - U[i])
            FV[i] += params.G * DPINV * MENT[k, i] * (VENT[k, i] - V[i])
            for j in range(NTRA):
                FTRA[i, j] += (
                    params.G * DPINV * MENT[k, i] * (TRAENT[k, i, j] - TRA[i, j])
                )
        FQ[i] += (
            params.SIGD * EVAP[i]
            + params.G
            * (MP[i + 1] * (QP[i + 1] - Q[i]) - MP[i] * (QP[i] - Q[i - 1]))
            * DPINV
        )
        FU[i] += (
            params.G
            * (MP[i + 1] * (UP[i + 1] - U[i]) - MP[i] * (UP[i] - U[i - 1]))
            * DPINV
        )
        FV[i] += (
            params.G
            * (MP[i + 1] * (VP[i + 1] - V[i]) - MP[i] * (VP[i] - V[i - 1]))
            * DPINV
        )
        for j in range(NTRA):
            FTRA[i, j] += (
                params.G
                * DPINV
                * (
                    MP[i + 1] * (TRAP[i + 1, j] - TRA[i, j])
                    - MP[i] * (TRAP[i, j] - TRA[i - 1, j])
                )
            )
    if detrain_condensate:
        for i in range(INB + 1):
            FT[i] += (LV[i] * FQL[i] + (LV[i] + lf) * FQI[i]) / CPN[i]
    FQOLD = FQ[INB]
    FQ[INB] *= 1.0 - FRAC
    FQ[INB - 1] += (
        FRAC
        * FQOLD
        * ((PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB]))
        * LV[INB]
        / LV[INB - 1]
    )
    if detrain_condensate:
        ph_ratio = (PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB])
        FQLOLD = FQL[INB]
        FQL[INB] *= 1.0 - FRAC
        FQL[INB - 1] += FRAC * FQLOLD * ph_ratio
        FQIOLD = FQI[INB]
        FQI[INB] *= 1.0 - FRAC
        FQI[INB - 1] += FRAC * FQIOLD * ph_ratio
    FTOLD = FT[INB]
    FT[INB] *= 1.0 - FRAC
    FT[INB - 1] += (
        FRAC
        * FTOLD
        * ((PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB]))
        * CPN[INB]
        / CPN[INB - 1]
    )
    FUOLD = FU[INB]
    FU[INB] *= 1.0 - FRAC
    FU[INB - 1] += FRAC * FUOLD * ((PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB]))
    FVOLD = FV[INB]
    FV[INB] *= 1.0 - FRAC
    FV[INB - 1] += FRAC * FVOLD * ((PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB]))
    for k in range(NTRA):
        FTRAOLD = FTRA[INB, k]
        FTRA[INB, k] *= 1.0 - FRAC
        FTRA[INB - 1, k] += (
            FRAC * FTRAOLD * (PH[INB] - PH[INB + 1]) / (PH[INB - 1] - PH[INB])
        )
    ENTS = 0.0
    UAV = 0.0
    VAV = 0.0
    DENOM2 = PH[0] - PH[INB + 1]
    for i in range(INB + 1):
        dp = PH[i] - PH[i + 1]
        if detrain_condensate:
            ENTS += (CPN[i] * FT[i] + LV[i] * FQ[i] - lf * FQI[i]) * dp
        else:
            ENTS += (CPN[i] * FT[i] + LV[i] * FQ[i]) * dp
        UAV += FU[i] * dp
        VAV += FV[i] * dp
    ENTS /= DENOM2
    UAV /= DENOM2
    VAV /= DENOM2
    for i in range(INB + 1):
        FT[i] -= ENTS / CPN[i]
        FU[i] = (1.0 - params.CU) * (FU[i] - UAV)
        FV[i] = (1.0 - params.CU) * (FV[i] - VAV)
    for k in range(NTRA):
        TRAAV = 0.0
        for i in range(INB + 1):
            TRAAV += FTRA[i, k] * (PH[i] - PH[i + 1])
        TRAAV /= DENOM2
        for i in range(INB + 1):
            FTRA[i, k] -= TRAAV
    return FT, FQ, FU, FV, PRECIP, WD, TPRIME, QPRIME, CBMF, OUTCAPE, IFLAG, FQL, FQI, FTRA, DTMA, NK, ICB


@njit
def _instability_at_np(T, Q, QS, P, PH, NK, ICB, ND, params, cond):
    """``_cloud_base_instability`` of a column, for a given parcel level and cloud base."""
    EPSI = cond.RV / params.RD
    GZ = np.zeros(ND + 1)
    TV = T * (1.0 + Q * EPSI - Q)
    for i in range(1, ICB + 2):
        GZ[i] = GZ[i - 1] + 0.5 * params.RD * (TV[i] + TV[i - 1]) * (P[i - 1] - P[i]) / PH[i]
    PLCL = _lcl_pressure(P[NK], Q[NK] / QS[NK], T[NK], cond)
    TVP = np.zeros(ND)
    TP = np.zeros(ND)
    CLW = np.zeros(ND)
    for KK in (1, 2):
        TVP, TP, CLW = _tlift_functional_np(
            P, T, Q, QS, GZ, ICB, NK, ND, ICB + 1, KK, TVP, TP, CLW, params, cond
        )
    TVP -= TP * Q[NK]
    CPN_below = params.CPD * (1.0 - Q[ICB - 1]) + cond.CPV * Q[ICB - 1]
    return _cloud_base_instability(TV, TVP, P, PH, PLCL, CPN_below, NK, ICB, params)


@njit
def _convect_implicit_np(
    T, Q, QS, U, V, P, PH, ND, NL, NTRA, DELT, CBMF, TRA, params, cond,
    detrain_condensate, lf, t_min, t_max,
):
    """One column with the implicit closure: the scheme runs with a first guess
    of the mass flux, which shows how fast convection uses up the instability,
    and runs again with the mass flux that takes this into account."""
    first = _convect_functional_np(
        T, Q, QS, U, V, P, PH, ND, NL, NTRA, DELT, CBMF, TRA, params, cond,
        detrain_condensate, lf, t_min, t_max, True, -1.0,
    )
    guess, DTMA, NK, ICB = first[8], first[14], first[15], first[16]
    if guess <= 0.0:
        return first
    # The rate is that of the first DELT0 seconds, over which it is nearly constant,
    # or less: a level must keep half its humidity, or the parcel could run dry.
    step = min(DELT, params.DELT0)
    for i in range(ICB + 2):
        if Q[i] > 0.0 and first[1][i] < 0.0:
            step = min(step, -0.5 * Q[i] / first[1][i])
    T_after = T + step * first[0]
    Q_after = Q + step * first[1]
    QS_after = QS.copy()
    for i in range(ICB + 2):
        QS_after[i] *= _sat_vap_pressure(T_after[i], cond) / _sat_vap_pressure(T[i], cond)
    before = _instability_at_np(T, Q, QS, P, PH, NK, ICB, ND, params, cond)
    after = _instability_at_np(T_after, Q_after, QS_after, P, PH, NK, ICB, ND, params, cond)
    REMOVAL = max((before - after) / (step * guess), 0.0)
    return _convect_functional_np(
        T, Q, QS, U, V, P, PH, ND, NL, NTRA, DELT, CBMF, TRA, params, cond,
        detrain_condensate, lf, t_min, t_max, True,
        _implicit_mass_flux(CBMF, DTMA, REMOVAL, DELT, params),
    )


@njit
def _params_at(params, i):
    """Column ``i``'s values of per-column ``params``, as scalars."""
    return EmanuelParams(
        params.IPBL[i], params.MINORIG[i], params.ELCRIT[i], params.TLCRIT[i],
        params.ENTP[i], params.SIGD[i], params.SIGS[i], params.OMTRAIN[i],
        params.OMTSNOW[i], params.COEFFR[i], params.COEFFS[i], params.CU[i],
        params.BETA[i], params.DTMAX[i], params.ALPHA[i], params.DAMP[i],
        params.CPD[i], params.RD[i], params.G[i], params.DELT0[i])


def _convect_columns(
    t, q, qs, u, v, p, ph, ND, NL, NTRA, DELT, cbmf, tra, params, cond,
    detrain_condensate=False, lf=333550.0, t_min=233.15, t_max=268.15,
    implicit_closure=False,
):
    nlev, ncol = t.shape
    ft = np.zeros(t.shape)
    fq = np.zeros(q.shape)
    fu = np.zeros(u.shape)
    fv = np.zeros(v.shape)
    fql = np.zeros(q.shape)
    fqi = np.zeros(q.shape)
    ftra = np.zeros((nlev, NTRA, ncol))
    precip = np.zeros(ncol)
    wd = np.zeros(ncol)
    tprime = np.zeros(ncol)
    qprime = np.zeros(ncol)
    cbmf_new = np.zeros(ncol)
    outcape = np.zeros(ncol)
    iflag = np.zeros(ncol, dtype=np.int32)
    for i in prange(ncol):
        if implicit_closure:
            res = _convect_implicit_np(
                t[:, i], q[:, i], qs[:, i], u[:, i], v[:, i], p[:, i], ph[:, i],
                ND, NL, NTRA, DELT, cbmf[i], tra[:, :, i], _params_at(params, i), cond,
                detrain_condensate, lf, t_min, t_max,
            )
        else:
            res = _convect_functional_np(
                t[:, i], q[:, i], qs[:, i], u[:, i], v[:, i], p[:, i], ph[:, i],
                ND, NL, NTRA, DELT, cbmf[i], tra[:, :, i], _params_at(params, i), cond,
                detrain_condensate, lf, t_min, t_max,
            )
        (
            ft[:, i],
            fq[:, i],
            fu[:, i],
            fv[:, i],
            precip[i],
            wd[i],
            tprime[i],
            qprime[i],
            cbmf_new[i],
            outcape[i],
            iflag[i],
            fql[:, i],
            fqi[:, i],
            ftra[:, :, i],
        ) = res[:14]
    return ft, fq, fu, fv, precip, wd, tprime, qprime, cbmf_new, outcape, iflag, fql, fqi, ftra


if HAS_NUMBA:
    _convect_serial = njit(cache=True)(
        _renamed(_convect_columns, "_convect_serial"))
    _convect_parallel = njit(parallel=True, cache=True)(
        _renamed(_convect_columns, "_convect_parallel"))
else:
    _convect_serial = _convect_columns
    _convect_parallel = _convect_columns


def _numpy_vectorized_convect(
    t, q, qs, u, v, p, ph, ND, NL, NTRA, DELT, cbmf, tra, params, cond,
    detrain_condensate=False, lf=333550.0, t_min=233.15, t_max=268.15,
    implicit_closure=False,
):
    """Emanuel convection on every column; ``params`` holds per-column
    arrays (see :func:`per_column`). Uses the parallel variant at or above
    PARALLEL_MIN_COLUMNS columns. Returns the tendencies and diagnostics, then
    the detrained water and ice if ``detrain_condensate``, then the tracer
    tendencies, ``(nlev, NTRA, ncol)``, if there are tracers."""
    if t.shape[1] >= PARALLEL_MIN_COLUMNS:
        kernel = _convect_parallel
    else:
        kernel = _convect_serial
    res = kernel(
        t, q, qs, u, v, p, ph, ND, NL, NTRA, DELT, cbmf, tra,
        params, cond, bool(detrain_condensate), float(lf), float(t_min), float(t_max),
        bool(implicit_closure),
    )
    if res is None:
        return res
    return res[:13 if detrain_condensate else 11] + (res[13:] if NTRA else ())


# Back-compat alias: V3 was promoted to the canonical EmanuelConvectionPython.
EmanuelConvectionPythonV3 = EmanuelConvectionPython
