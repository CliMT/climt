"""SOCRATES RUNES gas metadata and moist-air mass-fraction conversions.

SOCRATES RUNES expects gas abundances as mass fractions of moist air (with
``control%l_mixing_ratio = .false.``), indexed 1..67 excluding ``ip_air = 38``.
Molar masses are copied verbatim from ``gas_list_pcf.F90`` (``molar_weight``,
in g mol^-1).
"""
from __future__ import annotations

from collections.abc import Collection, Sequence
from typing import NamedTuple

import numpy as np


class Gas(NamedTuple):
    """Metadata for a single SOCRATES RUNES gaseous absorber."""

    socrates_id: int
    socrates_name: str
    state_name: str
    molar_mass: float  # g mol^-1
    state_gas: bool


# Raw RUNES gas entries from gas_list_pcf.F90 (IDs 1..67 excluding ip_air = 38)
# and socrates_runes.F90. Tuple layout: (socrates_id, socrates_name, molar_mass).
_RAW_RUNES_GASES: tuple[tuple[int, str, float], ...] = (
    (1, "h2o", 18.0153),
    (2, "co2", 44.0100),
    (3, "o3", 47.9982),
    (4, "n2o", 44.0128),
    (5, "co", 28.0106),
    (6, "ch4", 16.0430),
    (7, "o2", 31.9988),
    (8, "no", 30.0061),
    (9, "so2", 64.0628),
    (10, "no2", 46.0055),
    (11, "nh3", 17.0306),
    (12, "hno3", 63.0129),
    (13, "n2", 28.0134),
    (14, "cfc11", 137.3686),
    (15, "cfc12", 120.9140),
    (16, "cfc113", 187.3765),
    (17, "hcfc22", 86.46892),
    (18, "hfc125", 120.02227),
    (19, "hfc134a", 102.03184),
    (20, "cfc114", 170.921),
    (21, "tio", 63.866),
    (22, "vo", 66.9409),
    (23, "h2", 2.01588),
    (24, "he", 4.002602),
    (25, "ocs", 60.075),
    (26, "na", 22.98976928),
    (27, "k", 39.0983),
    (28, "feh", 56.853),
    (29, "crh", 53.004),
    (30, "li", 6.941),
    (31, "rb", 85.4678),
    (32, "cs", 132.9054519),
    (33, "ph3", 33.99758),
    (34, "c2h2", 26.0373),
    (35, "hcn", 27.0253),
    (36, "h2s", 34.081),
    (37, "ar", 39.948),
    # ID 38 is ip_air (dry air continuum), not a RUNES gas argument.
    (39, "o", 15.9994),
    (40, "n", 14.00674),
    (41, "no3", 63.0128),
    (42, "n2o5", 108.0104),
    (43, "hono", 47.0134),
    (44, "ho2no2", 79.0122),
    (45, "h2o2", 34.0147),
    (46, "c2h6", 30.0690),
    (47, "ch3", 15.0345),
    (48, "h2co", 30.0260),
    (49, "ho2", 33.0067),
    (50, "hdo", 19.0214),
    (51, "hcl", 36.461),
    (52, "hf", 20.00689),
    (53, "cosso", 96.129),
    (54, "tosso", 96.129),
    (55, "yosos", 96.129),
    (56, "ch3cho", 44.0526),
    (57, "ch3ooh", 48.0413),
    (58, "ch3coch3", 58.0791),
    (59, "ch3cocho", 72.0627),
    (60, "chocho", 58.0361),
    (61, "c2h5cho", 58.0791),
    (62, "hoch2cho", 60.0520),
    (63, "c2h5coch3", 72.1057),
    (64, "mvk", 70.0898),
    (65, "macr", 70.0898),
    (66, "pan", 121.0489),
    (67, "ch3ono2", 77.0394),
)

# The 11 core climt state gases with CF/climt state names matching
# climt/_core/initialization.py and RRTMG.
_STATE_GAS_NAMES: dict[int, str] = {
    1: "specific_humidity",
    2: "mole_fraction_of_carbon_dioxide_in_air",
    3: "mole_fraction_of_ozone_in_air",
    4: "mole_fraction_of_nitrous_oxide_in_air",
    6: "mole_fraction_of_methane_in_air",
    7: "mole_fraction_of_oxygen_in_air",
    13: "mole_fraction_of_nitrogen_in_air",
    14: "mole_fraction_of_cfc11_in_air",
    15: "mole_fraction_of_cfc12_in_air",
    17: "mole_fraction_of_cfc22_in_air",
    37: "mole_fraction_of_argon_in_air",
}

# Gases SOCRATES reads only when requested (``trace_gases``) but that climt's
# default state already holds under a name of its own. They keep that name:
# one quantity, one state name. Every other trace gas is named
# ``mole_fraction_of_<socrates_name>_in_air``.
_TRACE_GAS_NAMES: dict[int, str] = {
    23: "mole_fraction_of_hydrogen_in_air",
}


def _build_gas_table() -> dict[int, Gas]:
    table: dict[int, Gas] = {}
    for socrates_id, socrates_name, molar_mass in _RAW_RUNES_GASES:
        if socrates_id in _STATE_GAS_NAMES:
            state_name = _STATE_GAS_NAMES[socrates_id]
            state_gas = True
        else:
            state_name = _TRACE_GAS_NAMES.get(
                socrates_id, f"mole_fraction_of_{socrates_name}_in_air")
            state_gas = False
        table[socrates_id] = Gas(
            socrates_id=socrates_id,
            socrates_name=socrates_name,
            state_name=state_name,
            molar_mass=molar_mass,
            state_gas=state_gas,
        )
    return table


GASES: dict[int, Gas] = _build_gas_table()


def _infer_column_shape(
    q_arr: np.ndarray, state_arrays: dict[str, np.ndarray]
) -> tuple[int, int]:
    if q_arr.ndim == 2:
        return q_arr.shape
    for arr in state_arrays.values():
        arr_np = np.asarray(arr)
        if arr_np.ndim == 2:
            return arr_np.shape
    if q_arr.ndim == 0:
        return (1, 1)
    raise ValueError(
        f"Expected 2-D (n_layer, n_profile) or scalar q, got shape {q_arr.shape}"
    )


def gas_mass_fractions(
    state_arrays: dict[str, np.ndarray],
    gas_ids: Sequence[int],
    trace_gases: Collection[str],
    q: np.ndarray,
    molar_mass_dry: float,
    num_gas_ids: int,
) -> np.ndarray:
    """Convert climt gas inputs to SOCRATES moist-air mass fractions.

    Parameters
    ----------
    state_arrays
        Mapping from climt state quantity name to array of dry-air mole
        fractions (dimensionless) with shape ``(n_layer, n_profile)``.
    gas_ids
        1-based SOCRATES gas identifiers active in the spectral file.
    trace_gases
        SOCRATES names (e.g. ``("so2",)``) of optional non-state trace gases
        enabled by the caller; any non-state gas not in ``trace_gases`` is
        left at zero.
    q
        Specific humidity (kg H2O / kg moist air), shape ``(n_layer, n_profile)``
        or scalar.
    molar_mass_dry
        Molar mass of dry air in g mol^-1 from the active atmospheric profile.
    num_gas_ids
        Leading gas dimension length (``NUM_GAS_IDS`` from the ``_socrates``
        extension).

    Returns
    -------
    ndarray
        Float64 array of shape ``(num_gas_ids, n_layer, n_profile)`` containing
        moist-air mass fractions (kg gas / kg moist air), indexed at
        ``gas_id - 1``.
    """
    q_arr = np.asarray(q, dtype=np.float64)
    n_layer, n_profile = _infer_column_shape(q_arr, state_arrays)
    q_2d = np.broadcast_to(q_arr, (n_layer, n_profile))

    trace_set = set(trace_gases)
    m_dry = float(molar_mass_dry)
    out = np.zeros((num_gas_ids, n_layer, n_profile), dtype=np.float64)

    for gas_id in gas_ids:
        if gas_id not in GASES or not 1 <= gas_id <= num_gas_ids:
            raise ValueError(
                f"Unsupported SOCRATES RUNES gas id {gas_id} "
                f"(valid RUNES ids: 1..67 excluding 38, max {num_gas_ids})."
            )
        gas = GASES[gas_id]
        if gas_id == 1:
            frac = q_2d
        else:
            if not gas.state_gas and gas.socrates_name not in trace_set:
                continue
            vmr = np.broadcast_to(
                np.asarray(state_arrays[gas.state_name], dtype=np.float64),
                (n_layer, n_profile),
            )
            frac = vmr * (gas.molar_mass / m_dry) * (1.0 - q_2d)

        if np.any(frac > 1.0):
            max_val = float(np.max(frac))
            raise ValueError(
                f"Mass fraction of {gas.socrates_name} ({gas.state_name}) "
                f"exceeds 1 (got {max_val:.6g} with molar_mass_of_dry_air="
                f"{m_dry:g} g/mol). Load the appropriate planetary profile with "
                f"load_atmospheric_properties()."
            )

        out[gas_id - 1] = frac

    return out
