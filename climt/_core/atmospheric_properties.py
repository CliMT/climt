"""Multi-planet atmospheric properties via TOML profiles.

Loads named or custom atmospheric profiles that set sympl constants
for gravitational acceleration, molar masses, heat capacities, etc.
Supports snapshot/restore so users can switch between planets in a
single session.
"""
import math
import os

from sympl import DataArray, get_constant, set_condensible_name, set_constant

from .exceptions import ConstantNotFoundError

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:
    import tomli as tomllib  # fallback for 3.10

# Path to built-in profile directory
_BUILTIN_DIR = os.path.join(
    os.path.dirname(os.path.dirname(__file__)),
    "_data",
    "atmospheric_properties",
)

# Snapshot stack (list of dicts). Each entry is a dict of
# {constant_name: (value, units)} captured before a profile was loaded.
_snapshot_stack = []
_condensible_stack = []  # parallel to _snapshot_stack; tracks species before each load
_composition_stack = []  # parallel to _snapshot_stack; tracks [composition] before each load
_orbit_stack = []  # parallel to _snapshot_stack; tracks [orbit] state before each load
_profile_stack = []  # parallel to _snapshot_stack; tracks the profile's name and path before each load

_active_profile = {"name": None, "path": None}
_active_condensible = {"species": "water", "svp_formula": 0}
_active_composition = {}
_active_orbit = {"defined": True, "synchronous": False}

# Of the dry air, so a planet's own. Earth's are the defaults, but no other planet's.
_TRANSPORT_PROPERTIES = (
    ("dynamic_viscosity_of_dry_air", "Pa s"),
    ("thermal_conductivity_of_dry_air", "W/m/degK"),
    ("diffusion_volume_of_dry_air", "cm^3/mol"),
)

# What every planet has. A profile must state all of it: a constant left out would keep the
# value of the planet loaded before.
_REQUIRED_CONSTANTS = (
    "gravitational_acceleration",
    "planetary_radius",
    "planetary_rotation_rate",  # or synchronous_rotation = true in [orbit]
    "molar_mass_of_dry_air",
    "gas_constant_of_dry_air",
    "heat_capacity_of_dry_air_at_constant_pressure",
    "reference_air_pressure",
    "reference_air_temperature",
)

_ORBIT_CONSTANTS = (
    "orbital_period",
    "obliquity",
    "eccentricity",
    "longitude_of_perihelion",
    "solar_longitude_at_epoch",
    "subsolar_longitude_at_epoch",
)


def _resolve_profile_path(name_or_path):
    """Return the TOML file path for a profile name or file path."""
    if os.path.isfile(name_or_path):
        return name_or_path
    builtin = os.path.join(_BUILTIN_DIR, f"{name_or_path}.toml")
    if os.path.isfile(builtin):
        return builtin
    raise FileNotFoundError(
        f"Atmospheric profile '{name_or_path}' not found. "
        f"Looked for file '{name_or_path}' and built-in '{builtin}'."
    )


def _parse_toml_from_dict(data):
    """Extract sympl constants from a parsed TOML dict."""
    constants = {}
    for section_name, section in data.items():
        if section_name == "composition":
            continue
        if isinstance(section, dict):
            for key, val in section.items():
                if isinstance(val, dict) and "value" in val and "units" in val:
                    constants[key] = (val["value"], val["units"])
    return constants


def _known_composition_keys():
    """Every registered gas quantity name accepted in a profile's [composition]."""
    from .initialization import default_values, init_diagnostics
    from .._components.socrates._gases import GASES

    keys = {k for k in default_values if k.startswith("mole_fraction_of_")}
    for diag in init_diagnostics:
        for k in diag.diagnostic_properties:
            if k.startswith("mole_fraction_of_"):
                keys.add(k)
    for gas in GASES.values():
        if gas.state_name.startswith("mole_fraction_of_"):
            keys.add(gas.state_name)
    return keys


def _parse_composition(raw, path):
    """Validate and extract plain dry-air mole fractions from [composition]."""
    section = raw.get("composition")
    if section is None:
        return {}
    if not isinstance(section, dict):
        raise ValueError(f"{path}: [composition] must be a table of gas mole fractions")
    known = _known_composition_keys()
    composition = {}
    for key, val in section.items():
        if key not in known:
            raise ValueError(
                f"{path}: unknown [composition] key {key!r}; must be a registered "
                "gas quantity (a mole_fraction_of_*_in_air entry in climt's "
                "default_values or SOCRATES's trace gases)."
            )
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            raise ValueError(
                f"{path}: [composition] {key!r} must be a plain number "
                f"(dry-air mole fraction, not a {{value, units}} table), got {val!r}"
            )
        composition[key] = float(val)
    return composition


def _check_seconds_per_day(raw):
    """Refuse seconds_per_day in any section of a profile."""
    for key, val in raw.items():
        if key == "seconds_per_day" or (
            isinstance(val, dict) and "seconds_per_day" in val
        ):
            raise ValueError(
                "seconds_per_day is a unit conversion (86400 s), "
                "not a planet's day; use climt.planet_day()"
            )


def _parse_orbit(raw, constants, path):
    """Validate [orbit] and return (defined, synchronous, sync_omega)."""
    if "orbit" not in raw:
        return False, False, None
    section = raw["orbit"]
    if not isinstance(section, dict):
        raise ValueError(f"{path}: [orbit] must be a table of orbital constants")
    synchronous = section.get("synchronous_rotation", False)
    if not isinstance(synchronous, bool):
        raise ValueError(
            f"{path}: [orbit] synchronous_rotation must be a boolean, "
            f"got {synchronous!r}"
        )
    missing = [name for name in _ORBIT_CONSTANTS if name not in section]
    if missing:
        raise ValueError(
            f"{path}: [orbit] is missing required constant(s): {', '.join(missing)}"
        )
    if synchronous and "planetary_rotation_rate" in constants:
        raise ValueError(
            f"{path}: synchronous_rotation = true derives "
            "planetary_rotation_rate from orbital_period; "
            "do not also state planetary_rotation_rate"
        )
    period, period_units = constants["orbital_period"]
    if (
        isinstance(period, bool)
        or not isinstance(period, (int, float))
        or not math.isfinite(period)
        or period <= 0.0
    ):
        raise ValueError(
            f"{path}: [orbit] orbital_period must be a finite positive number, "
            f"got {period!r}"
        )
    try:
        period_s = float(
            DataArray(period, attrs={"units": period_units}).to_units("s").values.item()
        )
    except Exception as exc:
        raise ValueError(
            f"{path}: [orbit] orbital_period units {period_units!r} cannot be "
            f"converted to 's': {exc}"
        ) from exc
    if not math.isfinite(period_s) or period_s <= 0.0:
        raise ValueError(
            f"{path}: [orbit] orbital_period must convert to a finite positive "
            f"number of seconds, got {period_s!r}"
        )
    sync_omega = 2.0 * math.pi / period_s if synchronous else None
    return True, synchronous, sync_omega


def _parse_toml(path):
    """Parse a TOML profile and return a flat dict of {name: (value, units)}."""
    with open(path, "rb") as f:
        data = tomllib.load(f)
    return _parse_toml_from_dict(data)


def _check_complete(constants, synchronous, path):
    """Refuse a profile that leaves out a constant of _REQUIRED_CONSTANTS."""
    missing = [name for name in _REQUIRED_CONSTANTS if name not in constants
               and not (synchronous and name == "planetary_rotation_rate")]
    if missing:
        raise ValueError(
            f"{path}: a profile must state every constant that all planets have, or it would keep "
            f"that of the planet loaded before. Missing: {', '.join(missing)}. State each as "
            "name = { value = ..., units = ... }; synchronous_rotation = true in [orbit] stands "
            "for planetary_rotation_rate.")


def _withhold_missing_transport_properties(constants):
    """Mark as missing (NaN) what a profile does not say about its air's viscosity,
    conductivity and diffusion volume: the values in the registry are those of the
    air loaded before, or Earth's."""
    for name, units in _TRANSPORT_PROPERTIES:
        constants.setdefault(name, (math.nan, units))


def dry_air_transport_properties():
    """(dynamic viscosity in Pa s, thermal conductivity in W/m/K, Fuller's diffusion
    volume in cm^3/mol) of the active planet's dry air. Raises ConstantNotFoundError
    if its profile lacks one: another planet's would be wrong without a sign."""
    values = []
    for name, units in _TRANSPORT_PROPERTIES:
        value = float(get_constant_checked(name, units))
        if math.isnan(value):
            raise ConstantNotFoundError(name, profile_name=_active_profile["name"],
                                        profile_path=_active_profile["path"])
        values.append(value)
    return tuple(values)


def reference_air():
    """(pressure in Pa, temperature in K) of the air at the ground of the active planet."""
    return (float(get_constant_checked("reference_air_pressure", "Pa")),
            float(get_constant_checked("reference_air_temperature", "degK")))


def _snapshot_constants(keys):
    """Capture current values of the given constants from sympl."""
    snap = {}
    for key, (_, units) in keys.items():
        try:
            snap[key] = (get_constant(key, units), units)
        except (KeyError, ValueError):
            # Constant didn't exist before — record as absent
            snap[key] = None
    return snap


def load_atmospheric_properties(name_or_path):
    """Load an atmospheric profile and set sympl constants accordingly.

    Takes a snapshot of the current constants before applying changes,
    so that reset_atmospheric_properties() can restore them.

    Args:
        name_or_path: Built-in profile name (e.g., "earth", "mars",
            "hot_jupiter") or path to a custom .toml file.

    Raises:
        ValueError: If the profile leaves out a constant that every planet
            has (gravity, radius, rotation rate, the dry air's molar mass, gas
            constant and heat capacity, and the reference air pressure and
            temperature). No constant is changed then.
    """
    path = _resolve_profile_path(name_or_path)
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    from .condensibles import check_legacy_names, derive_condensible_constants

    check_legacy_names(raw, path)
    _check_seconds_per_day(raw)
    composition = _parse_composition(raw, path)
    constants = _parse_toml_from_dict(raw)
    orbit_defined, synchronous, sync_omega = _parse_orbit(raw, constants, path)
    # Named as sympl names it; a profile that names none has water.
    species = raw.get("condensible", {}).get("species", "water")

    # Quantities the profile leaves out but its measured values determine
    # (gas constant from molar mass, reference temperatures...).
    derived, svp_formula = derive_condensible_constants(raw, constants, species)
    constants.update(derived)
    _check_complete(constants, synchronous, path)
    _withhold_missing_transport_properties(constants)

    # Snapshot current state before overwriting (include Ω when derived from orbit).
    snap_keys = dict(constants)
    if synchronous:
        snap_keys["planetary_rotation_rate"] = (None, "s^-1")
    _snapshot_stack.append(_snapshot_constants(snap_keys))
    _condensible_stack.append(dict(_active_condensible))
    _composition_stack.append(dict(_active_composition))
    _orbit_stack.append(dict(_active_orbit))
    _profile_stack.append(dict(_active_profile))

    _active_profile["name"] = os.path.splitext(os.path.basename(path))[0]
    _active_profile["path"] = path
    _active_condensible["species"] = species
    _active_condensible["svp_formula"] = svp_formula
    _active_composition.clear()
    _active_composition.update(composition)
    _active_orbit["defined"] = orbit_defined
    _active_orbit["synchronous"] = synchronous

    # Apply new constants, derive synchronous Ω, then point sympl's *_phase aliases at the species.
    for key, (value, units) in constants.items():
        set_constant(key, value, units)
    if sync_omega is not None:
        set_constant("planetary_rotation_rate", sync_omega, "s^-1")
    set_condensible_name(species)


def reset_atmospheric_properties():
    """Restore constants to the state before the last load_atmospheric_properties call.

    Raises:
        RuntimeError: If no profile has been loaded (nothing to reset).
    """
    if not _snapshot_stack:
        raise RuntimeError(
            "No atmospheric profile snapshot to restore. "
            "Call load_atmospheric_properties() first."
        )
    snap = _snapshot_stack.pop()
    for key, val in snap.items():
        if val is not None:
            value, units = val
            set_constant(key, value, units)
    _active_profile.update(_profile_stack.pop())
    _active_condensible.update(_condensible_stack.pop())
    _active_composition.clear()
    _active_composition.update(_composition_stack.pop())
    _active_orbit.update(_orbit_stack.pop())
    set_condensible_name(_active_condensible["species"])


def active_orbit_defined() -> bool:
    """Return True when an orbit is defined (Earth default or active [orbit])."""
    return _active_orbit["defined"]


def active_rotation_is_synchronous() -> bool:
    """Return True when the active profile sets synchronous_rotation = true."""
    return _active_orbit["synchronous"]


def active_composition() -> dict[str, float]:
    """Return the active profile's [composition] gas mole fractions (empty if none)."""
    return dict(_active_composition)


def get_active_condensible() -> str:
    """The active condensible, named as sympl names it (e.g. 'methane')."""
    return _active_condensible["species"]


def get_active_svp_formula() -> int:
    """Return the saturation vapour pressure formula id of the loaded condensible."""
    return _active_condensible["svp_formula"]


def get_constant_checked(name, units):
    """Wrapper around sympl's get_constant that raises ConstantNotFoundError
    with a helpful message when the constant is missing from the active profile."""
    try:
        return get_constant(name, units)
    except (KeyError, ValueError) as exc:
        raise ConstantNotFoundError(
            name,
            profile_name=_active_profile["name"],
            profile_path=_active_profile["path"],
        ) from exc
