# climt/_components/cork/common.py
import numpy as np
from sympl import get_constant

from ..._core.backend import prange

# The registry's name for each gas's molar mass. H2O is supplied as specific
# humidity (kg/kg); the other gases come in as mole fractions and are
# multiplied by M_gas / M_dry_air to give mass fractions.
MOLAR_MASS_NAMES = {
    "h2o": "molar_mass_of_water_vapor",
    "co2": "molar_mass_of_carbon_dioxide",
    "o3": "molar_mass_of_ozone",
    "ch4": "molar_mass_of_methane",
    "n2o": "molar_mass_of_nitrous_oxide",
    "o2": "molar_mass_of_oxygen",
}


def molar_mass_ratio(gas):
    """M_gas / M_dry_air, both from the registry (the dry air is the planet's)."""
    if gas not in MOLAR_MASS_NAMES:
        raise KeyError(
            "CORK has no molar mass for gas {!r}; known gases: {}".format(
                gas, sorted(MOLAR_MASS_NAMES)))
    return (get_constant(MOLAR_MASS_NAMES[gas], "g/mol")
            / get_constant("molar_mass_of_dry_air", "g/mol"))


try:
    from numba import njit

    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

    def njit(*args, **kwargs):
        # No-numba fallback. Support both bare ``@njit`` and parametrized
        # ``@njit(parallel=True, ...)`` usage so the pure-Python path imports.
        if len(args) == 1 and callable(args[0]) and not kwargs:
            return args[0]

        def _decorator(func):
            return func

        return _decorator


@njit
def compute_heating_rate(net_flux, p_interface, g, cpd):
    """Compute heating rate (K/s) from net flux divergence.

    Args:
        net_flux: (nlev+1, ncol) upward minus downward flux, W/m^2
        p_interface: (nlev+1, ncol) pressure at interfaces, Pa
        g: gravitational acceleration, m/s^2
        cpd: heat capacity of dry air at constant pressure, J/kg/K

    Returns:
        heating_rate: (nlev, ncol) in K/s
    """
    nlev = net_flux.shape[0] - 1
    ncol = net_flux.shape[1]
    heating_rate = np.zeros((nlev, ncol))
    for i in prange(ncol):
        for k in range(nlev):
            dp = p_interface[k + 1, i] - p_interface[k, i]
            dflux = net_flux[k + 1, i] - net_flux[k, i]
            heating_rate[k, i] = g / cpd * dflux / dp
    return heating_rate


@njit
def compute_column_amount(q, p_interface, g):
    """Compute column amount (kg/m^2) of a gas in each layer.

    Args:
        q: (nlev, ncol) mass mixing ratio, kg/kg
        p_interface: (nlev+1, ncol) pressure at interfaces, Pa
        g: gravitational acceleration, m/s^2

    Returns:
        amount: (nlev, ncol) column amount, kg/m^2
    """
    nlev, ncol = q.shape
    amount = np.zeros((nlev, ncol))
    for i in prange(ncol):
        for k in range(nlev):
            dp = abs(p_interface[k + 1, i] - p_interface[k, i])
            amount[k, i] = q[k, i] * dp / g
    return amount
