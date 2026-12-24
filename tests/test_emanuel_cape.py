"""``atmosphere_convective_available_potential_energy`` of the Emanuel components.

CAPE is the positive area of the parcel the scheme lifts, from cloud base up:
R_d times the sum of max(parcel - environment virtual temperature, 0) dp/p, in
J/kg. The reference here lifts its own parcel: it solves for the temperature
that conserves the moist static energy of air and all its water, saturated over
liquid above freezing and over ice below (Magnus formulas), and shares no code
with the scheme. TOLERANCE leaves room for the scheme's approximations, such as
giving the parcel's condensate the environment's temperature.
"""
from datetime import timedelta

import numpy as np
import pytest
from scipy.optimize import brentq

import climt
from climt._components.emanuel.pure_python import EmanuelConvectionPython as OriginalPort

RD, RV, CPD, CPV, G = 287.0, 461.5, 1004.64, 1846.0, 9.80665
CL = 2500.0        # the scheme's own value for condensate (condensate_heat_capacity)
LV0 = 2.5e6
EPS = RD / RV

NLEV = 40
TOLERANCE = 0.1


def _saturation_specific_humidity(temperature, pressure):
    celsius = temperature - 273.15
    vapour_pressure = 6.112 * np.exp(np.where(
        celsius > 0.0, 17.67 * celsius / (celsius + 243.5), 22.46 * celsius / (celsius + 272.62)))
    return EPS * vapour_pressure / (pressure - (1.0 - EPS) * vapour_pressure)


def _sounding(warm_layer=0.0):
    """One tropical column, pressures in hPa: 300 K at the surface, 6.5 K/km to
    a 200 K stratosphere, 80 % relative humidity falling to 20 % aloft.
    ``warm_layer`` (K) heats 850-700 hPa and leaves its vapour alone, so the
    air at the surface is still the parcel the scheme lifts."""
    interfaces = np.linspace(1013.25, 20.0, NLEV + 1)
    pressure = 0.5 * (interfaces[1:] + interfaces[:-1])
    temperature = np.maximum(300.0 * (pressure / 1013.25) ** (RD * 6.5e-3 / G), 200.0)
    humidity = np.where(pressure > 900.0, 0.8, 0.2 + 0.5 * pressure / 1013.25)
    specific_humidity = humidity * _saturation_specific_humidity(temperature, pressure)
    temperature = temperature + warm_layer * ((pressure < 850.0) & (pressure > 700.0))
    return pressure, interfaces, temperature, np.minimum(specific_humidity, specific_humidity[0])


def _reference_energy(pressure, interfaces, temperature, specific_humidity):
    """Buoyant energy (J/kg) the lowest level's parcel, which keeps all its
    water, gains in each layer above its lifting condensation level."""
    virtual = temperature * (1.0 + specific_humidity / EPS - specific_humidity)
    height = np.zeros(NLEV)
    for k in range(1, NLEV):
        height[k] = height[k - 1] + RD / G * 0.5 * (virtual[k] + virtual[k - 1]) * np.log(
            pressure[k - 1] / pressure[k])
    water = specific_humidity[0]

    def energy(t, vapour, z):
        latent = LV0 - (CL - CPV) * (t - 273.15)
        return (CPD * (1.0 - water) + CL * water) * t + latent * vapour + G * z

    start = energy(temperature[0], water, height[0])
    gained, parcel = np.zeros(NLEV), temperature[0]
    for k in range(1, NLEV):
        def excess(t):
            return energy(t, min(water, _saturation_specific_humidity(t, pressure[k])), height[k]) - start

        parcel = brentq(excess, 50.0, parcel)          # it cools as it rises
        vapour = min(water, _saturation_specific_humidity(parcel, pressure[k]))
        if vapour < water:                   # above the lifting condensation level
            parcel_virtual = parcel * (1.0 + vapour / EPS - water)
            gained[k] = RD * (parcel_virtual - virtual[k]) * (
                interfaces[k] - interfaces[k + 1]) / pressure[k]
    return gained


def _reference_cape(*sounding):
    return np.maximum(_reference_energy(*sounding), 0.0).sum()


def _component_cape(kernel, sounding, mass_flux=0.01):
    """The diagnostic, through ``array_call``. A nonzero mass flux keeps the
    scheme from leaving before it looks at the parcel."""
    pressure, interfaces, temperature, specific_humidity = sounding
    state = {
        "air_temperature": temperature, "specific_humidity": specific_humidity,
        "air_pressure": pressure, "air_pressure_on_interface_levels": interfaces,
        "eastward_wind": np.zeros(NLEV), "northward_wind": np.zeros(NLEV),
    }
    if kernel == "fortran":                  # arrays are (column, level)
        component = climt.EmanuelConvection()
        state = {k: v[np.newaxis, :].copy() for k, v in state.items()}
    else:
        component = OriginalPort() if kernel == "original port" else climt.EmanuelConvectionPython()
        state = {k: v[:, np.newaxis].copy() for k, v in state.items()}
    state["cloud_base_mass_flux"] = np.array([mass_flux])
    if kernel == "jax":
        import jax.numpy as jnp
        state = {k: jnp.asarray(v) for k, v in state.items()}
    _, diagnostics = component.array_call(state, timedelta(minutes=10))
    return float(np.asarray(diagnostics["atmosphere_convective_available_potential_energy"])[0])


KERNELS = [
    pytest.param("fortran", marks=pytest.mark.skipif(
        not climt.has_fortran_extensions(), reason="needs climt-fortran's compiled extensions")),
    "numba", "original port",
    pytest.param("jax", marks=pytest.mark.jax),
]


@pytest.fixture(params=KERNELS)
def kernel(request):
    if request.param == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
    return request.param


def test_cape_is_the_parcels_positive_area(kernel):
    sounding = _sounding()
    reference = _reference_cape(*sounding)
    assert reference > 1000.0
    np.testing.assert_allclose(_component_cape(kernel, sounding), reference, rtol=TOLERANCE)


def test_an_inhibiting_layer_is_not_subtracted_from_cape(kernel):
    """A warm layer that stops the parcel is inhibition, not negative CAPE: the
    buoyancy above it still counts in full."""
    sounding = _sounding(warm_layer=12.0)
    reference = _reference_cape(*sounding)
    gained = _reference_energy(*sounding)
    top = np.flatnonzero(gained > 0.0)[-1]   # above it the parcel only sinks back
    inhibition = -np.minimum(gained[:top], 0.0).sum()
    assert reference > 500.0 and inhibition > 0.3 * reference
    np.testing.assert_allclose(_component_cape(kernel, sounding), reference, rtol=TOLERANCE)


def test_cape_is_zero_where_the_parcel_is_never_buoyant(kernel):
    pressure, interfaces, temperature, specific_humidity = _sounding()
    warmer_aloft = temperature + 15.0 * (pressure < 930.0)
    sounding = pressure, interfaces, warmer_aloft, specific_humidity
    assert _reference_cape(*sounding) == 0.0
    assert _component_cape(kernel, sounding) == 0.0
