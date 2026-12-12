"""Cloud cover from the symbolic-regression equation of Grundner et al. (2024).

Grundner, A., Beucler, T., Gentine, P. and Eyring, V. (2024): Data-driven
equation discovery of a cloud cover parameterization. J. Adv. Model. Earth
Syst., 16, e2023MS003763. https://doi.org/10.1029/2023MS003763

The equation (their Eq. 10) was found by symbolic regression on coarse-grained
(about 80 km, 27 layers) ICON storm-resolving DYAMOND output:

    f = I1(RH, T) + I2(dRH/dz) + I3(q_c, q_i)

    I1 = a1 + a2 (RH - RHm) + a3 (T - Tm) + a4/2 (RH - RHm)^2
            + a5/2 (T - Tm)^2 (RH - RHm)
    I2 = a6^3 (dRH/dz + 3 a7 / 2) (dRH/dz)^2
    I3 = -1 / (q_c / a8 + q_i / a9 + eps)

with RHm = 0.6025 and Tm = 257.06 K the training-set means. Cloud cover is
zero where there is no condensate and clip(f, 0, 1) otherwise (their Eq. 6,
written here as a fraction rather than a percentage). In I1, RH is replaced by
max(RH, c1 - c2 (T - Tm)^2), c1 = RHm - a2/a4, c2 = a5/(2 a4), so that cloud
cover never decreases with RH (their Eq. 11).
"""
import warnings

import numpy as np
from sympl import DiagnosticComponent, get_constant


#: Coefficients fitted to DYAMOND (Grundner et al. 2024, Sec. 6), in SI units:
#: a3 in K^-1, a5 in K^-2, a6 in m, a7 in m^-1 (2 km^-1), a8 and a9 in kg/kg
#: (1.1573 and 0.3073 mg/kg).
DYAMOND_COEFFICIENTS = {
    'a1': 0.4435,
    'a2': 1.1593,
    'a3': -0.0145,
    'a4': 4.06,
    'a5': 1.3176e-3,
    'a6': 584.8036,
    'a7': 2.0e-3,
    'a8': 1.1573e-6,
    'a9': 0.3073e-6,
    'eps': 1.06,
    'rh_mean': 0.6025,
    't_mean': 257.06,
}


def grundner_relative_humidity(air_temperature, air_pressure, specific_humidity):
    """Relative humidity with respect to liquid water, as the paper's Eq. 1:
    RH = 0.00263 p q_v exp(17.67 (273.15 - T) / (T - 29.65)), p in Pa, T in K.
    Not clipped: the equation was fitted to this quantity as it is."""
    T = air_temperature
    return 0.00263 * air_pressure * specific_humidity * np.exp(
        17.67 * (273.15 - T) / (T - 29.65))


def height_of_mid_levels(air_temperature, specific_humidity, air_pressure,
                         interface_pressure, Rd, g):
    """Geometric height of the mid-levels above the lowest interface, m, from
    the hypsometric equation with virtual temperature. Level 0 is lowest."""
    virtual_temperature = air_temperature * (1.0 + 0.608 * specific_humidity)
    scale_height = Rd * virtual_temperature / g
    n_layer = air_temperature.shape[0]
    z = np.empty_like(air_temperature)
    z_interface = np.zeros_like(interface_pressure[0])
    for k in range(n_layer):
        z[k] = z_interface + scale_height[k] * np.log(interface_pressure[k] / air_pressure[k])
        if k < n_layer - 1:
            z_interface = z_interface + scale_height[k] * np.log(
                interface_pressure[k] / interface_pressure[k + 1])
    return z


def vertical_derivative(field, z):
    """d(field)/dz along axis 0 on an uneven grid: second-order central
    differences inside, first-order one-sided at the two ends. Exact for a
    quadratic profile at the interior levels. (The paper fits splines and
    differentiates them; climt keeps scipy out of its dependencies.)"""
    derivative = np.empty_like(field)
    h1 = z[1:-1] - z[:-2]
    h2 = z[2:] - z[1:-1]
    derivative[1:-1] = (h1 ** 2 * field[2:] - h2 ** 2 * field[:-2]
                        + (h2 ** 2 - h1 ** 2) * field[1:-1]) / (h1 * h2 * (h1 + h2))
    derivative[0] = (field[1] - field[0]) / (z[1] - z[0])
    derivative[-1] = (field[-1] - field[-2]) / (z[-1] - z[-2])
    return derivative


def grundner_terms(relative_humidity, air_temperature, drh_dz, q_liquid, q_ice,
                   coefficients=DYAMOND_COEFFICIENTS):
    """The three terms I1, I2, I3 of Eq. 10, with Eq. 11 applied in I1."""
    c = coefficients
    c1 = c['rh_mean'] - c['a2'] / c['a4']
    c2 = c['a5'] / (2.0 * c['a4'])
    dT = air_temperature - c['t_mean']
    rh = np.maximum(relative_humidity, c1 - c2 * dT ** 2)
    drh = rh - c['rh_mean']
    I1 = (c['a1'] + c['a2'] * drh + c['a3'] * dT
          + 0.5 * c['a4'] * drh ** 2 + 0.5 * c['a5'] * dT ** 2 * drh)
    I2 = c['a6'] ** 3 * (drh_dz + 1.5 * c['a7']) * drh_dz ** 2
    I3 = -1.0 / (q_liquid / c['a8'] + q_ice / c['a9'] + c['eps'])
    return I1, I2, I3


def grundner_cloud_cover(relative_humidity, air_temperature, drh_dz, q_liquid, q_ice,
                         coefficients=DYAMOND_COEFFICIENTS):
    """Cloud area fraction, 0-1 (Eqs. 6, 10 and 11). Negative condensate,
    which tracer advection can produce, is treated as zero."""
    q_liquid = np.maximum(q_liquid, 0.0)
    q_ice = np.maximum(q_ice, 0.0)
    I1, I2, I3 = grundner_terms(relative_humidity, air_temperature, drh_dz,
                                q_liquid, q_ice, coefficients)
    return np.where(q_liquid + q_ice > 0.0, np.clip(I1 + I2 + I3, 0.0, 1.0), 0.0)


class GrundnerCloudCover(DiagnosticComponent):
    """
    Cloud area fraction from the data-driven equation of Grundner, Beucler,
    Gentine & Eyring (2024, JAMES), discovered by symbolic regression on
    storm-resolving ICON output and as accurate there as a neural network
    (R^2 = 0.94) with ten fitted parameters.

    It needs grid-mean cloud liquid and ice mixing ratios, so it pairs with a
    prognostic condensate scheme such as ``SundqvistCondensation(output_cloud_fraction=False)``
    (with ``cloud_liquid_water_mixing_ratio`` and ``cloud_ice_mixing_ratio``
    registered as tracers when running GFS) or user-supplied condensate, and
    ``InCloudWaterPath`` to provide in-cloud liquid/ice water paths to RRTMG.
    It writes only the cloud fraction, so radiation still takes its water
    paths from another component.

    If both ``cloud_liquid_water_mixing_ratio`` and ``cloud_ice_mixing_ratio``
    are everywhere non-positive for two or more consecutive calls (avoiding a
    false alarm on a cold start at call 1), a ``UserWarning`` is emitted once.

    The default coefficients are the paper's DYAMOND fit, at about 80 km
    resolution on 27 layers below 21 km. The paper also retuned them to ERA5
    but prints only ratios to the DYAMOND values, so no ERA5 set is shipped;
    pass ``coefficients`` to use another set. On coarser grids (T42 is about
    280 km) the equation is used outside the range it was fitted on.
    """

    input_properties = {
        'air_temperature': {'dims': ['mid_levels', '*'], 'units': 'degK'},
        'specific_humidity': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa'},
        'air_pressure_on_interface_levels': {'dims': ['interface_levels', '*'], 'units': 'Pa'},
        'cloud_liquid_water_mixing_ratio': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
        'cloud_ice_mixing_ratio': {'dims': ['mid_levels', '*'], 'units': 'kg/kg'},
    }

    diagnostic_properties = {
        'cloud_area_fraction_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'dimensionless'},
    }

    def __init__(self, coefficients=None, **kwargs):
        """
        Args:
            coefficients: dict overriding any of DYAMOND_COEFFICIENTS (SI units:
                a6 in m, a7 in m^-1, a8 and a9 in kg/kg).
        """
        self.coefficients = dict(DYAMOND_COEFFICIENTS)
        if coefficients is not None:
            unknown = set(coefficients) - set(DYAMOND_COEFFICIENTS)
            if unknown:
                raise ValueError('Unknown coefficients: {}'.format(sorted(unknown)))
            self.coefficients.update(coefficients)
        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._g = get_constant('gravitational_acceleration', 'm/s^2')
        self._zero_condensate_calls = 0
        self._warned_zero_condensate = False
        super(GrundnerCloudCover, self).__init__(**kwargs)

    def array_call(self, state):
        T = np.asarray(state['air_temperature'], dtype=np.float64)
        q = np.asarray(state['specific_humidity'], dtype=np.float64)
        p = np.asarray(state['air_pressure'], dtype=np.float64)
        p_int = np.asarray(state['air_pressure_on_interface_levels'], dtype=np.float64)
        q_liquid = np.asarray(state['cloud_liquid_water_mixing_ratio'], dtype=np.float64)
        q_ice = np.asarray(state['cloud_ice_mixing_ratio'], dtype=np.float64)
        if np.all(q_liquid <= 0.0) and np.all(q_ice <= 0.0):
            self._zero_condensate_calls += 1
            if self._zero_condensate_calls >= 2 and not self._warned_zero_condensate:
                warnings.warn(
                    "GrundnerCloudCover received all-zero condensate on consecutive calls; "
                    "no component appears to be producing 'cloud_liquid_water_mixing_ratio' "
                    "or 'cloud_ice_mixing_ratio', so cloud cover will remain zero.",
                    UserWarning,
                    stacklevel=2,
                )
                self._warned_zero_condensate = True
        else:
            self._zero_condensate_calls = 0
        z = height_of_mid_levels(T, q, p, p_int, self._Rd, self._g)
        rh = grundner_relative_humidity(T, p, q)
        cloud = grundner_cloud_cover(
            rh, T, vertical_derivative(rh, z),
            q_liquid, q_ice,
            self.coefficients)
        return {'cloud_area_fraction_in_atmosphere_layer': cloud}
