"""THROWAWAY spike: the YSU column as a climt Stepper, with the fluxes of LouisDrag, for column runs."""
import numpy as np
from sympl import Stepper, get_constant
from climt import LouisDrag
from ysu_column import *
from growth_test import louis_k

PROFILE = {'air_temperature': 'degK', 'specific_humidity': 'kg/kg', 'eastward_wind': 'm s^-1',
           'northward_wind': 'm s^-1'}
CLD = ('mass_content_of_cloud_liquid_water_in_atmosphere_layer',)


class YSUProto(Stepper):
    input_properties = {
        **{k: {'dims': ['mid_levels', '*'], 'units': v} for k, v in PROFILE.items()},
        **LouisDrag.input_properties,
        'air_pressure_on_interface_levels': {'dims': ['interface_levels', '*'], 'units': 'Pa'},
        'mass_content_of_cloud_liquid_water_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'kg m^-2'},
        'mass_content_of_cloud_ice_in_atmosphere_layer': {'dims': ['mid_levels', '*'], 'units': 'kg m^-2'},
        'air_temperature_tendency_from_longwave': {'dims': ['mid_levels', '*'], 'units': 'degK s^-1'},
    }
    output_properties = {k: {'dims': ['mid_levels', '*'], 'units': v} for k, v in PROFILE.items()}
    diagnostic_properties = {
        'surface_upward_sensible_heat_flux': {'dims': ['*'], 'units': 'W m^-2'},
        'surface_upward_latent_heat_flux': {'dims': ['*'], 'units': 'W m^-2'},
        'surface_downward_eastward_stress': {'dims': ['*'], 'units': 'Pa'},
        'surface_downward_northward_stress': {'dims': ['*'], 'units': 'Pa'},
        'boundary_layer_height': {'dims': ['*'], 'units': 'm'},
    }

    def __init__(self, scheme='ysu', terms=G_THETA | G_Q_THERMAL | ENTRAIN | G_MOM | DSE | CLOUD_TOP,
                 moist_buoyancy=True, louis_free=True, cloud=None, **kw):
        self.scheme, self.terms, self.mb, self.lf, self.cloud = scheme, terms, moist_buoyancy, louis_free, cloud
        self.drag = LouisDrag()
        self.c = [get_constant(n, u) for n, u in (
            ('gravitational_acceleration', 'm s^-2'), ('gas_constant_of_dry_air', 'J/kg/K'),
            ('heat_capacity_of_dry_air_at_constant_pressure', 'J/kg/K'), ('gas_constant_of_vapor_phase', 'J/kg/K'))]
        from climt._core.condensibles import get_condensible_constants
        self.c = [float(x) for x in self.c] + [float(get_condensible_constants().Lv)]
        self.log = {}
        super().__init__(**kw)

    def array_call(self, s, timestep):
        g, rd, cp, rv, lv = self.c
        dt, ep1 = float(timestep.total_seconds()), rv / rd - 1
        d = self.drag.array_call(s)
        cm = np.ravel(d['surface_drag_coefficient_for_momentum_in_air'])[0]
        ch = np.ravel(d['surface_drag_coefficient_for_heat_in_air'])[0]
        t, q, u, v, p = (np.array(s[n][:, 0], float) for n in (
            'air_temperature', 'specific_humidity', 'eastward_wind', 'northward_wind', 'air_pressure'))
        pint = np.array(s['air_pressure_on_interface_levels'][:, 0], float)
        ps, Ts, qs = (float(np.ravel(s[n])[0]) for n in (
            'surface_air_pressure', 'surface_temperature', 'surface_specific_humidity'))
        km = len(t)
        z, zq = np.zeros(km), np.zeros(km + 1)
        tv = t * (1 + ep1 * q)
        for k in range(km):
            z[k] = zq[k] + rd * tv[k] / g * np.log(pint[k] / p[k])
            zq[k + 1] = zq[k] + rd * tv[k] / g * np.log(pint[k] / max(pint[k + 1], 1.0))
        pi = (p / 1e5) ** (rd / cp)
        U = np.sqrt(u[0]**2 + v[0]**2 + 1.0)                 # LouisDrag's gustiness, 1 m/s
        rho = ps / (rd * tv[0])
        gz = g * z / cp
        wth, wq = ch * U * (Ts - t[0] - gz[0]), ch * U * (qs - q[0])
        P = lambda a: np.concatenate([[0.], a])
        kf = louis_k(P(u), P(v), P(t), P(q), P(p), P(pi), P(z), g, ep1)
        drag = rho * cm * U
        h = 0.
        if self.scheme == 'louis':
            E = lambda a: np.concatenate([[0.], a, [0.]])
            pi_ = np.concatenate([[0.], pint])
            f = lambda x, src, dr: k_diffuse(E(x), np.append(kf[:km + 1], 0.), E(p), pi_, E(z), src, dr, g, dt)
            (nt, fh), (nq, fq) = f(t + gz, rho * wth, 0.), f(q, rho * wq, 0.)
            nu, nv = f(u, 0., drag)[0][1:km+1], f(v, 0., drag)[0][1:km+1]
            nt, nq = nt[1:km+1] - gz, nq[1:km+1]
            info = np.zeros(12)
            kh = kf
        else:
            br = g * z[0] * ((t[0] + gz[0]) * (1 + ep1 * q[0]) - Ts * (1 + ep1 * qs)) / (Ts * U * U)
            fm = 0.4 / np.sqrt(cm)
            fh = 0.16 / (ch * fm)
            qc = np.zeros(km)
            if self.cloud:
                w_ = sum(np.array(s[n][:, 0], float) for n in self.input_properties if n.startswith('mass_content'))
                qc = w_ * g / -np.diff(pint)
            hr = np.array(s['air_temperature_tendency_from_longwave'][:, 0], float)
            o, info, fl, kh, kq = ysu_column(
                P(u), P(v), P(t), P(q), P(qc), P(0 * q), P(p), P(pint), P(pi), P(zq), P(z), P(hr), ps,
                np.sqrt(cm) * U, 1e-4, fm, fh, False, wth, wq, U, br, U, g, rd, cp, rv, lv, 0.4, dt, 1.0,
                self.terms, ep1 if self.mb else 0., kf, self.lf)
            nt, nq, nu, nv = (x + dt * o[i, 1:km+1] for i, x in ((0, t), (1, q), (4, u), (5, v)))
            fh, fq, h = fl[0], fl[1], info[0]
        self.log = dict(info=info, fh=np.array(fh[1:km + 1]) * cp, fq=np.array(fq[1:km + 1]) * lv, z=z, zq=zq, kh=kh, qmin=nq.min(),
                        leak=(cp * (nt - t) * -np.diff(pint) / g).sum() / dt - rho * cp * wth)
        o_ = lambda a: a[:, None]
        w = lambda x: np.array([x])
        return ({'surface_upward_sensible_heat_flux': w(rho * cp * wth), 'surface_upward_latent_heat_flux': w(rho * lv * wq),
                 'surface_downward_eastward_stress': w(drag * u[0]), 'surface_downward_northward_stress': w(drag * v[0]),
                 'boundary_layer_height': w(h)},
                {'air_temperature': o_(nt), 'specific_humidity': o_(nq), 'eastward_wind': o_(nu), 'northward_wind': o_(nv)})
