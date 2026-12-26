"""THROWAWAY spike: TRAPPIST-1e day-side ocean column (CORK, Emanuel, Huang, SimCloud) with Louis or YSU variants.
Usage: scm.py VARIANT --sst 290 --wind 5 --days 60 [--dt 10] [--nz 25] [--slab]"""
import argparse, json, sys, os
from datetime import timedelta
import numpy as np
from sympl import AdamsBashforth, UpdateFrequencyWrapper, TimeDifferencingWrapper
import climt
from climt import CodronOcean, CoupledSurface, Surface, get_grid, StableBoundaryLayer
from examples.aquaplanet import planets as P
from proto import *

D = G_THETA | G_Q_THERMAL | ENTRAIN | G_MOM | DSE | CLOUD_TOP
V = {'stable_bl': None, 'louis': dict(scheme='louis'), 'ysu': {}, 'blind': dict(moist_buoyancy=False),
     'no_gth': dict(terms=D & ~G_THETA), 'gq': dict(terms=D | G_Q), 'no_ent': dict(terms=D & ~ENTRAIN),
     'theta': dict(terms=D & ~DSE), 'cloud': dict(cloud=True), 'ysu_free': dict(louis_free=False)}


def main(a):
    p = P.activate('trappist1e', radiation='cork')
    phys = P.make_physics(p, radiation='cork')
    dt = timedelta(minutes=a.dt)
    bl = StableBoundaryLayer() if a.variant == 'stable_bl' else YSUProto(**V[a.variant])
    phys[-1] = TimeDifferencingWrapper(bl)
    steppers = [c._implicit for c in phys if isinstance(c, TimeDifferencingWrapper)]
    ab = AdamsBashforth(*[c for c in phys if not isinstance(c, TimeDifferencingWrapper)])
    ocean = CodronOcean(mixed_layer_depth=(a.depth if a.slab else 1e8), ekman=False, gent_mcwilliams=False,
                        diffusion=False, convective_adjustment=False, minimum_temperature=p.floor)
    surf = CoupledSurface([Surface(ocean, where='sea', fluxes='state', interval=timedelta(hours=1))])
    grid = get_grid(nx=1, ny=1, nz=a.nz, p_surf_in_Pa=p.surface_pressure)
    st = P.make_state(p, grid, phys[:-1] + [TimeDifferencingWrapper(StableBoundaryLayer())], surf)
    for n in ('surface_temperature', 'deep_ocean_temperature'):
        if n in st: st[n].values[...] = a.sst
    for n in ('air_temperature_tendency_from_longwave', 'mass_content_of_cloud_liquid_water_in_atmosphere_layer',
              'mass_content_of_cloud_ice_in_atmosphere_layer'):
        if n not in st:
            st[n] = st['air_temperature'] * 0; st[n].attrs['units'] = 'degK s^-1' if 'tend' in n else 'kg m^-2'
    st['eastward_wind'].values[...] = a.wind
    st['solar_zenith_angle'].values[...] = np.radians(60.)
    st['flux_adjustment_for_earth_sun_distance'].values[...] = a.sun
    st.update(surf.prime(st, recompute=True))
    n = int(timedelta(days=a.days) / dt); avg = int(timedelta(days=a.avg) / dt)
    acc, cnt, qmin = {}, 0, 0.
    import time; t0 = None
    for i in range(n):
        if i == 20: t0 = time.time()
        d, new = ab(st, dt); st.update(new); st.update(d)
        for c in steppers:
            d, new = c(st, dt); st.update(new); st.update(d)
        st['time'] += dt
        st.update(surf(st))
        T_ = st['air_temperature'].values; T_[st['air_pressure'].values > 1.5e4] -= a.cool * a.dt / 1440   # heat the circulation exports
        st['eastward_wind'].values[...] = a.wind; st['northward_wind'].values[...] = 0.
        v = lambda k: np.ravel(st[k].values).astype(float)
        qmin = min(qmin, v('specific_humidity').min())
        if i >= n - avg:
            r = dict(Ts=v('surface_temperature'), T=v('air_temperature'), q=v('specific_humidity'), p=v('air_pressure'),
                     SH=v('surface_upward_sensible_heat_flux'), LH=v('surface_upward_latent_heat_flux'),
                     olr=v('upwelling_longwave_flux_in_air')[-1:], cld=v('cloud_area_fraction_in_atmosphere_layer'),
                     Pc=v('convective_precipitation_rate'), Pls=v('stratiform_precipitation_rate') * 8.64e7)
            if a.variant != 'stable_bl':
                l = bl.log
                r.update(h=l['info'][:1], kpbl=l['info'][1:2], gth=l['info'][3:4], gq=l['info'][4:5]*1e3, we=l['info'][2:3],
                         fh=l['fh'], fq=l['fq'], leak=np.array([l['leak']]), z=l['z'])
            for k, x in r.items(): acc[k] = acc.get(k, 0) + x
            acc.setdefault('_h', []).append(float(r.get('h', [0])[0])); cnt += 1
        if a.verbose and i % (n // 10) == 0:
            print(i * a.dt / 1440, v('surface_temperature'), v('surface_upward_latent_heat_flux'), v('upwelling_longwave_flux_in_air')[-1], flush=True)
    ms = 1e3 * (time.time() - t0) / max(n - 20, 1)
    hs = acc.pop('_h')
    m = {k: (x / cnt).tolist() for k, x in acc.items()}
    m.update(qmin=qmin, hstd=float(np.std(hs)))
    name = f"{a.variant}_sst{a.sst:g}_w{a.wind:g}_nz{a.nz}_dt{a.dt:g}{'_slab' if a.slab else ''}{a.tag}"
    os.makedirs(a.out, exist_ok=True)
    json.dump(m, open(f'{a.out}/{name}.json', 'w'))
    s = lambda k: m[k][0] if k in m else float('nan')
    pr, q, T = np.array(m['p']), np.array(m['q']) * 1e3, np.array(m['T'])
    j = lambda x: int(np.argmin(abs(pr - x * 100)))
    print(f"{name:42s} Ts {s('Ts'):.2f} SH {s('SH'):6.1f} LH {s('LH'):6.1f} OLR {s('olr'):.1f} T1 {T[0]:.2f} q1 {q[0]:.2f} q925 {q[j(925)]:.2f} "
          f"q850 {q[j(850)]:.2f} q700 {q[j(700)]:.2f} T850 {T[j(850)]:.2f} T500 {T[j(500)]:.2f} h {s('h'):.0f}±{m['hstd']:.0f} Pc {s('Pc'):.2f} Pls {s('Pls'):.2f} "
          f"gth {s('gth'):.2f} gq {s('gq'):.2f} we {s('we'):.3f} leak {s('leak'):.2f} qmin {qmin:.1e} [{ms:.1f} ms/step]", flush=True)


if __name__ == '__main__':
    b = argparse.ArgumentParser(); b.add_argument('variant', choices=list(V))
    b.add_argument('--sst', type=float, default=290.); b.add_argument('--wind', type=float, default=5.)
    b.add_argument('--days', type=float, default=60); b.add_argument('--avg', type=float, default=20)
    b.add_argument('--dt', type=float, default=10); b.add_argument('--nz', type=int, default=25)
    b.add_argument('--sun', type=float, default=1.0); b.add_argument('--depth', type=float, default=2.)
    b.add_argument('--cool', type=float, default=1.5)
    b.add_argument('--slab', action='store_true'); b.add_argument('--verbose', action='store_true')
    b.add_argument('--out', default='/Users/joymonteiro/github/climt/debug_data/ysu_prototype'); b.add_argument('--tag', default='')
    main(b.parse_args())
