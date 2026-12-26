"""Conservation, sensitivity of the cloudy closure, and climt's own levels and step on the stratocumulus case."""
import sys, json
from cloud_column import *
import climt
def climt_grid(nz=25, T=288., g=9.81):
    st=climt.get_grid(nx=1,ny=1,nz=nz,p_surf_in_Pa=1e5); pi_=np.ravel(st['air_pressure_on_interface_levels'].values)
    z=287.*T/g*np.log(pi_[0]/np.maximum(pi_,1.)); return z[z<4500.]
if __name__=='__main__':
    print("conservation, 6 h, no subsidence, no radiation: (change - supplied) in W/m2")
    for s in ('louis','blind','cloudtop','moist'):
        a=run(s,dz=25.,hours=0.,D=0.,radiate=False); b=run(s,dz=25.,hours=6.,D=0.,radiate=False)
        rho=-np.diff(np.append(0,0)) if 0 else None
        pi=(a['p']/p00)**(rd/cp); m=a['p']/(287*a['T']*(1+.608*(a['qt'])))*np.diff(a['zq'])
        dE=(m*cp*pi*(b['thl']-a['thl'])).sum()/21600-20.; dQ=(m*lv*(b['qt']-a['qt'])).sum()/21600-115.
        print(f"  {s:9s} heat {dE:7.3f}  vapour {dQ:7.3f}")
    print("moist closure without the evaporation enhancement")
    for dz,dt in ((10.,30.),(25.,60.),(50.,120.)):
        q=score(run('moist',dz=dz,dt=dt,hours=6.,enhance=False),3.); print(f"  dz {dz:3.0f}: entrainment {q['we']:.2f} mm/s LWP {q['lwp']:.0f} base {q['base']:.0f} inversion {q['zi']:.0f}")
    for nz in (25,50):
        zg=climt_grid(nz); print(f"climt grid nz={nz}: interfaces",np.round(zg[:10]).astype(int))
        for dt in (300.,900.):
            for s in ('louis','blind','cloudtop','moist'):
                r=run(s,zgrid=zg,dt=dt,hours=6.,every=900.); q=score(r,3.)
                print(f"  dt {dt:4.0f} {s:9s} inversion {q['zi']:5.0f}  entrainment {q['we']:5.2f}  LWP {q['lwp']:6.1f}  base {q['base']:5.0f}  thl1 {r['thl'][0]:.2f} q1 {q['q1']:.2f}")
