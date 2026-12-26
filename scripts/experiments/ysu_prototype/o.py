from n import *
import sys
def show(tag,r):
    q=score(r,72.); H=r['hist'][-72:]
    print(f"{tag:52s} inversion {H[:,1].mean():5.0f}  LWP {q['lwp']:6.1f}  base {q['base']:5.0f}  q1 {q['q1']:5.2f}  thl1 {r['thl'][0]:6.2f}  SH {H[:,6].mean():5.1f} LH {H[:,7].mean():5.1f}  rain {r['rain']:.2f}",flush=True)
j=sys.argv[1]
if j=='seen':
    for g in (GR[1],GR[2]):
        for s in ('louis','blind'): show(f"rained out, radiation sees it: {s} {g[0]}",edge(s,4e-6,g,'seen'))
if j=='step':
    for dt in (60.,300.):
        for s in ('cloudtop','moist'): show(f"climt 50 lev, dt {dt:.0f}: {s}",edge(s,4e-6,('',None,dt,50),hours=240.,**(dict(enhance=False) if s=='moist' else {})))
if j=='start':
    for s in ('blind','cloudtop','moist'):
        for q0 in (6e-3,9.5e-3):
            k=dict(enhance=False) if s=='moist' else {}
            show(f"start with {q0*1e3:.1f} g/kg, 50 m: {s}",run(s,hours=288.,D=4e-6,dz=50.,dt=300.,ztop=3000.,sst=290.,speed=5.,cd=1.3e-3,thl0=287.,zi0=800.,qt0=q0,qtop=2e-3,ps=1e5,g=9.12,every=3600.,edge=(294.,4.5e-3,1.5),drizzle=5e-4,**k))
if j=='grid':
    for s in ('cloudtop','moist'):
        for dz in (100.,150.): show(f"uniform {dz:.0f} m, dt 300: {s}",edge(s,4e-6,('',dz,300.,0),**(dict(enhance=False) if s=='moist' else {})))
