import sys; a=sys.argv[1:]; sys.argv=['o','none']
from o import *
if a[0]=='rf01':
    for dz,dt in ((25.,60.),(50.,120.)):
        for s in ('blind','moist'):
            r=run(s,dz=dz,dt=dt,hours=6.,rain='seen',enhance=False); q=score(r,3.); print(f"RF01 diagnosed cloud dz {dz:.0f} {s}: inversion {q['zi']:.0f} entrainment {q['we']:.2f} thl1 {r['thl'][0]:.2f} q1 {q['q1']:.2f} rain {r['rain']:.2f}")
    for s in ('moist',):
        q=score(run(s,dz=25.,hours=6.,enhance=False),3.); print(f"RF01 cloud water kept, unchanged? {q['we']:.2f} {q['lwp']:.0f}")
else:
    D=float(a[1]); 
    for g in GR[int(a[2]):int(a[3])]:
        for s,k in (('blind',{}),('moist',{}),('moist',dict(smooth=True))):
            show(f"diagnosed cloud D {D*1e6:.0f} {g[0]} {s} {'smooth' if k else ''}",edge(s,D,g,'seen',enhance=False,**k))
