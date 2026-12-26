import sys; a=sys.argv[1]; sys.argv=['o','none']
from o import *
if a=='rf':
    for dz,dt in ((25.,60.),(50.,120.)):
        for s in ('blind','corr0','corr'):
            q=score(run(s,dz=dz,dt=dt,hours=6.,rain='seen',enhance=False),3.); print(f"RF01 dz {dz:.0f} {s}: inversion {q['zi']:.0f} entrainment {q['we']:.2f}",flush=True)
else:
    for s in ('corr0','corr'): show(f"{GR[int(a)][0]} D {sys.argv[0] and 4} {s}",edge(s,4e-6,GR[int(a)],'seen',enhance=False))
