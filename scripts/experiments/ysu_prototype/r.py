import sys; a=sys.argv[1]; sys.argv=['o','none']
from o import *
if a=='rf':
    for dz,dt in ((25.,60.),(50.,120.)):
        for rain in (False,'seen'):
            q=score(run('moist',dz=dz,dt=dt,hours=6.,rain=rain,enhance=False),3.); print(f"RF01 dz {dz:.0f} cloud {'diagnosed' if rain else 'kept'}: inversion {q['zi']:.0f} entrainment {q['we']:.2f}")
    # clear air: entrainment flux ratio and depth against YSU itself, 6 h of growth
    for s in ('blind','moist'):
        r=run(s,dz=50.,dt=120.,hours=6.,qt0=4e-3,qtop=3e-3,D=0.,radiate=False,sh=100.,lh=50.,zi0=600.,jump=2.,ztop=3000.); print('clear growth',s,'h',round(score(r,3.)['zi']),'thl1',round(r['thl'][0],2),'thl mid',round(r['thl'][6],2))
else:
    for D in (3e-6,4e-6,6e-6): show(f"{GR[int(a)][0]} D {D*1e6:.0f} moist, diagnosed cloud",edge('moist',D,GR[int(a)],'seen',enhance=False))
