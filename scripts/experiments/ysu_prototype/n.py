"""Day-side edge: 290 K sea, 5 m/s, sinking dry air, bulk surface fluxes, to equilibrium (12 days, last 3 averaged)."""
from cloud_column import *; from m import climt_grid
import sys, json
def edge(s,D,grid,rain=False,hours=288.,**k):
    kw=dict(dz=grid[1],dt=grid[2],ztop=3000.) if grid[1] else dict(zgrid=climt_grid(grid[3]),dt=grid[2])
    kw.update(k)
    return run(s,hours=hours,D=D,sst=290.,speed=5.,cd=1.3e-3,thl0=287.,zi0=800.,qt0=8e-3,qtop=2e-3,ps=1e5,g=9.12,rain=rain,every=3600.,edge=(294.,4.5e-3,1.5),drizzle=5e-4,**kw)
GR=(('25 m',25.,120.,0),('50 m',50.,300.,0),('climt 50 lev',None,900.,50),('climt 25 lev',None,900.,25))
if __name__=='__main__':
    for D in (3e-6,4e-6,6e-6):
        for gr in GR:
            if gr[0]=='25 m' and D!=4e-6: continue
            for s,rain,k in (('louis',True,{}),('blind',True,{}),('louis',False,{}),('blind',False,{}),('cloudtop',False,{}),('moist',False,dict(enhance=False))):
                r=edge(s,D,gr,rain,**k); q=score(r,72.); H=r['hist'][-72:]
                print(f"D {D*1e6:.0f}e-6 {gr[0]:13s} {s+(' rained out' if rain else ''):17s} inversion {H[:,1].mean():5.0f}±{H[:,1].std():3.0f}  LWP {q['lwp']:6.1f}±{H[:,2].std():4.0f}  base {q['base']:5.0f}  q1 {q['q1']:5.2f}  thl1 {r['thl'][0]:6.2f}  SH {H[:,6].mean():5.1f} LH {H[:,7].mean():6.1f}  rain {r['rain']:.2f} mm/d",flush=True)
