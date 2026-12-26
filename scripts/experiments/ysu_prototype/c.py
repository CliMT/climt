"""Checks on the growth test: (1) nonlocal share of the flux, (2) resolution/time step, (3) why gamma_theta changes dry depth."""
from growth_test import *
ep1=rv/rd-1
def depth(r,thr):
    z=r['z']; i=int(np.argmin(abs(z-300))); ex=np.where(r['thv']>r['thv'][i]+thr)[0]; return z[ex[ex>i][0]]
wet=dict(sh=15,lh=150)
for dz,dt in ((25.,60.),(50.,150.),(100.,300.),(200.,900.),(300.,900.)):
    out=[]
    for n,k in (("Louis",dict(scheme="louis",**wet)),("YSU",dict(scheme="y",**wet)),("blind",dict(scheme="y",ep1b=0.,**wet)),("noent",dict(scheme="y",terms=FULL&~ENTRAIN,**wet)),("gq",dict(scheme="y",terms=FULL|G_Q,**wet)),
                ("dryL",dict(scheme="louis",sh=200,lh=0.,q0=0.)),("dryY",dict(scheme="y",sh=200,lh=0.,q0=0.))):
        r=run(dz=dz,dt=dt,**k); zz=lambda a:int(np.argmin(abs(r['z']-a)))
        out.append(f"{n} h {depth(r,.5):.0f}/{r['hd']:.0f} q1 {r['q'][0]*1e3:.2f} th {r['th'][zz(300)]:.2f}")
    print(f"dz {dz:.0f} dt {dt:.0f}: "+" | ".join(out),flush=True)
