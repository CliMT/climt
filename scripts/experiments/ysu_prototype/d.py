"""Flux shares inside YSU, and profiles of the growth test."""
import os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from growth_test import *
ep1=rv/rd-1; wet=dict(sh=15,lh=150); dry=dict(sh=200,lh=0.,q0=0.)
R={n:run(dz=50.,dt=150.,**k) for n,k in {
 "Louis":dict(scheme="louis",**wet),"YSU":dict(scheme="y",**wet),"YSU, vapour not buoyant":dict(scheme="y",ep1b=0.,**wet),
 "YSU, no entrainment flux":dict(scheme="y",terms=FULL&~ENTRAIN,**wet),"YSU + vapour counter-gradient":dict(scheme="y",terms=FULL|G_Q,**wet),
 "dL":dict(scheme="louis",**dry),"dY":dict(scheme="y",**dry)}.items()}
for n in ("YSU + vapour counter-gradient","dY"):
    r=R[n]; i=r['info']; h=i[0]; zi=np.arange(1,len(r['z']))*50.; m=zi<h
    K=r['kh'][1:len(zi)+1]; F0=i[3]*i[5]/6.8            # w'theta'_s = gamma * ws / 6.8
    s=(K*i[3]/h/F0)[m]; print(n,"h %.0f; heat counter-gradient flux / surface heat flux: max %.2f at z/h=%.2f"%(h,s.max(),zi[m][s.argmax()]/h))
    fq=r['flux'][1][1:len(zi)+1]; ft=r['flux'][0][1:len(zi)+1]
    print("   entrainment: heat flux just below top %.1f W/m2, vapour flux %.1f W/m2; we %.4f"%(ft[m][-1]*cp,fq[m][-1]*lv,i[2]))
r=R["YSU"]; fq=r['flux'][1][1:]*lv; print("YSU vapour flux near 0.8h: %.0f W/m2 (surface 150)"%fq[int(.8*r['info'][0]/50)-1])
fig,ax=plt.subplots(1,3,figsize=(12,4.6),sharey=False)
for n in list(R)[:5]:
    ax[0].plot(R[n]['q']*1e3,R[n]['z'],label=n); ax[1].plot(R[n]['th'],R[n]['z'],label=n)
ax[2].plot(R['dL']['th'],R['dL']['z'],label="Louis"); ax[2].plot(R['dY']['th'],R['dY']['z'],label="YSU")
for a,t,x,top in zip(ax,("Ocean: SH 15, LH 150 W m$^{-2}$","Ocean: SH 15, LH 150 W m$^{-2}$","Dry land: SH 200 W m$^{-2}$"),("specific humidity (g kg$^{-1}$)","potential temperature (K)","potential temperature (K)"),(1500,1500,3500)):
    a.set_ylim(0,top); a.set_title(t); a.set_xlabel(x); a.set_ylabel("height (m)"); a.grid(alpha=.3)
ax[1].set_xlim(296.5,302); ax[2].set_xlim(301,310); ax[0].legend(fontsize=7); ax[2].legend(fontsize=8)
fig.suptitle("Boundary layer after 12 h of fixed surface fluxes (50 m layers)"); fig.tight_layout()
o="/Users/joymonteiro/github/climt/debug_data/ysu_prototype"; os.makedirs(o,exist_ok=True); fig.savefig(o+"/growth_profiles.png",dpi=130)
