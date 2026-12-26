from n import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C=dict(louis='#666666',blind='#1f77b4',cloudtop='#e08214',moist='#1b7837'); N=dict(louis='Louis',blind='YSU, cloud ignored',cloudtop='YSU, its cloud-top term',moist='YSU + cloudy buoyancy')
f,ax=plt.subplots(1,3,figsize=(13,4.6))
for s in C:
    k=dict(enhance=False) if s=='moist' else {}
    r=run(s,dz=25.,dt=60.,hours=6.,**k); ax[0].plot(r['qc']*1e3,r['z'],color=C[s],label=N[s])
    for a,g in ((ax[1],GR[1]),(ax[2],GR[2])):
        r=edge(s,4e-6,g,**k); a.plot(r['qt']*1e3,r['z'],color=C[s],marker='.' if g[0]!='50 m' else None)
for a,g in ((ax[1],GR[1]),(ax[2],GR[2])):
    r=edge('blind',4e-6,g,True); a.plot(r['qt']*1e3,r['z'],color=C['blind'],ls=':',label='YSU, rained out, clear-sky radiation')
    r=edge('blind',4e-6,g,'seen'); a.plot(r['qt']*1e3,r['z'],color=C['blind'],ls='--',label='YSU, rained out, diagnosed cloud cools')
    a.set_xlabel('total water (g/kg)'); a.set_ylim(0,1600); a.legend(fontsize=7.5)
ax[0].axhspan(600,840,color='0.9',zorder=0); ax[0].text(.02,615,'observed cloud layer',fontsize=8); ax[0].set_ylim(0,1600); ax[0].set_xlabel('cloud water (g/kg)'); ax[0].set_ylabel('height (m)'); ax[0].legend(fontsize=7.5)
ax[0].set_title('DYCOMS-II RF01 after 6 h, 25 m layers',fontsize=10); ax[1].set_title('Day-side edge at equilibrium, 50 m layers',fontsize=10); ax[2].set_title("The same on climt's 50 levels, 15 min",fontsize=10)
for a in ax: a.spines[['top','right']].set_visible(False)
f.tight_layout(); f.savefig('/Users/joymonteiro/github/climt/debug_data/ysu_prototype/cloud_in_boundary_layer.png',dpi=130)
