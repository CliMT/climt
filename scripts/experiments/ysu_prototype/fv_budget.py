"""Boundary-layer fluxes given to climt-fv as `Sources` (mass, water, momentum, energy through interfaces) against the usual
way (tendencies of T, q, u with one heat capacity). One hydrostatic column, fluxes of a 1 km mixed layer. Reads climt-fv
from the checkout on PYTHONPATH; changes nothing there."""
import numpy as np
from climt_fv.planet import Planet
from climt_fv.dycore.config import DycoreConfig
from climt_fv.dycore.cases.slice import _resting, _shares
from climt_fv.dycore.sources import Sources
from climt_fv.dycore.budgets import totals
from climt_fv.dycore.model import step
from climt_fv.dycore.thermo import enthalpies, sigma, pressure_temperature
pl=Planet.earth(); nz=30
cfg=DycoreConfig((nz,1,4),1e5,hydrostatic=True)
pi=np.linspace(6e4,1e5,nz+1); p=.5*(pi[1:]+pi[:-1])
z=pl.r_dry*285/pl.g0*np.log(1e5/p); T=288-pl.g0/pl.cp_dry*np.minimum(z,1000)-.0055*np.maximum(z-1000,0)
q=np.where(z<1000,8e-3,3e-3)
def test(U,SH,LH,Ts=290.,h=1000.):
    c=lambda a:a[:,None,None]
    _,_,col,st=_resting(cfg,pl,c(pi),c(T),_shares(pi),wind=U,water=(c(q),))
    wind=U*np.minimum(1,.6+.4*z/h); st=st._replace(wind=(c(wind)+0*st.mass,))
    zi=np.asarray(st.z)[:,0,0]; x=np.clip(zi/h,0,1)          # interfaces, top first
    Lv=pl.latent_ref+(pl.cp_vap-pl.cp_cond)*(Ts-pl.t_ref)
    J=LH/Lv*(1-x)*(zi<h); S=SH*(1-1.2*x)*(zi<h); tau0=1.2*1.3e-3*wind[-1]*U*.8; M=-tau0*(1-x)*(zi<h)   # upward fluxes
    Ti=np.interp(zi[::-1],z[::-1],T[::-1])[::-1]; ui=np.interp(zi[::-1],z[::-1],wind[::-1])[::-1]
    hd,hv,_=enthalpies(Ti,pl); E=S+J*(hv-hd)+M*ui            # vapour up, dry air down, no net mass inside
    E[-1]=SH+J[-1]*(enthalpies(Ts,pl)[1]+pl.g0*zi[-1]); mass=np.zeros(nz); mass[-1]=J[-1]
    div=lambda F:F[1:]-F[:-1]                                # what arrives in a layer, W/m2
    full=lambda a:c(a)+0*st.mass
    supplied=E[-1]; m=np.asarray(st.mass)[:,0,0]
    E0=float(totals(st,cfg,pl,col).energy); out={}
    for dt in (900.,90.):
        src=Sources(full(mass),(full(div(J)),),(full(div(M)),),full(div(E)),0*st.mass)
        new,_=step(st,cfg,pl,col,dt,src); out[f'climt-fv, step {dt:.0f} s']=(float(totals(new,cfg,pl,col).energy)-E0)/dt-supplied
    base,_=step(st,cfg,pl,col,1e-9,None)
    def usual(dt,friction=False):
        _,T0=pressure_temperature(st.mass,st.entropy,st.water,st.z[:-1]-st.z[1:],pl); T0=T0[:,0,0]
        un=wind+dt*div(M)/m; heat=div(S)
        if friction: heat=heat+div(M*np.append(ui[:-1],0.))-m*(un**2-wind**2)/2/dt
        Tn=T0+dt*heat/(m*pl.cp_dry); qn=q+dt*div(J)/m; w=(full(m*qn),)
        s=st._replace(wind=(full(un),),water=w,entropy=st.mass*sigma(full(Tn),c(p),st.mass,w,pl))
        s,_=step(s,cfg,pl,col,1e-9,None); return (float(totals(s,cfg,pl,col).energy)-float(totals(base,cfg,pl,col).energy))/dt
    # the usual way supplies SH, LH; measured against the same enthalpy of evaporation without the added mass
    ref=SH+J[-1]*float(enthalpies(Ts,pl)[1]-enthalpies(T[-1],pl)[0])
    out['usual tendencies']=usual(900.)-ref; out['usual + friction heat']=usual(900.,True)-ref
    print(f"wind {U:4.0f} m/s, SH {SH}, LH {LH}: "+"; ".join(f"{k}: {v:+.4f}" for k,v in out.items())+f"  W/m2   (friction work {tau0*wind[-1]:.2f})")
for a in ((5.,15.,100.),(10.,20.,150.),(20.,40.,300.),(20.,200.,0.)): test(*a)
