"""Is the Louis staircase numerical? Refine dt at fixed dz; and step the real StableBoundaryLayer on the same dry column."""
import sys
from growth_test import *
def show(n,r):
    z=r['z']; i=lambda a:int(np.argmin(abs(z-a)))
    d=np.diff(r['th'][1:i(800)]); print(f"{n:36s} th1 {r['th'][0]:.2f} th300 {r['th'][i(300)]:.2f} th1000 {r['th'][i(1000)]:.2f} q1 {r['q'][0]*1e3:.2f} q300 {r['q'][i(300)]*1e3:.2f}  steps with |dtheta|<1e-3 K: {int((abs(d)<1e-3).sum())}/{len(d)}",flush=True)
if sys.argv[1]=="dt":
    for dt in (900.,150.,30.):
        for n,k in (("dry Louis",dict(scheme="louis",sh=200,lh=0.,q0=0.)),("dry YSU",dict(scheme="y",sh=200,lh=0.,q0=0.)),("ocean Louis",dict(scheme="louis",sh=15,lh=150)),("ocean YSU",dict(scheme="y",sh=15,lh=150))):
            show(f"{n} dz=50 dt={dt:.0f}",run(dz=50.,dt=dt,**k))
else:
    import climt; from climt import StableBoundaryLayer, get_default_state; from datetime import timedelta
    climt.load_atmospheric_properties("trappist1e")
    for dt in (900.,150.,30.):
        bl=StableBoundaryLayer(surface_fluxes="external")
        zq,z=grid(50.); km=len(z); pf=lambda zz:1e5*(1-g*zz/(cp*295.))**(cp/rd)
        st=get_default_state([bl],grid_state=climt.get_grid(nx=1,ny=1,nz=km,p_surf_in_Pa=1e5))
        st['air_pressure'].values[:,0,0]=pf(z); st['air_pressure_on_interface_levels'].values[:,0,0]=pf(zq); st['surface_air_pressure'].values[...]=1e5
        th=295+4e-3*z; pi=(pf(z)/1e5)**(rd/cp); st['air_temperature'].values[:,0,0]=th*pi; st['specific_humidity'].values[...]=0; st['surface_specific_humidity'].values[...]=0
        st['surface_temperature'].values[...]=305.; st['eastward_wind'].values[...]=5.
        st['surface_upward_sensible_heat_flux'].values[...]=200.; st['surface_upward_latent_heat_flux'].values[...]=0.
        for _ in range(int(12*3600/dt)):
            _,new=bl(st,timedelta(seconds=dt)); st.update(new); st['eastward_wind'].values[...]=5.; st['northward_wind'].values[...]=0.
        show(f"real StableBoundaryLayer dt={dt:.0f}",dict(z=z,th=st['air_temperature'].values[:,0,0]/pi,q=st['specific_humidity'].values[:,0,0]))
