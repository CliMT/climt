"""Cloud-topped layer (offline): what YSU's cloud-top cooling term does as cloud water and cooling vary, one call each.
And the sign of the vapour term for other condensibles."""
from growth_test import *
ep1=rv/rd-1
P=lambda a: np.concatenate([[0.],a])
dz=100.; zq,z=grid(dz); km=len(z)
def call(qc0,cool,sh=15,lh=150,terms=FULL,dq=-3e-3,dth=2.):
    top=900.; th=np.where(z<top,297.4,297.4+dth+4e-3*(z-top)); q=np.where(z<top,10e-3,(10e-3+dq)*np.exp(-(z-top)/3000))
    pf=lambda zz:1e5*(1-g*zz/(cp*297.4))**(cp/rd); p,pint=pf(z),pf(zq); pi=(p/1e5)**(rd/cp); t=th*pi
    qc=np.where((z>600)&(z<top),qc0,0.); hr=np.zeros(km); hr[(z>800)&(z<top)]=-cool*g/(cp*(pint[8]-pint[9]))
    rho=1e5/(rd*t[0]); wind=5.; wth,wq=sh/(rho*cp),lh/(rho*lv); u=np.full(km,wind)
    o,i,fl,kh,kq=ysu_column(P(u),P(0*u),P(t),P(q),P(qc),P(0*q),P(p),P(pint),P(pi),P(zq),P(z),P(hr),1e5,.25,1e-3,8.,8.,False,wth,wq,wind,-.01,wind,g,rd,cp,rv,lv,kar,300.,1.,terms,ep1,np.zeros(km+2),False)
    return i,o,fl
for qc0,cool in ((0.,0.),(0.,60.),(2e-4,0.),(2e-4,20.),(2e-4,60.),(5e-4,60.)):
    i,o,fl=call(qc0,cool)
    print(f"cloud water {qc0*1e3:.1f} g/kg, cloud-top cooling {cool:3.0f} W/m2: w_e {i[2]*1e3:7.1f} mm/s, entrainment heat {i[7]*1.17*cp:7.1f} W/m2, drying {i[8]*1.17*lv:7.1f} W/m2, gamma_theta {i[3]:.2f} K, h {i[0]:.0f}")
for n,M,Md in (("water in N2/CO2",18.0,28.97),("methane in N2 (Titan)",16.04,28.0),("water in CO2",18.,44.),("water in H2/He",18.,2.3)): print(n,"R_v/R_d - 1 = %.2f"%(Md/M-1))
