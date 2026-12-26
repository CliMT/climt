"""How the ocean-case difference scales: Louis minus YSU near-surface humidity against the dryness aloft and the fluxes (50 m, 12 h)."""
from growth_test import *
def q1(s,**k): r=run(s,dz=50.,dt=300.,**k); return r['q'][0]*1e3, r['info'][8]*1.17*lv, r['info'][0]
for sh,lh,q0,H in ((15,150,8e-3,3000),(15,150,4e-3,3000),(5,100,8e-3,3000),(30,250,8e-3,3000),(15,150,8e-3,1500)):
    import growth_test as G
    a,_,_=q1("louis",sh=sh,lh=lh,q0=q0); b,e,h=q1("y",sh=sh,lh=lh,q0=q0); c,_,_=q1("y",sh=sh,lh=lh,q0=q0,terms=FULL&~ENTRAIN)
    if H==3000: print(f"SH {sh:3d} LH {lh:3d} q0 {q0*1e3:.0f}: q1 Louis {a:.2f} YSU {b:.2f} (no entrainment {c:.2f}); depth {h:.0f} m; entrainment drying {e:.0f} W/m2 = {100*e/lh:.0f} % of LH")
