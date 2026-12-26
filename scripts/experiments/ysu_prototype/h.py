"""Energy: how much sensible heat the Fortran's theta form loses against the dry-static-energy form (same surface flux)."""
from growth_test import *
for sh,lh,q0 in ((15,150,8e-3),(200,0,0.),(400,0,0.)):
    a=run("y",sh,lh,q0=q0,dz=50.,dt=300.); b=run("y",sh,lh,q0=q0,dz=50.,dt=300.,terms=FULL&~DSE)
    # my prescribed kinematic flux times the scheme's own density: the DSE run's gain is the heat supplied
    print(f"SH {sh} LH {lh}: depth {a['hd']:.0f} m, air gains {a['dH']:.2f} (dry static energy) and {b['dH']:.2f} W/m2 (theta): theta form loses {100*(1-b['dH']/a['dH']):.1f} %")
