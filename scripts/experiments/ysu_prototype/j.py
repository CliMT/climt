"""Radiative room for the cloud-top term: grey cloud-top cooling estimate is not needed; instead scan it (one call each) for the drying it causes."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from f import call
from growth_test import *
for qc,c in ((0,0),(3e-4,10),(3e-4,20),(3e-4,40),(3e-4,60),(3e-4,80)):
    i,_,_=call(qc,float(c)); print(f"cooling {c:2d} W/m2 -> entrainment drying {i[8]*1.17*lv:5.0f} W/m2, warming {-i[7]*1.17*cp:4.0f} W/m2")
