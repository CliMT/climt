from cloud_column import *
r=run('moist',dz=5.,dt=60.,hours=0.)
H=r['hist'][0]; print(f"start: LWP {H[2]:.0f} g/m2, top liquid {H[3]:.3f} g/kg (case: 0.475), base {H[4]:.0f} m (case: 600), inversion {H[1]:.0f} m")
for dz,dt in ((10.,30.),(25.,60.),(50.,120.)):
    for s in ('louis','blind','cloudtop','moist'):
        r=run(s,dz=dz,dt=dt,hours=6.); q=score(r,3.)
        print(f"dz {dz:3.0f} {s:9s} inversion {q['zi']:5.0f} m  entrainment {q['we']:5.2f} mm/s  LWP {q['lwp']:6.1f} g/m2  base {q['base']:5.0f}  qc max {q['qcmax']:.2f}  q1 {q['q1']:.2f}  thl1 {r['thl'][0]:.2f}  scheme h {r['hist'][-1,9]:.0f}",flush=True)
print("rain removes cloud:",{s:(round(score(run(s,dz=25.,rain=True,hours=6.),3.)['lwp'],1)) for s in ('louis','blind')})
