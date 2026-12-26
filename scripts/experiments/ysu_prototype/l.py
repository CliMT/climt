from cloud_column import *
for s in ('blind','cloudtop','moist'):
    r=run(s,dz=50.,dt=120.,hours=6.)
    n=20; th=r['T']/(r['p']/p00)**(rd/cp); qv=r['qt']-r['qc']; thv=th*(1+.608*qv)
    print(s); print(' z  ',*[f"{x:6.0f}" for x in r['z'][:n]])
    for nm,a in (('thv',thv),('thl',r['thl']),('qt',r['qt']*1e3),('qc',r['qc']*1e3)): print(f' {nm:4s}',*[f"{x:6.2f}" for x in a[:n]])
    print(' h(t)',*[f"{x:5.0f}" for x in r['hist'][:,9]])
