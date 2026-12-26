"""Compare saved column runs: low-level profile and SimCloud's diagnosed cloud."""
import json,glob,sys
import numpy as np
D="/Users/joymonteiro/github/climt/debug_data/ysu_prototype/"
for pat in sys.argv[1:]:
    for f in sorted(glob.glob(D+pat)):
        m=json.load(open(f)); p=np.array(m['p'])/100; k=p>680
        print(f.split('/')[-1][:-5]); print("   p  "," ".join(f"{x:6.0f}" for x in p[k])); print("   q  "," ".join(f"{x*1e3:6.2f}" for x in np.array(m['q'])[k])); 
        th=np.array(m['T'])*(1000/p)**.2857; print("   th "," ".join(f"{x:6.1f}" for x in th[k])); print("   cld"," ".join(f"{x:6.2f}" for x in np.array(m['cld'])[k]))
        if 'fq' in m: print("   LEt"," ".join(f"{x:6.1f}" for x in np.array(m['fq'])[k]))
