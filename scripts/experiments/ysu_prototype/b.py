"""Growth test again with a proper depth: where theta_v first exceeds its 300 m value by 0.3 K."""
from growth_test import *
ep1=rv/rd-1; r0=1e5/(rd*295*(1+ep1*8e-3))
def go(n,**k):
    r=run(dz=50.,dt=150.,**k); z=r['z']; i=lambda a:int(np.argmin(abs(z-a)))
    ex=np.where(r['thv']>r['thv'][i(300)]+.3)[0]; h=z[ex[ex>i(300)][0]]
    q=r['q']*1e3
    print(f"{n:28s} depth {h:5.0f} m  theta(300 m) {r['th'][i(300)]:.2f}  q1 {q[0]:.2f}  q(300) {q[i(300)]:.2f}  q1-q(0.8h) {q[0]-q[i(.8*h)]:.2f}  g_th {r['info'][3]:.2f} K g_q {r['info'][4]*1e3:.2f} g/kg")
wet=dict(sh=15,lh=150)
go("Louis",scheme="louis",**wet); go("YSU",scheme="y",**wet); go("YSU blind to vapour",scheme="y",ep1b=0.,**wet)
go("YSU no entrainment",scheme="y",terms=FULL&~ENTRAIN,**wet); go("YSU + gamma_q",scheme="y",terms=FULL|G_Q,**wet)
go("YSU no gamma_theta",scheme="y",terms=FULL&~G_THETA,**wet)
go("dry air above: YSU",scheme="y",**wet,q0=4e-3); go("dry air above: Louis",scheme="louis",**wet,q0=4e-3)
for t in (0,): 
    go("dry SH200 YSU",scheme="y",sh=200,lh=0.,q0=0.); go("dry SH200 Louis",scheme="louis",sh=200,lh=0.,q0=0.)
    go("dry SH200 YSU no gamma_th",scheme="y",sh=200,lh=0.,q0=0.,terms=FULL&~G_THETA); go("dry SH200 YSU no entr",scheme="y",sh=200,lh=0.,q0=0.,terms=FULL&~ENTRAIN)
