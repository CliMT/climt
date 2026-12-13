import numpy as np, linepyline as lpl
r = lpl.rtm(use_numba=True)
ks = [np.asarray(r.get_kappa_hitran("CO2", 600, 750, 0.01, p=1e5, T=250.)) for _ in range(4)]
print("max |run_i - run_0| / max k:", [float(np.abs(k - ks[0]).max() / ks[0].max()) for k in ks[1:]])
r2 = lpl.rtm(use_numba=False)
ks2 = np.asarray(r2.get_kappa_hitran("CO2", 600, 750, 0.01, p=1e5, T=250.))
d = np.abs(ks[0]-ks2)/np.maximum(ks2, 1e-30)
print("numba vs numpy: rel diff median %.2e max %.2e; frac points >1e-6: %.3f" % (np.median(d), d.max(), (d>1e-6).mean()))
