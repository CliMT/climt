import numpy as np
def load(d):
    out = {}
    for line in open(f"{d}/manifest.txt"):
        name, kind, nd, *shape = line.split(); out[name] = np.fromfile(f"{d}/{name}.bin", dtype=kind).reshape([int(s) for s in shape], order="F")
    return out
def free(a, c):
    """YSU's own K above the layer, lines 752-800 of ysuvdif.F90, with its in-cloud Richardson number"""
    t = lambda k: a[k].T; g, cp, rd = c['g'], c['cp'], c['rd']; T, q, u, v = t('tx'), a['qx'][:, :, 0].T, t('ux'), t('vx'); qc = (a['qx'][:, :, 1] + a['qx'][:, :, 2]).T
    z, zi = t('phil') / g, t('phii') / g; thv = T / t('pi2d') * (1 + c['ep1'] * q); d = np.diff(z, axis=0); m = lambda x: .5 * (x[1:] + x[:-1])
    ss = (np.diff(u, axis=0)**2 + np.diff(v, axis=0)**2) / d**2 + 1e-9; ri = g / m(thv) * np.diff(thv, axis=0) / (ss * d); cl = (qc[1:] > 1e-5) & (qc[:-1] > 1e-5)
    al, ch = c['xlv'] * m(q) / rd / m(T), c['xlv']**2 * m(q) / cp / c['rv'] / m(T)**2; ri = np.where(cl, (1 + al) * (ri - g * g / ss / m(T) / cp * ((ch - al) / (1 + ch))), ri)
    zk = c['karman'] * zi[1:-1]; rl = np.minimum(d, np.clip(.1 * d, 30, 300)); dk = (zk * rl / (rl + zk))**2 * np.sqrt(ss); rn = np.maximum(ri, -100.); s = np.sqrt(np.maximum(-rn, 0))
    kh = np.where(ri < 0, dk * (1 + 8 * -rn / (1 + 1.286 * s)), dk / (1 + 5 * np.maximum(ri, 0))**2); km = np.where(ri < 0, dk * (1 + 8 * -rn / (1 + 1.746 * s)), kh * np.minimum(1 + 2.1 * ri, 4.))
    return np.minimum(kh + .01, 1000.), np.minimum(km + .1, 1000.)
