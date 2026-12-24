#!/usr/bin/env python3
"""The blind repeat's own fit (R2) once more, its orbit sizes a^-1.6 replaced by WBM3's measured law. Its programs are not changed: for five ranges of
separation the weight of an orbit seen at s, u^(x-1), gets the slope x of the law averaged over the sizes such a pair can have (0.6 s to 2 s).
  python3 -B sizes.py near|far        Written by the lead after the blind repeat had reported. Information only; kappa = 1/2 FITTED."""
import sys, numpy as np
import model as M
X = (1.4995, 1.7797, 2.1304); BR = np.log([5, 15.]); EDG = np.array([0, 3.5, 6, 10, 17, 1e9]); MID = [2.7, 4.6, 7.8, 13, 22]
which = sys.argv[1]; lib = M.wobble_lib(); D = M.load(which, offset=True); T = None; sk = D['s'] / 1e3; print(which, 'median separation (kAU)', np.median(sk).round(2))
law = lambda q: -X[0] * np.minimum(q, BR[0]) - X[1] * np.clip(q - BR[0], 0, BR[1] - BR[0]) - X[2] * np.maximum(q - BR[1], 0)
for j in range(5):
    m = (sk >= EDG[j]) & (sk < EDG[j + 1]); a, b = np.log(.6 * MID[j]), np.log(2 * MID[j]); x = -(law(b) - law(a)) / (b - a); M.PW = x - 1
    rng = np.random.default_rng(11); H = np.zeros((M.NE, M.NG, M.NG)); rb = np.linspace(0, 1.5, 151); HR = np.zeros((M.NE, 150)); zz = []
    for k in range(M.NE):
        for r in range(5):
            e = rng.uniform(M.EED[k], M.EED[k + 1], 1000000); s, u, v, z = M.orbits(np.minimum(e, .9995), rng); w = s ** M.PW; i1 = np.minimum((abs(u) / M.CELL).astype(int), M.NG - 1); i2 = np.minimum((abs(v) / M.CELL).astype(int), M.NG - 1)
            H[k] += np.bincount(i1 * M.NG + i2, w, M.NG * M.NG).reshape(M.NG, M.NG); HR[k] += np.histogram(np.hypot(u, v), rb, weights=w)[0]
            if r == 0:
                zz.append(rng.choice(z, 20000, p=w / w.sum()))
    H /= H.sum((1, 2))[:, None, None]; H /= 4 * M.CELL ** 2; HR /= HR.sum(1)[:, None]
    M.g_ = dict(H=H, HR=HR, z=np.array(zz)); M.GT = M.gtable(HR); M.ZS = M.g_['z'].ravel(); M.P4 = None; M.GTt = M.torch.tensor(M.GT.reshape(-1, M.NE), device=M.dev)
    t = M.tables({k: v[m] for k, v in D.items()}, lib, seed=77 + j); print('  s %.1f to %.1f kAU: %d pairs, slope %.2f' % (EDG[j], min(EDG[j + 1], 30), m.sum(), x), flush=True)
    if T is None:
        T = {k: np.zeros((len(sk),) + v.shape[1:], v.dtype) for k, v in t.items()}
    for k, v in t.items():
        T[k][m] = v
ok = np.hypot(*(D['u'] + D['persp']).T) < D['umax'] * 1.01
for f, a0 in M.FOOT.items():
    for tag, kw in (('main', {}), ('alpha same', dict(same=True)), ('no hidden', dict(fix=dict(hf=0., hs=0.)))):
        x, v, e = M.Fit(D, T, a0, mask=ok, **kw).profile(); print(which, f, tag, 'B %.3f -%.3f +%.3f' % (x[0], *e), dict(zip(M.NAMES[1:], x[1:].round(3).tolist())), 'nlp %.2f' % v, flush=True)
