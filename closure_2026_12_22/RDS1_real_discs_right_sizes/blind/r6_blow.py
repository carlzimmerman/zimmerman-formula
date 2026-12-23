"""Do the runaway bends reach the made-up skies of the main runs?  Truths of reading S with the table's own pull (x 0.75 x 0.45);
stand-in against the lane's exact program for the discs that run away."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from rds1_lib import *
E = os.path.join(HERE, '../../_external_data/')
z = np.load(E + 'rds1_blind/r2_nodes.npz'); dm, ds = z['dm'], z['ds']; rng = np.random.default_rng(4); n = len(dm)
full = np.load(ED + '/fc_main.npz')['dA'][:, :, 0]; med = np.median(np.linalg.norm(full, axis=2), 1); me = full[:, :, 0].mean(1)
def poly(u): return np.concatenate([np.ones((1,) + u.shape[1:]), u] + [(u[i] * u[j])[None] for i in range(4) for j in range(i, 4)])
Mc, Rc, rc = counted()
for hal, M, R2, rs in (('table', M0, R0, rs0), ('c5', .32 * Mc, Rc, rc)):
    p = np.load(os.path.join(XD, 'sharp_poly_canonical_' + hal + '_0.2_0.5.npz')); be = np.polyfit(np.log10(Mb), np.log10(M), 1)[0]
    k = med < .5 * largest(Mb, size(KAP[.2]), M, R2, rs)
    for EX in (1., 1.5):
        kM, kS = max(1 - (EX * .2 / dm.std()) ** 2, .05), max(1 - (EX * .1 / ds.std()) ** 2, .05); C = {'live1': [], 'live2': []}; us = []
        for _ in range(60):
            u = EX * rng.normal(size=(4, n)); u[0] = -(1 - kM) * dm / .2 + kM ** .5 * u[0]; u[1] = -(1 - kS) * ds / .1 + kS ** .5 * u[1]
            u = np.clip(u, -4, 4); us.append(u)
            for m in C: C[m].append(np.abs(np.exp((p[m] * poly(u)).sum(0)) * me * .75 * .45))
        for m in C:
            c = np.array(C[m]); c = np.where(k & np.isfinite(c), c, 0); C[m] = c
            print(hal, m, 'errors x', EX, 'bend 0.45: discs per sky with |shape| above 0.02 (largest measured 0.018): %.2f, above 0.2: %.2f, largest %.1e' % ((c > .02).sum(1).mean(), (c > .2).sum(1).mean(), c.max()), flush=True)
        c = C['live1']; s = int(c.max(1).argmax()); u = us[s]; f1, f2, fh, fc = 10 ** (np.array([.2, .1, .2, .1])[:, None] * u)
        Mo = M * f1 ** be * fh; q = (Mo / M) ** (1 / 3)
        b = bends_raw('canonical', .2, .5, Mb * f1, T50 * f2, Mo, R2 * q, rs * q * fc, OB, KAP[.2])['live1']; j = np.argsort(-c[s])[:5]
        print('   worst sky, live1, five largest: stand-in', c[s][j], 'exact', np.abs(b * me * .75 * .45)[j], 'lg mass', np.log10(Mb[j]).round(1), flush=True)
