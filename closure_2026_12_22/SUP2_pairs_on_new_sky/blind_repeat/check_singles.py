"""Check 2. Single galaxies only, real shapes: sign of g2, cross shear, two halves, boost. No pair is touched."""
import json
import os
import sys
import numpy as np
from common import EDGES, HERE, SHAPE, STORE
from engine import Shapes, Mask, random_near, stack, T1, T2, W_, V_, X1, X2

sh, mask = Shapes(), Mask()
with np.load(STORE + '/lenses.npz') as L:
    ra, dec, z, m = L['s_ra'], L['s_dec'], L['s_z'], L['s_m']
ok = mask.usable(ra, dec, z)
ra, dec, z, m = ra[ok], dec[ok], z[ok], m[ok]
rng = np.random.default_rng(11)
nr = max(2, min(10, 400000 // len(ra)))
R = [random_near(mask, ra, dec, z, rng) for _ in range(nr)]
rr, rd = (np.stack([x[k] for x in R], 1) for k in (0, 1))
t = sh.rings(ra, dec, z)
r = sh.rings(rr, rd, np.repeat(z[:, None], nr, 1)).mean(1)
print('usable singles', len(ra), 'mean log star mass %.2f' % m.mean(), 'mean z %.3f' % z.mean(), 'random points', rr.size)
T, V = t.sum(0), r.sum(0)
err = np.sqrt(T[:, V_] / 2) / T[:, W_]                  # half of the shape noise goes to each component
w = SHAPE / (T[:, V_] / T[:, W_] ** 2)
amp = lambda y: (w * y).sum() / (w * SHAPE).sum()
eamp = lambda e: np.sqrt(((w * e) ** 2).sum()) / (w * SHAPE).sum()
a1, a2 = (2 * (T[:, k] / T[:, W_] - V[:, k] / V[:, W_]) for k in (T1, T2))
s1 = amp(a1), 2 * eamp(err)
s2 = amp(a2), 2 * eamp(err)
print('signal in units of the frozen shape, from g1 alone %+.3f +- %.3f, from g2 alone with sign + %+.3f +- %.3f' % (s1 + s2))
sign = 1 if s2[0] > 0 else -1
print('sign of g2: %+d (%.1f errors from zero)' % (sign, abs(s2[0]) / s2[1]))
g = np.random.default_rng(12)
n = len(ra)


def solve(c):
    return stack(np.tensordot(c, t, 1), np.tensordot(c, r, 1), sign)


full = solve(np.full(n, 1 / n))
bs = [solve(g.multinomial(n, np.full(n, 1 / n)) / n) for _ in range(300)]
et, ex, _, eb = (np.std([b[k] for b in bs], axis=0, ddof=1) for k in range(4))
print('ring kpc      signal   error   shape-noise error    cross   error    boost   error')
for j in range(5):
    print('%4d-%4d   %7.2f %7.2f %12.2f %15.2f %7.2f %8.4f %7.4f' % (EDGES[j], EDGES[j + 1], full[0][j], et[j],
          np.sqrt(full[2][j] / n), full[1][j], ex[j], full[3][j], eb[j]))
A = lambda q, k: (w * q[k]).sum() / (w * SHAPE).sum()
at, ax = A(full, 0), A(full, 1)
sat, sax = np.std([A(b, 0) for b in bs], ddof=1), np.std([A(b, 1) for b in bs], ddof=1)
chi2 = ((full[1] / ex) ** 2).sum()
print('amplitude: tangential %.3f +- %.3f, cross %+.3f +- %.3f; cross chi2 %.1f for 5 rings' % (at, sat, ax, sax, chi2))
h = g.random(n) < 0.5
ha, hb = solve(h / h.sum()), solve(~h / (~h).sum())
print('two random halves of the singles: %.3f and %.3f, difference %.1f errors' % (A(ha, 0), A(hb, 0), (A(ha, 0) - A(hb, 0)) / (2 * sat)))
if '--write-sign' in sys.argv:
    with open(os.path.join(HERE, 'g2sign.json'), 'w') as f:
        json.dump(dict(sign=sign, from_g1=s1, from_g2_with_plus=s2, singles=int(n)), f)
