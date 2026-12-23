"""How many pairs the final sky holds, and the error to expect on Q. The signal of the real pairs is not computed:
from the pairs only the source weights are used; the sum is measured on single galaxies."""
import numpy as np
import healpy as hp
from common import NEED, STORE, SHAPE, g2sign, in_kids
from engine import Shapes, Mask, Sample, stack, V_, W_

sign = g2sign()
sh, mask = Shapes(), Mask()
S = Sample(mask)
p = S.p
with np.load(STORE + '/lenses.npz') as L:
    ra, dec, z = L['p_ra'], L['p_dec'], L['p_z']
cell = hp.ang2pix(64, ra, dec, nest=True, lonlat=True)
free = ~in_kids(ra, dec)
need = np.load(NEED)
got = np.bincount(hp.ang2pix(64, np.arccos(sh.sd), sh.ra, nest=True), minlength=49152) > 50
inlist = np.isin(cell, need) & free
now = got[cell] & free
use = mask.usable(ra, dec, z)
print('pairs outside KiDS: on the cells of the list %d; on cells already here %d, of which usable by the mask %d'
      % (inlist.sum(), now.sum(), use.sum()))
# how much of the loss is only the edge of the downloaded islands: ask the mask at the pair's own place only
own = mask.cov[hp.ang2pix(1024, ra, dec, nest=True, lonlat=True)] & free
print('   standing on a covered mask cell %d' % own.sum())
lo, hi = inlist.sum() * use.sum() / now.sum(), inlist.sum() * own.sum() / now.sum()
print('expected pairs on the final sky: %.0f to %.0f' % (lo, hi))

d, q = sh.rings(S.dra, S.ddec, S.dz), sh.rings(S.qra, S.qdec, S.qz)
tp = sh.rings(p['ra'], p['dec'], p['z'])[:, :, [0, W_, V_]].sum(0)          # counts and weights only
varp = tp[:, 2] / tp[:, 1] ** 2
w = SHAPE / varp
ad, aq = d.mean(2), q.mean(2)


def amp(c):
    x = stack(np.tensordot(c, ad, 1), np.tensordot(c, aq, 1), sign)
    return (w * x[0].sum(0)).sum() / (w * SHAPE).sum(), (w * x[1].sum(0)).sum() / (w * SHAPE).sum()


a = amp(np.full(S.n, 1 / S.n))
g = np.random.default_rng(2)
b = np.array([amp(g.multinomial(S.n, np.full(S.n, 1 / S.n)) / S.n) for _ in range(500)])
sp, ss = np.sqrt((w ** 2 * varp).sum()) / (w * SHAPE).sum(), b.std(0, ddof=1)
print('sum of the two members from singles, %d members: amplitude %.3f +- %.3f, cross %+.3f +- %.3f' % (2 * S.n, a[0], ss[0], a[1], ss[1]))
print('shape noise of the pair amplitude now: %.3f' % sp)
for n in (lo, hi):
    f = np.sqrt(S.n / n)
    for A in (a[0], 1.0, 1.3):
        print('with %.0f pairs and a sum of %.2f: error on Q %.3f if Q = 1' % (n, A, f * np.hypot(sp, ss[0]) / A))
