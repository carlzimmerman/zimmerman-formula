"""Shown only, written after G3 failed: is the misfit of the directions in one kind of pair, or a fault of this program?
Directions of the old pairs (WBM8's own, read before) go through the same code."""
from common import *
import sky, read
from own_shapes import meanq
for name, o, h in (('new pairs', False, .184), ('old pairs', True, .12)):
    P = sky.load(o); mo = np.load(BIG + ('/motions_ord.npz' if o else '/motions.npz')); m = P['main']; q = read.xq(P, mo['rel'])[1][m]; p = sky.sub(P, m)
    pick = np.arange(len(q)) if not o else np.arange(0, len(q), 3)
    ex = np.full(len(q), np.nan); ex[pick] = meanq((sky.sub(p, pick), sky.SHAPE_C[1:], h)); near = p['d'] < 250
    def lines(t, s):
        lab = np.digitize(p['sep'], read.SEP) - 1; c = 0; txt = ''
        for b in range(5):
            k = s & (lab == b); d = q[k].mean() - np.nanmean(ex[k]); e = q[k].std()/k.sum()**.5; c += (d/e)**2; txt += ' %+.3f+-%.3f' % (d, e)
        print('%-9s %-28s %5d data minus WBM8 shapes:%s | misfit %.1f for 5' % (name, t, s.sum(), txt, c), flush=True)
    lines('near', near); lines('far', ~near)
    if not o:
        P_ = read.period(p); k1 = ~((p['ca'] == 2) | (p['cb'] == 2))
        for t, s in (('kind 1', k1), ('kind 2', ~k1), ('periods under 1,000 days', P_ < 1000), ('periods over 1,000 days', P_ >= 1000), ('smaller error', p['err'] < .04), ('larger error', p['err'] >= .04)): lines(t, s)
