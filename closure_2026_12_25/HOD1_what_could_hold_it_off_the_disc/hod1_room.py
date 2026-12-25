"""HOD1, part A1: which mixtures of flat and round, and which strengths, the Milky Way allows. MWF1's fit, 46 numbers, ordinary matter free.
  python3 -B hod1_room.py -> hod1_room.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import contextlib, io, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
ME = os.path.abspath(__file__); H = os.path.dirname(ME); F = os.path.join(H, '../../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/mwf1.py'); __file__ = F
with contextlib.redirect_stdout(io.StringIO()): exec(open(F).read().split('if __name__ == "__main__":')[0])
__file__ = ME; S = np.linspace(0, 1, 11); A = (.8, .85, .9, .95, 1., 1.05, 1.1); _pred = pred
def pred(kind, foot, p, q=None, eps=.003):
    if not isinstance(kind, tuple): return _pred(kind, foot, p, q, eps)
    n = newton(p); return n + kind[1] * (_pred(float(kind[0]), foot, p, None, eps) - n)
def least(j): f, s, a = j; o = fit((float(s), a), f); return o['chi2'], o['word']
if __name__ == '__main__':
    J = [(f, s, a) for f in FT for a in A for s in S]
    with ProcessPoolExecutor(6) as q: X = list(q.map(least, J, chunksize=4))
    L = ['MWF1 with the cold pull a x [(1 - s) round + s flat]. After each chi-square: + ONE MILKY WAY DOES IT, ~ STRAINED, x FAILS']; i = 0
    for f in FT:
        L.append('%s\n   a \\ s ' % f + ' '.join('%6.1f' % s for s in S))
        for a in A: L.append('   %.2f  ' % a + ' '.join('%5.1f%s' % (X[i + k][0], {'O': '+', 'S': '~', 'F': 'x'}[X[i + k][1][0]]) for k in range(11))); i += 11
    print('\n'.join(L)); open(os.path.join(H, 'hod1_room.out'), 'w').write('\n'.join(L) + '\n')
