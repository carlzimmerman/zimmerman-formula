"""HOD2: JLY1's solutions at rest for FDS1's Milky Way (disc 2.6 kpc, 33.1 Msun/pc^2, bulge 1.3e10, gas x1), read as share and strength. python3 -B -W ignore hod2_ref.py -> hod2_ref.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import contextlib, io, json, os, sys
import numpy as np
ME = os.path.abspath(__file__); H = os.path.dirname(ME); J = os.path.join(H, '../../closure_2026_12_24/JLY1_calm_charge_that_holds_its_shape'); sys.path.insert(0, J); __file__ = os.path.join(J, 'jly1_milky.py'); sys.argv = [__file__]
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__).read().split('if __name__ == "__main__":\n    NW')[0])
__file__ = ME; sys.path.insert(0, os.path.join(H, '../HOD1_what_could_hold_it_off_the_disc')); import hod1_run as R1
import re
ERR = np.r_[np.full(11, .03), .015, .037, .15]; PL = np.array([8.122, 20., 50.])
def refs(f):
    t = R1.sh([R1.E + '/flat', R1.B.A0[f], 'matter=' + R1.B.MATTER, 'ref=1']); q = {n: np.array([float(x) for x in re.search(r'REF %s (.*)' % n, t).group(1).split()]) for n in ('ordinary', 'flat', 'round')}
    for n in q: q[n][11:] = q[n][11:] ** 2 / PL
    return q['ordinary'], q['flat'] - q['ordinary'], q['round'] - q['ordinary']
def shape(c, N, F, O):
    """FDS1's fit: cold = a ((1 - s) round + s flat); returns s, a, misfit"""
    w = 1 / (ERR * (F + N)); A = np.c_[O, F] * w[:, None]; x = np.linalg.lstsq(A, c * w, rcond=None)[0]; return x[1] / x.sum(), x.sum(), float(((A @ x - c * w) ** 2).sum())
if __name__ == '__main__':
    L, Z = [], {}
    for f in FT:
        N, F, O = refs(f)
        for a, n in ((FLUID, 'fluid'), (.3, '0.3'), (1., '1'), (3., '3'), (STIFF, 'stiff')):
            v = cold_at(jelly(np.array(PRI[0], float), f).solve(a)); c = np.r_[v[14:], v[:3]]; s, k, m = shape(c, N, F, O); V = np.sqrt((c + N)[11:] * PL); Z[f + '|' + n] = dict(share=s, strength=k, misfit=m, V=V.tolist(), cold=c.tolist())
            L.append('%-9s stiffness %-5s share %.3f strength %.3f misfit %.1f; %.1f, %.1f, %.1f km/s' % (f, n, s, k, m, *V))
    print('\n'.join(L)); open(os.path.join(H, 'hod2_ref.out'), 'w').write('\n'.join(L) + '\n'); json.dump(Z, open(os.path.join(H, 'hod2_ref.json'), 'w'))
