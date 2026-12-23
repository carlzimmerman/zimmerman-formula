"""Known answers before the reading: planted light, cross shear, random points, source counts. Prints no tangential signal of real lenses."""
from analysis import *
np.set_printoptions(precision=3, suppress=True, linewidth=170)
a0 = A0['canonical']
u = light(lm+.35, a0)
PARTS = (('all', slice(0, 5)), ('KiDS', slice(0, 1)), ('DECADE', slice(1, 5)), ('DEC near', slice(1, 3)), ('DEC far', slice(3, 5)))
new = grp == 0
print('patches: lenses of group 0 per patch, least, median, most', *np.percentile(np.bincount(patch[new], minlength=NP), [0, 50, 100]))
for shp, rc in (('plant', 1000.), ('plant200', 200.)):
    D = Data(shp)
    print('PLANTED, extra mass ended at', rc, ': found over planted (asked 1) near, far; and over the law to 1 Mpc: near, far, Q')
    r = Row(D, new, u, rand=False, rep='none')
    m1, m2 = r.den(light(lm+.35, a0, rc)), r.den(u)
    for nm, c in PARTS:
        x = [ratio(r.N, m, c, k) for m in (m1, m2) for k in (NEAR, FAR)]
        print('  %-9s %.4f +- %.4f  %.4f +- %.4f | %.4f %.4f Q %.4f' % (nm, x[0][0], jk(x[0]), x[1][0], jk(x[1]), x[2][0], x[3][0], x[3][0]/x[2][0]))
    print('  by ring', np.array([ratio(r.N, m1, slice(0, 5), slice(j, j+1))[0] for j in range(NR)]))
    for lo, hi in ((.1, .2), (.2, .25), (.25, .3)):
        r = Row(D, new & (z >= lo) & (z < hi), u, rand=False, rep='none')
        m1 = r.den(light(lm+.35, a0, rc))
        print('  z %.2f to %.2f' % (lo, hi), *['%s near %.4f far %.4f;' % (nm, ratio(r.N, m1, c, NEAR)[0], ratio(r.N, m1, c, FAR)[0]) for nm, c in PARTS])
    del D
D = Data()
m = at(forecast(a0), lm)
print('SOURCE COUNTS round lenses over random points, no floor; rows KiDS, DECADE bins 1 to 4; last block its error')
for g in range(4):
    b = boost(D, grp == g)[:, g]
    print(' group', g, 'usable lenses %.3f' % D.lok[grp == g].mean()); print(b[0]); print(jk(b))
print('CROSS SHEAR and RANDOM POINTS in units of the law light by spin (canonical): near, far, far - near')
for g in range(4):
    r = Row(D, grp == g, u, sig='X')
    rt, rx = Row(D, grp == g, u, sig='randT'), Row(D, grp == g, u, sig='randX')
    M = r.den(m)
    for nm, c in PARTS:
        p, q = ratio(r.N, M, c, NEAR), ratio(r.N, M, c, FAR)
        print('  group %d %-9s cross %6.3f +- %.3f  %6.3f +- %.3f  %6.3f +- %.3f | random tangential %6.3f %6.3f, cross %6.3f %6.3f' % (g, nm, p[0], jk(p), q[0], jk(q), (q-p)[0], jk(q-p),
              *[ratio(x.N, M, c, k)[0] for x in (rt, rx) for k in (NEAR, FAR)]))
    y = np.stack([ratio(r.N, M, slice(0, 5), slice(j, j+1)) for j in range(NR)], 1)
    e = np.sqrt(np.diag(jk(y)))
    print('   cross by ring', y[0], '+-', e, 'chi2 %.1f of 10' % ((y[0]/e)**2).sum())
    v = (S(u[:, None]**2*D.V, grp == g).sum((0, 1))).sum(0)
    print('   error from shape noise alone, near %.3f far %.3f' % tuple(np.sqrt(v[k].sum())/M[0][:, k].sum() for k in (NEAR, FAR)))
b = fitb(D, new, sig='X')
print('b from CROSS shear (asked 0): %.3f +- %.3f' % (b[0], jk(b)))
b = fitb(D, new, own=m)
print('b made by the law light of the lens itself through star mass (asked 0, to be multiplied by the height found): %.4f' % b[0])
b0 = fitb(D, new, sig='X', rep='none')
D.X += D.W*d['around'][:, None, :]
b2 = fitb(D, new, sig='X', rep='none')
print('b with light from around (b = 1) added to the cross shear: %.3f; asked: 1 more than the cross shear alone, with no repair %.3f' % (b2[0], b0[0]))
r = Row(D, new, u)
print('light from around, b = 1: near %.3f far %.3f' % (ratio(r.A, r.den(m), slice(0, 5), NEAR)[0], ratio(r.A, r.den(m), slice(0, 5), FAR)[0]))
