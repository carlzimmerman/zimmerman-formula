"""AFTER THE FACT: tries at breaking the slope. Canonical footing unless said. Weights of the sets held at the main run's."""
from s_4_slope import *

rng = np.random.default_rng(7); d = load(); a0 = FOOT['canonical']; J = json.load(open('s_6_discs.json')); sn = json.load(open('sn_map.json'))
W = {}
for lo in (0, 1):
    e = np.array(J['canonical|' + ('LONE' if lo else 'ALL')]['e']); W[lo] = 1 / e ** 2 / (1 / e ** 2).sum()
def qs(lo=0, extra=None, clip=3., terms_add=None, foot=a0, **kw):
    P = prepare(d, foot, **kw); v = []
    for k, p in P.items():
        if extra: p['e'] = p['e'] + extra(p)
        if terms_add: p['T'] = np.c_[p['T'], terms_add(p['q'])]
        u, sp, r = clean(p, p['e'])
        if clip != 3: u = np.clip(r / sp, -clip, clip)
        v.append(fitq(p, u, sp, p['lone'] if lo else None))
    w = np.array([W[lo][SETS.index(k)] for k in P]); return np.array(v) @ w / w.sum()
def say(t, f): print('%-62s all %+.4f  lone %+.4f' % (t, f(0), f(1)), flush=True)
b0, b1 = qs(0), qs(1); print('main, same weights: all %+.4f lone %+.4f' % (b0, b1))
for lo in (0, 1):
    r = J['canonical|' + ('LONE' if lo else 'ALL')]; q, e = np.array(r['q']), np.array(r['e'])
    print('  do the three sets agree? chi2 %.1f for 2' % ((q - q @ W[lo]) ** 2 / e ** 2).sum())
# 1. distances wrong with place: log D changed by c y
def dy(c):
    d['Dc'] = d.Dm * 10 ** (c * d.y); return lambda lo: qs(lo, Dcol='Dc')
c, ec = sn['cy1'], sn['ecy1']
for t, k in (('supernova leftover', c), ('leftover - 1 error', c - ec), ('leftover - 2 errors', c - 2 * ec), ('leftover + 1 error', c + ec), ('0.05', .05), ('-0.05', -.05)):
    say('1. log D + %+.4f y (%s)' % (k, t), dy(k))
g = [(dy(.05)(l) - dy(-.05)(l)) / .1 for l in (0, 1)]
print('   slope per unit of c: all %+.2f lone %+.2f; c that takes it all away: %+.4f, %+.4f; supernovae say %+.4f +- %.4f' % (g[0], g[1], -b0 / g[0], -b1 / g[1], c, ec))
say('1. alt footing, supernova leftover', lambda lo: (dy(c), qs(lo, Dcol='Dc', foot=FOOT['alt']))[1])
print('   supernova error on c carried to the slope: all %.4f, lone %.4f' % (abs(g[0]) * ec, abs(g[1]) * ec))
# 2. strength of the map
for k in (0, .5, 1.5, 2):
    d['Dc'] = d.Dz * (d.Dm / d.Dz) ** k; say('2. map shift times %.1f' % k, lambda lo: qs(lo, Dcol='Dc'))
# 3. star masses wrong with place
for k in (-.1, .1):
    l0 = d.lms.copy(); d['lms'] = l0 + k * d.y; say('3. log star mass %+.1f y' % k, lambda lo: qs(lo)); d['lms'] = l0
# 4. tails, colour, shape, tilt
say('4. pulled in at 1.5 spreads', lambda lo: qs(lo, clip=1.5)); say('4. not pulled in (12 spreads)', lambda lo: qs(lo, clip=12.))
say('5. colour and its square among the terms', lambda lo: qs(lo, terms_add=lambda q: np.c_[q.gr - .5, (q.gr - .5) ** 2]))
say('5. sersic index too', lambda lo: qs(lo, terms_add=lambda q: np.c_[q.gr - .5, (q.gr - .5) ** 2, np.log10(q.sersic.clip(0.3)), np.log10(q.sersic.clip(0.3)) ** 2]))
say('6. tilt above 75', lambda lo: qs(lo, keep=d.inc > 75)); say('6. tilt below 75', lambda lo: qs(lo, keep=d.inc <= 75, sets=('one', 'cf4')))
say('7. north of dec 32.375', lambda lo: qs(lo, keep=d.dec > 32.375, sets=('one', 'edge'))); say('7. south of it', lambda lo: qs(lo, keep=d.dec <= 32.375, sets=('one', 'edge')))
say('8. light discs, log mass (listed) under 10', lambda lo: qs(lo, keep=d.mb < 10)); say('8. heavy discs', lambda lo: qs(lo, keep=d.mb >= 10))
# 9. placebo: crowding at the same place on the sky, nearer and farther
gset = d.set.map({s: i for i, s in enumerate(SETS)}).values
for h in (-25, 25):
    D2 = d.Dz.values + h; o = D2 > 10; d['yp'] = 0.; d.loc[o, 'yp'] = crowd(d.ra.values[o], d.dec.values[o], D2[o], d.cz.values[o] + 1e6, gset[o])[0]
    say('9. placebo, crowding %+d Mpc' % h, lambda lo: qs(lo, ycol='yp', keep=o))
# 10. one place: leave each cube out
P = prepare(d, a0); cl = {k: clean(p, p['e']) for k, p in P.items()}; cu, nn = np.unique(d.cube, return_counts=True); v = []
for k in cu[nn >= 25]: v.append((np.dot(W[0], [fitq(p, cl[s][0], cl[s][1], p['cube'] != k) for s, p in P.items()]), k))
v.sort(); n = lambda k: '%+.4f (cube at ra %.0f dec %.0f, %.0f Mpc, %d discs)' % (k[0], *d[d.cube == k[1]][['ra', 'dec', 'Dz']].median(), (d.cube == k[1]).sum())
print('10. one 40 Mpc cube out: from', n(v[0]), 'to', n(v[-1]))
print('11. miss in steps of y (all, reading units, terms refit without y):')
for lo in (0, 1):
    num = np.zeros(5); den = np.zeros(5); ed = np.quantile(d.y, [0, .2, .4, .6, .8, 1])
    for p, (u, sp, _) in zip(P.values(), cl.values()):
        s = p['lone'] if lo else np.ones(len(u), bool); f = p['S'] / sp; i = np.clip(np.searchsorted(ed, p['y']) - 1, 0, 4)
        num += np.bincount(i[s], (u * f)[s], 5); den += np.bincount(i[s], (f * f)[s], 5)
    print('   ', 'lone' if lo else 'all ', (num / den).round(3), 'errors about', (den ** -.5).round(3), 'y middles', (0.5 * (ed[1:] + ed[:-1])).round(2))
