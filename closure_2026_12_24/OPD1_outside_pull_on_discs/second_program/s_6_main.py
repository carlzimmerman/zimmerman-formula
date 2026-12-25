"""The real reading, words, rows. usage: canonical|alt"""
from s_4_fit import *
foot = sys.argv[1]; a0 = FOOT[foot]; rng = np.random.default_rng(151); d, A, B = load(); m0 = np.log10(10 ** (d.lms + 2 * np.log10(d.Dm / d.D)))
R = Run(d, A, B, a0); v = R.value(); E = R.errors(rng, 150, 150, 60); D = d.copy(); D['Dq'] = d.Dm * 10 ** (.012 * d.y); sn = np.abs(Run(D, A, B, a0, Dcol='Dq').value() - v); tot = lambda s: np.sqrt(s ** 2 + FAKE ** 2 + sn ** 2); e = tot(E.max(0))
print('==', foot, R.J.n, 'discs'); 
for i, n in enumerate(NAMES): print('%-18s A = %+.3f; cubes 40 %.3f, cubes 80 %.3f, dealt again %.3f, map turned %.3f; supernova trend %.3f; total e %.3f' % (n, v[i], *E[:, i], sn[i], e[i]))
for n in LINE: i = NAMES.index(n); print('%s: below the line %.2f by %.1f e; limit (A + 2e) / %.2f = %.2f of the claim' % (n, LINE[n][0], (LINE[n][0] - v[i]) / e[i], LINE[n][1], (v[i] + 2 * e[i]) / LINE[n][1]))
print('WORDS: claim M21 %s | any pull %s | A20 %s' % words(v, e), flush=True)
old = ('oldF', 'oldA'); p = A['p'][0]; Bz = B; zo = B['zedge']; dz = rfs.put_speed(d, sur.rfs.Map('map.npz'), 'Dz')
rows = [('* old sets', d, dict(sets=old)), ('* fresh sets', d, dict(sets=SETS[:3])), ('  nearer than 60 Mpc', d, dict(keep=d.Dz < 60)), ('* beyond 60 Mpc', d, dict(keep=d.Dz >= 60)), ('* lone', d, dict(keep=d.lone)), ('* densest tenth out', d, dict(keep=d.dm < d.dm.quantile(.9))),
        ('* strongest pulls out', d, dict(keep=p < np.quantile(p, .9))), ('  weak own pull (half)', d, dict(keep=zo < np.median(zo))), ('  strong own pull (half)', d, dict(keep=zo >= np.median(zo))), ('* speed held', d, dict(ex=('x',))), ('  softened at 2', d, dict(soft=1)), ('  rule at half the edge', d, dict(half=True)), ('* line shape and size out', d, dict(bare=True)), ('  cz/70', dz, dict(Dcol='Dz', p='pz')), ('  W50 (no cf4)', d, dict(width='W50', c=1, sets=('one', 'edge') + old))]
for n, D, kw in rows:
    R = Run(D, A, B, a0, **kw); v = R.value(which=range(4)); s = R.errors(rng, 30, 30, 30)[:, :4].max(0); e = np.sqrt(s ** 2 + FAKE[:4] ** 2 + sn[:4] ** 2)
    fr = '' if n[0] != '*' else ' e over 0.25' if e[0] > .25 and e[1] > .25 else ' %s' % ' '.join('%s %.1f' % (k, (l - v[i]) / e[i]) for k, l, i in (('full', .56, 0), ('far', .68, 1)))
    print('%-26s %5d | full %+.2f +- %.2f  far %+.2f +- %.2f  fingerprint %+.2f +- %.2f  A20 %+.2f +- %.2f |%s' % (n, R.J.n, *np.c_[v, e].ravel(), fr), flush=True)
