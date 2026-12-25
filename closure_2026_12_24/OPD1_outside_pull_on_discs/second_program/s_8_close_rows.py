"""The two starred rows nearest the FRAGILE line, errors from 200 draws and all 60 turned maps, both footings."""
from s_4_fit import *
rng = np.random.default_rng(171); d, A, B = load()
for foot, a0 in FOOT.items():
    for n, kw in (('fresh sets', dict(sets=SETS[:3])), ('speed held', dict(ex=('x',))), ('densest tenth out', dict(keep=d.dm < d.dm.quantile(.9)))):
        R = Run(d, A, B, a0, **kw); v = R.value(which=(0, 1)); s = R.errors(rng, 200, 200, 60)[:, :2]; e = np.sqrt(s.max(0) ** 2 + .05 ** 2 + .003 ** 2)
        print('%-9s %-18s full %+.3f +- %.3f, %.2f e below 0.56; far %+.3f +- %.3f, %.2f e below 0.68; four errors of far %s' % (foot, n, v[0], e[0], (.56 - v[0]) / e[0], v[1], e[1], (.68 - v[1]) / e[1], s[:, 1].round(3)), flush=True)
