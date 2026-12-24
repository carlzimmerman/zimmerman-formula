"""Part A, made-up pairs only: planted k^2 and what comes back. No real direction against the ellipse is formed."""
import sys, time
from dirs2 import *
t0 = time.time()
nm = int(sys.argv[1]) if len(sys.argv) > 1 else 10
v, ps = setup()
cf = align((ps, v))
print('sharp old strong pairs', len(v), 'middle', round(np.median(v), 3))
print('c(v) at .1 .3 .5 .7 .9 1.1 1.5:', np.round(cf(np.array([.1, .3, .5, .7, .9, 1.1, 1.5])), 3))
nw = newton_speeds()
print('Newton middles', {k: (len(x), round(np.median(x), 3)) for k, x in nw.items()})
lg = fit_speed_law(v)
x = np.linspace(.001, 3.2, 3200)
p = x * np.exp(lg(x)); p /= p.sum(); c = np.cumsum(p)
print('speed law percentiles 5 25 50 75 95: fit', [round(x[np.searchsorted(c, u)], 3) for u in (.05, .25, .5, .75, .95)], 'data', np.round(np.percentile(v, [5, 25, 50, 75, 95]), 3))
tab = Table(lg)
rng = np.random.default_rng(11)
print('table', round(time.time() - t0, 1), 's', flush=True)
LS = ('N', 'cN')
PP = {}
for L in LS:
    P = load(L); P = cut(P, P['strong'])
    e, n, de, dn = relmotion(P)
    PP[L] = (P, (de - e, dn - n))
R = {}
for name, k2, iso in (('k=1', 1, 0), ('k=1.25', 1.5625, 0), ('k=1.5', 2.25, 0), ('k=2', 4, 0), ('k=1 + alike as 1.5', 1, 1.25), ('k=1 + alike as 2', 1, 3)):
    r = []
    for i in range(nm):
        w = []
        for L in LS:
            P, off = PP[L]
            ex, ny = made_up(P, lambda m, t: rng.choice(v, m), cf, off, rng, k2, iso)
            LL = curve(P, ex, ny, off, tab, cf).sum(0)
            w.append(LL)
        r.append([best(w[0])[0], best(w[1])[0], best(w[0] + w[1])[0], best(w[0] + w[1])[1]])
    r = np.array(r)
    print('%-20s true k2 %.2f  N %.2f sd %.2f | cN %.2f sd %.2f | both %.2f sd %.2f (own error %.2f), mean error %.2f' % (
        name, k2, r[:, 0].mean(), r[:, 0].std(ddof=1), r[:, 1].mean(), r[:, 1].std(ddof=1), r[:, 2].mean(), r[:, 2].std(ddof=1), r[:, 3].mean(), r[:, 2].std(ddof=1) / nm ** .5), round(time.time() - t0), 's', flush=True)
