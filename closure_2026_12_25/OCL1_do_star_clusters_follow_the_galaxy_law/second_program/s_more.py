"""Attacks: how much hangs on the doubles; a reading of the middle star that has no doubles model; slopes again; RV with the same tool.
usage: s_more.py mock | real | slope"""
import sys
_a = sys.argv[1]; sys.argv = [sys.argv[0]]
from s_lib import *
from s_lib import _x, _w
def core(us, es, ln, ll, nboot=150, seed=2):
    """A for which half of all stars lie within 0.6745 total widths of their cluster's middle star. Doubles, strays and scatter LEFT IN: an upper limit"""
    g = np.linspace(-1, 2.5, 141); s2 = (10**(ln+g[:, None]*(ll-ln)))**2; X = [(u-np.median(u))**2*len(u)/(len(u)-1.) for u in us]
    I = np.array([(x[None] < .455*(s[:, None]+e[None]**2)).sum(1) for x, e, s in zip(X, es, s2.T)]); n = np.array([len(u) for u in us]); r = np.random.default_rng(seed)
    f = lambda i: np.interp(.5, I[i].sum(0)/n[i].sum(), g)
    return f(np.arange(len(n))), np.std([f(r.integers(0, len(n), len(n))) for _ in range(nboot)])
def prof(nm, us, es, sp):
    r = fitA(us, es, sp, foot=('canonical',), nboot=0)['canonical']; c = r['cu'].sum(0); L = c.max((0, 1)); c0 = core(us, es, np.log10(sp['newton']), np.log10(sp['canonical']))
    print('%-30s middle-star A %.2f +- %.2f | share of doubles: A (chance loss)' % (nm, *c0), ' '.join('%.1f: %.2f (%.1f)' % (FS[j], AG[c[:, :, j].max(1).argmax()], L.max()-L[j]) for j in range(0, 13, 2)), 'shape %.2f' % shape(us, es, fitA(us, es, sp, foot=('canonical',), nboot=0)['w'], 2)[0], flush=True)
if _a == 'mock':
    from s_mock import make, sp
    for j, (nm, kw) in enumerate([('law', dict(truth='law')), ('newton', dict(truth='newton')), ('newton + 0.2', dict(truth='newton', extra=.2)), ('newton+0.2, scatter .16, dm .55', dict(truth='newton', extra=.2, scat=.16, recipe='dm', fd=.55)),
            ('law, soft cut 1.0, dm .55', dict(truth='law', trim=1., soft=True, recipe='dm', fd=.55)), ('law, soft 1.0, scat .16, dm .55', dict(truth='law', trim=1., soft=True, recipe='dm', fd=.55, scat=.16))]):
        us, es, _ = make(np.random.default_rng(900+j), **kw); prof(nm, us, es, sp)
else:
    T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE'))
    def data(cl=None, extra=None, nmin=20):
        ids, sel = choose(T, S, cl=cl, extra=extra, nmin=nmin); O = [across(S, x, T['dist50'][i]) for i, x in zip(ids, sel)]
        return ids, [o['u'] for o in O], [1.1*o['eu'] for o in O]
if _a == 'real':
    for nm, kw in (('REAL small', {}), ('REAL older than 100 Myr', dict(cl=T['logAge50'] > 8)), ('REAL younger than 30 Myr', dict(cl=T['logAge50'] < 7.477)), ('REAL membership above 0.8', dict(extra=S['Prob'] > .8))):
        ids, us, es = data(**kw); sp = speeds(T, ids); prof(nm, us, es, sp)
        print('      alt middle-star A %.2f +- %.2f; mass quartered (canonical) %.2f +- %.2f' % (*core(us, es, np.log10(sp['newton']), np.log10(sp['alt'])), *core(us, es, *[np.log10(speeds(T, ids, fm=.25)[k]) for k in ('newton', 'canonical')])))
    i2, s2 = choose(T, S, None, nmin=5); m = dict(zip(i2, s2))
    for cut, nmin, small in ((.3, 8, None), (.5, 8, None), (1., 10, None), (1.5, 8, True)):
        ids, sel = choose(T, S, small, nmin=nmin, ecut=9, extra=np.isfinite(S['RV']) & (S['e_RV'] < cut)); w, ew, u, eu, idk = [], [], [], [], []
        for i, x in zip(ids, sel):
            if i not in m: continue
            o = across(S, m[i], T['dist50'][i]); c = basis(S['RA_ICRS'][m[i]], S['DE_ICRS'][m[i]])[0].mean(0); c /= np.linalg.norm(c); _, a0, dd = basis(np.degrees(np.arctan2(c[1], c[0])), np.degrees(np.arcsin(c[2])))
            V = o['V'][0]*a0+o['V'][1]*dd+o['V'][2]*c; w.append(S['RV'][x]-basis(S['RA_ICRS'][x], S['DE_ICRS'][x])[0]@V); ew.append(S['e_RV'][x]); u.append(o['u']); eu.append(1.1*o['eu']); idk.append(i)
        sp = speeds(T, idk); l = [np.log10(sp[k]) for k in ('newton', 'canonical')]
        print('RV e<%.1f %s %d clusters %d stars: middle-star A along %.2f +- %.2f, RV errors x1.2 %.2f; across, same clusters %.2f +- %.2f' % (cut, 'small' if small else 'all', len(idk), sum(map(len, w)), *core(w, ew, *l), core(w, [1.2*e for e in ew], *l, 2)[0], *core(u, eu, *l)), flush=True)
if _a == 'slope':
    from scipy.optimize import minimize
    ids, us, es = data(); sp = speeds(T, ids); L = fitA(us, es, sp, nboot=0)['L']; n = len(ids); a, b = np.log10(T['MassJ'][ids]), np.log10(T['r50Jpc'][ids]); X = np.stack([np.ones(n), a-a.mean(), b-b.mean()], 1); Y = np.arange(n)[:, None]
    def nll(p, w):
        q = np.clip(((X@p[:3])[:, None]+np.exp(p[3])*_x-LS[0])/(LS[1]-LS[0]), 0, 79.99); j = q.astype(int); f = q-j; y = L[Y, j]*(1-f)+L[Y, j+1]*f; t = y.max(1); return -np.sum(w*(t+np.log((np.exp(y-t[:, None])*_w).sum(1))))
    p0 = np.array([-.5, .3, -.1, -1.8]); sx = np.vstack([p0]+[p0+.2*np.eye(4)[k] for k in range(4)]); f = lambda w: minimize(nll, p0, args=(w,), method='Nelder-Mead', options=dict(initial_simplex=sx, maxiter=600, fatol=.01, xatol=.002)).x
    p = f(np.ones(n)); r = np.random.default_rng(4); bs = np.std([f(np.bincount(r.integers(0, n, n), minlength=n)) for _ in range(100)], 0); print('slope with mass %.2f +- %.2f, with size %.2f +- %.2f' % (p[1], bs[1], p[2], bs[2]))
