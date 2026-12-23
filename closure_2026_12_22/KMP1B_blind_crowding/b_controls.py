"""Controls C1 to C3 (PAGE.md section 7). Only shuffled or made-up misses are ever sloped here."""
import sys, json, os, time
import numpy as np
from b_lib import *
foot = sys.argv[1]; small = len(sys.argv) > 2; a0 = A0[foot]
n1, n2, n3 = (6, 4, 3) if small else (200, 100, 100)
log = Log(('scratch/' if small else '') + 'b_controls_%s.out' % foot); R = {}
big = Big(); P = [Prep(load(k), k, a0, big) for k in 'FA']; rng = np.random.default_rng(2024)
log('controls,', foot, ': 2MRS galaxies brighter than -24:', big.n)
for p in P: log(p.tel, 'discs', len(p.d), 'used', p.use.sum(), 'median S %.3f' % np.median(p.S), 'median spread %.4f' % np.median(p.s), 'mean N %.2f' % p.N[p.use].mean(), 'own entries', sum(map(bool, p.own)), 'std y %.3f' % p.y[p.use].std())
dr = pairdraws(P[0].pos[P[0].use], P[1].pos[P[1].use])
SL = [p.slope(draws=d, u=np.zeros(len(p.e))) for p, d in zip(P, dr)]       # design only: no real miss inside
def fake(p, q):
    """shuffled misses put back on the fitted terms, slope planted in the miss itself, all taken out anew"""
    y = np.where(p.use, p.y, np.log10(2.))
    e = p.X@p.b + p.u_[perm(p.g, rng)]*p.s + q*p.S*y
    b, r, s = robust(p.X, e, p.k); return demean(np.clip(r/s, -p.cut, p.cut), p.g), s
def one(q):
    """q, error for F, A, both; the design keeps the first spread (it moves by about a per cent)"""
    o = []; B = []; H = []
    for s, p in zip(SL, P):
        u, sp = fake(p, q); u = (u*sp/p.s)[p.use]
        b = s.bq(u); h = s.shuf(200, seed=int(rng.integers(1 << 30)), u=u); o.append([s.q(u), max(np.median(b.std(1)), h.std())]); B.append(b); H.append(h)
    w = np.array([1/x[1]**2 for x in o]); w /= w.sum()
    o.append([w[0]*o[0][0]+w[1]*o[1][0], max(np.median((w[0]*B[0]+w[1]*B[1]).std(1)), (w[0]*H[0]+w[1]*H[1]).std())])
    return o
nm = ['FASHI', 'ALFALFA', 'both']; t0 = time.time()
def table(tag, r, q0):
    r = np.array(r); R[tag] = r.tolist()
    for i in range(3):
        q, e = r[:, i, 0], r[:, i, 1]; z = q/e
        log('  %-10s %-8s mean q %+.4f +- %.4f  scatter %.4f  mean error %.4f  |z|>3: %d  |z|>=3: %d of %d%s' % (tag, nm[i], q.mean(), q.std()/len(q)**.5, q.std(), e.mean(), (abs(z) > 3).sum(), (abs(z) >= 3).sum(), len(z), '' if q0 == 0 else '  share back %.3f' % (q.mean()/q0)))
log('C1'); table('C1', [one(0) for _ in range(n1)], 0)
log('C2'); table('C2+', [one(.1) for _ in range(n2)], .1); table('C2-', [one(-.1) for _ in range(n2)], -.1)
log('seconds', round(time.time()-t0))
log('C3: the law exact at the listed distances, cz disturbed by 250 sqrt(1+n) km/s (the spread is capped at 800)')
import copy
def sky(p, move, rg):
    d = p.d.copy(); ll0 = loglaw(d.lms.values, d.lmhi.values, a0)
    r = p.u_*p.s; e = np.empty(len(d))
    for i in np.unique(p.k):
        k = np.where(p.k == i)[0]; e[k] = rg.choice(r[k], len(k))
    lv = ll0 + e
    dv = rg.normal(size=len(d))*np.minimum(250*np.sqrt(1+p.n), 800) if move else np.zeros(len(d))
    D = np.maximum(d.D.values + dv/70., 1.); f = 2*np.log10(D/d.D.values)
    d['D'] = D; d['lms'] += f; d['lmhi'] += f; d['mb'], d['x'] = mbx(d.lms, d.lmhi)
    c = ((D > 15) & (d.mb >= 9) & (d.mb <= 11.5) & (d.lmhi > 7)).values; d = d[c].reset_index(drop=True)
    ll, S = forecast(d, p.tel, a0); X, k = design(d, d.x.values); g = groups(d); u, s, b = takeout(X, k, g, lv[c]-ll)
    use = ((D >= 20) & (D <= 120))[c]; own = [o for o, y in zip(p.own, c) if y]
    N = big.count(unit(d.ra, d.dec), D[c], own); n, _ = overmean(N, D[c], use); y = np.log10(1+n)
    return Slope(u[use], y[use], S[use], s[use], X[use], g[use], None, boot=False).q()
from b_lib import Slope
ec = R['C1']; w = np.array([1/np.mean([x[i][1] for x in ec])**2 for i in range(2)]); w /= w.sum()
for tag, mv in (('moved', True), ('unmoved', False)):
    r = np.array([[sky(p, mv, rng) for p in P] for _ in range(n3)]); r = np.c_[r, r@w]; R['C3 '+tag] = r.tolist()
    for i in range(3): log('  C3 %-8s %-8s mean q %+.4f +- %.4f  scatter of skies %.4f' % (tag, nm[i], r[:, i].mean(), r[:, i].std()/len(r)**.5, r[:, i].std()))
log('seconds', round(time.time()-t0)); log.close()
json.dump(R, open(os.path.join(HERE, ('scratch/' if small else '')+'b_controls_%s.json' % foot), 'w'))
