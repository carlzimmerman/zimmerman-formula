"""Voting rows, placebos and information rows (PAGE.md section 8)."""
import sys, json, os
from b_lib import *
foot = sys.argv[1]; a0 = A0[foot]; assert os.path.exists(os.path.join(HERE, 'b_main.json'))
log = Log('b_rows_%s.out' % foot); big = Big(); R = {}
F, A = load('F'), load('A'); mk = lambda dF=F, dA=A, B=big, kF={}, kA={}, **k: (Prep(dF, 'F', a0, B, **{**k, **kF}), Prep(dA, 'A', a0, B, **{**k, **kA}))
M = mk()
def put(tag, sl, names=('FASHI', 'ALFALFA', 'both')):
    r = result(sl); R[tag] = r
    for n, o in zip(names, r): log('%-34s %-8s %s' % (tag, n, fmt(o)))
put('main again', both(*M))
# r1: terms, group levels, S and S y in one robust fit on the discs of 20 to 120 Mpc
def joint(p):
    d = p.d[p.use].reset_index(drop=True); X, k = design(d, d.x.values); g = groups(d); S, y = p.S[p.use], p.y[p.use]
    Z = np.c_[S*y, S, X, dummies(g)]; b, r, s = robust(Z, p.e[p.use], k); u = Z@b/s + np.clip(r/s, -3, 3)
    class Q: pass
    q = Q(); q.d = d; q.pos = pos(d); q.use = np.ones(len(d), bool)
    q.slope = lambda use, yy, uu, draws: Slope(u, y, S, s, X, g, q.pos, draws=draws); return q
put('r1 one fit', both(joint(M[0]), joint(M[1])))
put('r2 stronger signal', both(*mk(F[F.snr >= 30], A[A.snr >= 24])))
put('r3 tilt 60-80', both(*mk(F[F.inc >= 60], A[A.inc >= 60])))
put('r4 no dec step', both(*mk(stepdec=False, byside=False)))
put('r5 dec, dec2 out', both(*mk(dec2=True)))
put('r6 cut 2.5', both(*mk(cut=2.5)))
def far(p, lo, hi):
    u = p.use & (p.D >= lo) & (p.D <= hi); n, _ = overmean(p.N, p.D, u); return u, np.log10(1+n)
def sub(us, ys=(None, None), P=M): return both(P[0], P[1], us[0], us[1], ys[0], ys[1])
z = [far(p, 60, 120) for p in M]; put('r7 beyond 60 Mpc', sub([a for a, _ in z], [b for _, b in z]))
for t, c in (('r8 logMsM', 'lmsM'), ('r9 logMsT', 'lmsT')):
    q = A[np.isfinite(A[c])]; log('  ', c, 'known for', len(q), 'of', len(A)); put(t, both(M[0], Prep(q, 'A', a0, big, lms=q[c].values)))
q = A[np.isfinite(A.col)]; put('r10 colour out', both(*mk(F, q, extra=('col',))))
put('r11 top tenth out', sub([p.use & (p.n <= np.quantile(p.n[p.use], .9)) for p in M]))
def ownin(p): N = big.count(unit(p.d.ra, p.d.dec), p.D, None); return np.log10(1+overmean(N, p.D, p.use)[0])
put('r12 own entry counted', sub([p.use for p in M], [ownin(p) for p in M]))
put('r13 log(n + half)', sub([p.use for p in M], [np.log10(p.n + .5/p.Nm) for p in M]))
def shift(p, dD):
    D = p.D + dD; u = p.use & (D >= 10) & (D <= 132); N = np.zeros(len(D)); N[u] = big.count(unit(p.d.ra, p.d.dec)[u], D[u], [o for o, k in zip(p.own, u) if k])
    return u, np.log10(1+overmean(N, p.D, u)[0])
for t, dD in (('p1 25 Mpc nearer', -25), ('p2 25 Mpc farther', 25)):
    z = [shift(p, dD) for p in M]; put(t, sub([a for a, _ in z], [b for _, b in z]))
    put(t+', real n, same discs', sub([a for a, _ in z]))
for lo, hi in ((20, 60), (60, 90), (90, 120)):
    z = [far(p, lo, hi) for p in M]; put('i1 %d-%d Mpc' % (lo, hi), sub([a for a, _ in z], [b for _, b in z]))
for Rr in (4, 16):
    put('i2 within %d Mpc' % Rr, sub([p.use for p in M], [np.log10(1+overmean(big.count(unit(p.d.ra, p.d.dec), p.D, p.own, Rr), p.D, p.use)[0]) for p in M]))
mb = [np.median(p.d.mb[p.use]) for p in M]; xx = [np.median(p.d.x[p.use]) for p in M]
put('i3 lighter', sub([p.use & (p.d.mb.values < m) for p, m in zip(M, mb)])); put('i3 heavier', sub([p.use & (p.d.mb.values >= m) for p, m in zip(M, mb)]))
put('i3 gas-poor', sub([p.use & (p.d.x.values < m) for p, m in zip(M, xx)])); put('i3 gas-rich', sub([p.use & (p.d.x.values >= m) for p, m in zip(M, xx)]))
log('i4 mean reading (dex of kappa) in six steps of n, weighted, both telescopes; error = scatter over root number')
ed = np.quantile(np.concatenate([p.n[p.use] for p in M]), np.arange(1, 6)/6); T = []
for i in range(6):
    w = np.concatenate([(p.S/p.s)[p.use]**2 for p in M]); r = np.concatenate([(p.u_*p.s/p.S)[p.use] for p in M]); n = np.concatenate([p.n[p.use] for p in M]); r = r-np.average(r, weights=w)
    c = np.digitize(n, ed) == i; m = np.average(r[c], weights=w[c]); T.append([np.median(n[c]), m, 1/np.sqrt(w[c].sum())]); log('  step %d  n middle %.2f  discs %d  reading %+.4f +- %.4f' % (i+1, T[-1][0], c.sum(), m, T[-1][2]))
R['i4'] = T
N = Prep(load('N'), 'N', a0, big); put('i5 fresh FASHI snr 8-15', [N.slope()], ('fresh',))
log.close(); json.dump(R, open(os.path.join(HERE, 'b_rows_%s.json' % foot), 'w'), indent=1)
