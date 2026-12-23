"""AFTER THE FACT: attempts to break the main number (PAGE.md section 9)."""
import sys, json, os
from b_lib import *
foot = sys.argv[1]; a0 = A0[foot]; log = Log('b_attack_%s.out' % foot); big = Big(); R = {}
log('ALL OF THIS IS AFTER THE FACT.', foot)
F, A = load('F'), load('A'); at = np.load(os.path.join(HERE, 'scratch', 'atlas.npy')); au = unit(at[:, 0], at[:, 1]); tr = cKDTree(au)
for d in (F, A):
    d['size'] = np.log10(d.d26*d.D); d['conc'] = np.log10(np.clip(d.rr/(30*d.d26), .02, 2)); d['shape'] = np.clip(np.log10(d.W20/d.W), 0, .6)
    d['sers'] = np.clip(d.sersic, .3, 6); d['zr'] = np.where((d.zm > 5) & (d.zm < 25), d.zm - 1.211*d.ebv, np.nan)
    d['lw1'] = np.where(d.w1 > 0, np.log10(np.maximum(d.w1, 1e-9)*d.D**2), np.nan)
    for sec, nmx in ((180, 'nb3'), (360, 'nb6')):
        v = d.cz.values; k = d.k.values
        d[nmx] = [any((j != kk) and not abs(at[j, 2]-vv) > 1000 for j in l) for l, kk, vv in zip(tr.query_ball_point(au[k], 2*np.sin(np.radians(sec/3600.)/2)), k, v)]
def mk(dF=F, dA=A, B=big, kF={}, kA={}, **k): return Prep(dF, 'F', a0, B, **{**k, **kF}), Prep(dA, 'A', a0, B, **{**k, **kA})
def put(tag, sl, names=('FASHI', 'ALFALFA', 'both')):
    r = result(sl); R[tag] = r; log('%-44s ' % tag + '  '.join('%s %+.4f +- %.4f z %+.2f n %d' % (n[:4], o['q'], o['err'], o['z'], o['n']) for n, o in zip(names, r)))
M = mk(); put('main', both(*M))
log('\nA. How do things go with y at fixed terms? (weighted slope of each thing on y, terms and groups out; dex or units per unit y)')
for c in ('lms', 'x', 'gr', 'size', 'conc', 'shape', 'sers', 'inc', 'snr'):
    o = []
    for p in M:
        u = p.use; v = p.d[c].values.astype(float); v = np.log10(v) if c == 'snr' else v
        X = p.X if c != 'x' else p.X[:, [i for i in range(p.X.shape[1]) if abs(np.corrcoef(p.X[:, i], p.d.x)[0, 1]) < .6]]
        Z = np.c_[p.y, np.ones(len(v)), X, dummies(p.g)][u]; b, _, _, _ = np.linalg.lstsq(Z, v[u], rcond=None); r = v[u]-Z@b
        yr = p.y[u]-Z[:, 1:]@np.linalg.lstsq(Z[:, 1:], p.y[u], rcond=None)[0]; o.append('%+.4f +- %.4f' % (b[0], r.std()/np.sqrt((yr**2).sum())))
    log('  %-6s FASHI %s  ALFALFA %s' % (c, *o))
log('\nB. More things taken out, or cut')
for ex in (('size',), ('conc',), ('sers',), ('shape',), ('gr', 'size', 'conc', 'sers', 'shape')): put('  out also: '+' '.join(ex), both(*mk(extra=ex)))
def inter(p):
    z = lambda v: (v-v.mean())/v.std(); m, x, t, L = [z(np.asarray(v, float)) for v in (p.d.mb, p.d.x, p.d.inc, np.log10(p.D))]
    p.X = np.c_[p.X, m*x, m*t, m*L, x*t, x*L, t*L, x**3, t**3]; p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
put('  products of the terms out', both(*[inter(p) for p in mk()]))
put('  no atlas neighbour in 180 arcsec, both', both(*mk(F[~F.nb3], A[~A.nb3]))); put('  no atlas neighbour in 360 arcsec, both', both(*mk(F[~F.nb6], A[~A.nb6])))
put('  tilt 45-60 only', both(*mk(F[F.inc < 60], A[A.inc < 60]))); put('  tilt 65-80 only', both(*mk(F[F.inc >= 65], A[A.inc >= 65])))
put('  bluer half (g-r under 0.5)', both(*mk(F[F.gr < .5], A[A.gr < .5]))); put('  redder half', both(*mk(F[F.gr >= .5], A[A.gr >= .5])))
k = [(p.use & ~((np.abs(p.S/p.S.mean()-1) > .5))) for p in M]
def drop(p): r = p.e-p.X@p.b; return np.abs(r/p.s) <= 3
o = [drop(p) for p in M]; put('  discs beyond 3 spreads dropped, not clipped', both(M[0], M[1], M[0].use & o[0], M[1].use & o[1]))
put('  no cut at all', both(*mk(cut=1e6)))
q = F.sort_values('snr', ascending=False).drop_duplicates(['ra', 'dec']); put('  two radio sources on one galaxy: one kept', both(*mk(q)))
log('\nC. Star mass in other ways (each scaled to the page\'s mass by a straight line in its own light)')
def alt(d, c):
    v = d[c].values if c == 'lw1' else -0.4*d[c].values+2*np.log10(d.D.values); ok = np.isfinite(v); b = np.polyfit(v[ok], d.lms.values[ok], 1); r = d.lms.values-np.polyval(b, v); ok &= np.abs(r) < .5
    return d[ok], np.polyval(b, v)[ok]
for c in ('zr', 'lw1'):
    (f, l1), (a, l2) = alt(F, c), alt(A, c); log('   ', c, 'kept', len(f), len(a), 'scatter against page mass %.3f %.3f' % (np.std(l1-f.lms), np.std(l2-a.lms)))
    put('  star mass from '+{'zr': 'z light', 'lw1': '3.4 micron light'}[c], both(*mk(f, a, kF=dict(lms=l1), kA=dict(lms=l2))))
for c1 in (0.0, 1.1, 1.5):
    f = lambda d: d.lms.values+(c1-NUM['star_light']['c1'])*(d.gr.values-.6); put('  colour slope of star mass %.1f' % c1, both(*mk(kF=dict(lms=f(F)), kA=dict(lms=f(A)))))
for s in (-.1, .1): put('  all star masses %+.1f dex' % s, both(*mk(kF=dict(lms=F.lms.values+s), kA=dict(lms=A.lms.values+s))))
log('\nD. Widths, gas')
def w20(p, c0=0):
    t = p.d.W20.values/p.d.W.values; ok = np.isfinite(t) & (t > .9) & (t < 3); p.e = p.e + np.where(ok, np.log10(np.where(ok, t, 1)), 0); p.X = np.c_[p.X, np.log10(p.d.W.values)*0+(~ok)] if (~ok).sum() > 5 else p.X
    p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
put('  W20 in place of W50', both(*[w20(p) for p in mk()]))
def eddy(p, n=3):
    """the move of the masses worked out inside each third of crowding"""
    c = np.digitize(p.n, np.quantile(p.n[p.use], [1/3, 2/3])); d = p.d; e = np.empty(len(d)); S = p.S.copy()
    for i in range(3): k = c == i; l, S[k] = forecast(d[k], p.tel, a0); e[k] = p.lv[k]-l
    p.S = S; p.e = e; p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
put('  mass moves inside each third of crowding', both(*[eddy(p) for p in mk()]))
def noed(p): p.e = p.lv-forecast(p.d, p.tel, a0, move=False)[0]; p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
put('  masses not moved at all', both(*[noed(p) for p in mk()]))
log('\nE. Big galaxies: another limit')
for MK, hi in ((-23.5, 110), (-24.5, 120)):
    B = Big(MK); P = mk(B=B); put('  M_K < %.1f, to %d Mpc, N mean %.1f' % (MK, hi, P[0].N[P[0].use].mean()), both(P[0], P[1], P[0].use & (P[0].D <= hi), P[1].use & (P[1].D <= hi)))
def cyl(p, Rp=8., dv=1000.):
    c = big.cz; o = np.empty(len(p.D)); u = unit(p.d.ra, p.d.dec)
    for i in range(len(o)):
        l = np.array(big.sky.query_ball_point(u[i], 2*np.sin(min(Rp/p.D[i], 1)/2)), int); k = l[np.abs(c[l]-p.d.cz.values[i]) <= dv] if len(l) else []
        o[i] = len(k)-sum(j in k for j in p.own[i])
    return np.log10(1+overmean(o, p.D, p.use)[0])
for dv in (500, 1000, 2000): put('  cylinder 8 Mpc across the sky, +-%d km/s' % dv, both(M[0], M[1], yf=cyl(M[0], dv=dv), ya=cyl(M[1], dv=dv)))
log('\nF. Distance')
def recmb(d):
    L, B = np.radians(264.02), np.radians(48.25); ad, dd = 167.942, -6.944
    D = (d.cz.values+369.8*(unit(d.ra, d.dec)@unit(np.array([ad]), np.array([dd]))[0]))/70; d = d.copy(); f = 2*np.log10(np.maximum(D, 1)/d.D.values)
    d['D'] = np.maximum(D, 1); d['lms'] += f; d['lmhi'] += f; d['mb'], d['x'] = mbx(d.lms, d.lmhi); return d[(d.D > 15) & (d.mb >= 9) & (d.mb <= 11.5)]
fc, ac = recmb(F), recmb(A); log('   listed minus cz/70: FASHI median %+.1f, scatter %.1f; ALFALFA %+.1f, %.1f Mpc' % tuple(v for a, b in ((F, fc), (A, ac)) for v in (np.median((a.D-b.D).dropna()), (a.D-b.D).dropna().std())))
put('  disc distance = cz(CMB)/70', both(*mk(fc, ac)))
Dc = lambda d: np.linalg.norm(pos(d)[:, None]-(unit(np.array([187.7]), np.array([12.4]))*16.5)[None], axis=2)[:, 0]
put('  only discs farther than 30 Mpc from Virgo', both(M[0], M[1], *[p.use & (Dc(p.d) > 30) for p in M]))
coma = lambda p: np.linalg.norm(p.pos-unit(np.array([194.95]), np.array([27.98]))*102., axis=1) > 20
put('  Coma (20 Mpc round it) left out', both(M[0], M[1], *[p.use & coma(p) for p in M]))
def off(p, amp, cap, inf, rg):
    """law exact, disturbed cz; returns made-up q (as C3) with other motions"""
    d = p.d.copy(); r = p.u_*p.s; e = np.empty(len(d))
    for i in np.unique(p.k): k = np.where(p.k == i)[0]; e[k] = rg.choice(r[k], len(k))
    lv = loglaw(d.lms.values, d.lmhi.values, a0)+e; dv = rg.normal(size=len(d))*np.minimum(amp*np.sqrt(1+p.n), cap)+inf*p.los
    D = np.maximum(d.D.values+dv/70, 1); f = 2*np.log10(D/d.D.values); d['D'] = D; d['lms'] += f; d['lmhi'] += f; d['mb'], d['x'] = mbx(d.lms, d.lmhi)
    c = ((D > 15) & (d.mb >= 9) & (d.mb <= 11.5) & (d.lmhi > 7)).values; d = d[c].reset_index(drop=True); ll, S = forecast(d, p.tel, a0); X, k = design(d, d.x.values); g = groups(d)
    u, s, b = takeout(X, k, g, lv[c]-ll); use = ((D >= 20) & (D <= 120))[c]; N = big.count(unit(d.ra, d.dec), D[c], [o for o, y in zip(p.own, c) if y]); y = np.log10(1+overmean(N, D[c], use)[0])
    return Slope(u[use], y[use], S[use], s[use], X[use], g[use], None, boot=False).q()
bx = big.u*big.D[:, None]
for p in M:
    u = unit(p.d.ra, p.d.dec); l = big.tree.query_ball_point(p.pos, 8.); v = np.zeros((len(u), 3))
    for i, j in enumerate(l):
        j = [a for a in j if a not in p.own[i]]
        if j: c = bx[j].mean(0)-p.pos[i]; v[i] = c/max(np.linalg.norm(c), 2.)
    p.los = (v*u).sum(1)*np.minimum(np.sqrt(p.n), 2)
rg = np.random.default_rng(77)
w = np.array([1/r['err']**2 for r in R['main'][:2]]); w /= w.sum()
for tag, a in (('250 sqrt(1+n), cap 800 (C3)', (250, 800, 0)), ('500 sqrt(1+n), cap 1600', (500, 1600, 0)), ('250 and 300 sqrt(n) infall', (250, 800, 300))):
    q = np.array([[off(p, *a, rg) for p in M] for _ in range(60)]); qb = q@w; R['motion '+tag] = [q.mean(0).tolist(), qb.mean()]; log('  made-up skies, motions %-30s F %+.4f  A %+.4f  both %+.4f +- %.4f' % (tag, *q.mean(0), qb.mean(), qb.std()/60**.5))
log('\nG. The real 2MRS sky turned about the poles by 200 random angles (15 to 345 deg): an outside error')
U = [p.use for p in M]; rot = []
for a in rg.uniform(15, 345, 200):
    t = np.radians(a); m = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]]); o = []
    for p, u in zip(M, U):
        N = np.zeros(len(u)); N[u] = big.count(unit(p.d.ra, p.d.dec)[u]@m, p.D[u], None); y = np.log10(1+overmean(N, p.D, u)[0]); o.append(p.slope(y=y, boot=False).q())
    rot.append(o)
rot = np.array(rot); rb = rot@w; qs = [r['q'] for r in R['main']]; R['turned'] = [rb.mean(), rb.std()]
for n, r, q in zip(('FASHI', 'ALFALFA', 'both'), (rot[:, 0], rot[:, 1], rb), qs): log('  %-8s mean %+.4f scatter %.4f; real q %+.4f is %.2f of it from the mean; as far below: %d of 200' % (n, r.mean(), r.std(), q, (q-r.mean())/r.std(), (r <= q).sum()))
log('\nH. Pieces of sky and signal'); 
for lo, hi in ((0, 90), (90, 180), (180, 270), (270, 360)):
    try: put('  right ascension %d-%d' % (lo, hi), both(M[0], M[1], *[p.use & (p.d.ra.values >= lo) & (p.d.ra.values < hi) for p in M]))
    except Exception as e: log('  right ascension', lo, hi, 'not done:', type(e).__name__)
put('  FASHI south / ALFALFA', both(M[0], M[1], M[0].use & (M[0].d.dec.values < 32.375), M[1].use)); put('  FASHI north / ALFALFA', both(M[0], M[1], M[0].use & (M[0].d.dec.values > 32.375), M[1].use))
N = Prep(load('N'), 'N', a0, big)
o = result([N.slope()])[0]; m = R['main'][0]; log('  fresh minus FASHI main: %+.4f, %.2f joint errors' % (o['q']-m['q'], (o['q']-m['q'])/np.hypot(o['err'], m['err']))); log('  fresh spread %.4f against %.4f' % (np.median(N.s), np.median(M[0].s)))
nx = load('N'); nx = nx[nx.W.gt(0)]; al = pd.concat([F, load('N')], ignore_index=True); p = Prep(al, 'F', a0, big); put('  FASHI snr 8 and up, one sample', [p.slope()], ('all',))
for lo, hi in ((8, 11), (11, 15), (15, 20), (20, 30), (30, 1e9)):
    s = p.d.snr.values; put('    of it, snr %g-%g' % (lo, hi), [p.slope(p.use & (s >= lo) & (s < hi))], ('snr',))
log.close(); json.dump(R, open(os.path.join(HERE, 'b_attack_%s.json' % foot), 'w'), indent=1)
