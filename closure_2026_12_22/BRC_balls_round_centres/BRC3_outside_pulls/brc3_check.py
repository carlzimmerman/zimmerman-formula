"""BRC3 checks before any real disc: python3 -B brc3_check.py -> brc3_check.out. Plan: CANDIDATES.md section 6. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import brc3_lib as B, numpy as np, math, os, sys, time
O = open(os.path.join(B.HERE, "brc3_check.out"), "w"); BAD = 0; t0 = time.time()
def P(s): print(s, flush=True); print(s, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
a0 = B.A0["canonical"]; GK = B.GK
P("BRC3 checks. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
# 1. lone point
t1 = B.law(B.YY, 1.) - B.YY; t2 = np.maximum(B.law(B.SIGMA * B.YY, 1.) - B.YY, 0); k = (B.YY > 1e-8) & (B.YY < 1e3); e = np.abs((B.HT + B.push(B.HT)) / t1 - 1)[k].max(); ck(e < 1e-3, f"lone point, T1: pull plus push is law(b) - b within {e:.1e} for b/a0 1e-8 to 1e3; H over it at 1e-4, 1e-2, 1, 100: {np.interp(np.log([1e-4,1e-2,1,100]), B.LY, B.HT/t1).round(3)}")
g2 = B.KT + B.push(B.KT); on = B.SIGMA / (1 - B.SIGMA); o_ = (B.YY > 1e-8) & (B.YY < .03); P(f"INFO lone point, T2 (sigma {B.SIGMA}): switches on below N = {on:.4f} a0; wanted pull met within {np.abs(g2/np.maximum(t2,1e-30)-1)[o_].max():.1e} below 0.03 a0; no bracket >= 0 can cancel D's own push inside: left over at N = 0.0526, 0.1, 0.3, 1, 10 a0: {np.interp(np.log([.0526,.1,.3,1,10]), B.LY, g2-t2).round(4)} a0 (largest wanted pull {t2.max():.4f} a0)")
def cfg(m, x, v, cold=None):
    """points of ordinary matter m at x (each its own mover), layers of cold behind the same mover if cold"""
    X, M, V, T, W = [], [], [], [], []
    for j, (a, b) in enumerate(zip(m, x)):
        X.append(b); M.append(a); V.append(v); T.append(0); W.append(j)
        if cold: 
            L, S = B.gauss(a * cold)
            for l, s in zip(L, S): X.append(b); M.append(l); V.append(s); T.append(1); W.append(j)
    return np.array(X, float), np.array(M), np.array(V, float), np.array(T), np.array(W)
# lone point through the engine: a speck beside it
for term, tg in ((1, t1), (2, t2)):
    r = []
    for d in (30., 100., 300., 1000.): x, m, v, t, w = cfg([1e10, 1.], [[0, 0, 0], [d, 0, 0]], .01); F = B.balls(x, m, v, t, w, x[:1], term, X_=(0.,), feet=("canonical",), h=.025, rmin=1., rmax=60 * d, xd=x[1], hx=0, every=True, eps=.025)[0][0, 0]; r.append(-F[1, 0] / a0 / np.interp(math.log(GK * 1e10 / d ** 2 / a0), B.LY, tg if term == 1 else g2))
    ck(max(abs(np.array(r) - 1)) < .02, f"engine, speck at 30, 100, 300, 1000 kpc of a lone 1e10 Msun point, T{term}: pull over the law's {np.round(r,4)}")
# 2. two points, deep, X = 0
a_ = 1e-6; 
for q in (.99, .97, .9, .75, .5, .1, .01):
    r = []
    for d in (50., 200.): x, m, v, t, w = cfg([1e9, q * 1e9], [[0, 0, 0], [d, 0, 0]], .01); F = B.balls(x, m, v, t, w, x, 1, X_=(0.,), feet=(a_,), h=.025, rmin=.02 * d, rmax=100 * d, xd=x[1], every=True, eps=.025)[0][0, 0]; r.append(-F[1, 0] / (2 / 3 * math.sqrt(GK * a_) * (m.sum() ** 1.5 - (m ** 1.5).sum()) / d)); r.append(abs(F.sum(0)[0] / F[1, 0]))
    ck(abs(r[0] - 1) < .02 and abs(r[2] - 1) < .02 and max(r[1], r[3]) < 1e-3, f"two points, masses 1 and {q}, deep: force over the exact two-body one at 50 and 200 kpc {r[0]:.4f} {r[2]:.4f}; sum of forces over one {max(r[1],r[3]):.0e}; pull on the lighter over a speck's {(1+q)**1.5/q/1.5-(1+q**1.5)/q/1.5:.3f} by hand")
# 3. slope of the energy, random groups with halos
rng = np.random.default_rng(3)
for term in (1, 2):
    dev, sums, tot = [], [], 0
    for trial in range(12):
        J = 6; mb = 10 ** rng.uniform(8.5, 10.8, J); xb = rng.normal(0, 150, (J, 3)); X, M, V, T, W = [], [], [], [], []; mv = 0
        for j in range(J):
            X.append(xb[j]); M.append(mb[j]); V.append(2 * B.rd(mb[j]) ** 2); T.append(0); W.append(2 * j if j < 3 else 6)
            for l, s in zip(*B.gauss(mb[j])): X.append(xb[j]); M.append(l); V.append(s); T.append(1); W.append(2 * j + 1 if j < 3 else 6)
        X, M, V, T, W = np.array(X), np.array(M), np.array(V), np.array(T), np.array(W); kw = dict(X_=(100.,) if term == 1 else (1.,), rmin=6., rmax=6000., every=True, energy=True, eps=.03); F, E, bad = B.balls(X, M, V, T, W, xb, term, h=.03, **kw); F = F[:, 0]; tot += bad; sums.append(np.abs(F.sum(1)).max() / np.abs(F).max())
        for mvr in (0, 1):
            e1 = [B.balls(X + s * 1.0 * np.outer(W == mvr, [1, 0, 0]), M, V, T, W, xb + (s * 1.0 * np.outer(np.arange(J) == mvr // 2, [1, 0, 0]) if mvr == 0 or term == 2 else 0), term, h=.005, **kw)[1][:, 0] for s in (1, -1)]; fd = (e1[0] - e1[1]) / 2; dev += list((F[:, mvr, 0] - fd) / np.abs(F[:, :6]).max((1, 2)))
    dev = np.abs(dev); ck(np.median(dev) < .005 and np.percentile(dev, 90) < .03, f"T{term}, 12 random groups of 6 with halos: slope at the working step (0.03) against differences of the energy at a fine one (0.005), over the largest force of the group: median {np.median(dev):.1e}, 90 per cent {np.percentile(dev,90):.1e}, worst {dev.max():.1e}; forces on all bodies sum to {max(sums):.1e} of the largest; peak searches that failed {tot}")
# 5. peaks by following against many starts
miss = more = n_ = 0
for trial in range(100):
    J = 8; mb = 10 ** rng.uniform(8.5, 11, J); xb = rng.normal(0, 200, (J, 3)); X, M, V, T = [], [], [], []
    for j in range(J):
        X.append(xb[j]); M.append(mb[j]); V.append(2 * B.rd(mb[j]) ** 2); T.append(0)
        for l, s in zip(*B.gauss(mb[j])): X.append(xb[j]); M.append(l); V.append(s); T.append(1)
    X, M, V, T = np.array(X), np.array(M), np.array(V), np.array(T)
    for term in (1, 2):
        lf = B.balls(X, M, V, T, np.full(len(M), -1), xb, term, h=.04, rmin=6., rmax=3000., every=True, life=True)[1]
        for r in (40., 120., 250., 500.): st = np.concatenate([xb, xb.mean(0) + rng.normal(0, 260, (200, 3))]); p = B.peaks(X, M, V, T, term, r, st); u = []; [u.append(q) for q in p[np.isfinite(p[:, 0])] if all(np.linalg.norm(q - z) > 1e-2 * r for z in u)]; a = int((lf > r).sum()); n_ += 1; miss += a < len(u); more += a > len(u)
ck(miss + more < .02 * n_, f"peaks followed against peaks from 208 starts, {n_} cases: too few {miss}, too many {more}")
# what is called ordinary and what cold must not matter to T2, also with the list's mean taken out
rng = np.random.default_rng(12); dv = []
for trial in range(12):
    J = 8; mb = 10 ** rng.uniform(8.5, 10.8, J); xb = rng.normal(0, 700, (J, 3)); xb[0] = 0; L_, S_ = B.gauss(mb); X = np.concatenate([xb] * 8); M = np.concatenate([mb] + list(L_)); V = np.concatenate([2 * B.rd(mb) ** 2] + list(S_)); W = np.full(len(M), -1); W[0] = 0; F = [B.balls(X, M, V, ty, W, xb, 2, X_=(1.,), offs=(-4.4,), means=mm, h=.02, eps=.02, rmin=6.)[0][0, 0, 0] for ty, mm in ((np.r_[np.zeros(J, int), np.ones(7 * J, int)], (.4, 4.)), (np.ones(8 * J, int), (.4, 4.)), (np.zeros(8 * J, int), (4., .4)))]; dv += [np.linalg.norm(F[k] - F[0]) / np.linalg.norm(F[0]) for k in (1, 2)]
ck(max(dv) < 1e-6, f"T2 gives the same pull whatever is called ordinary or cold, with the list's mean taken out: worst {max(dv):.1e}")
# halos
r = np.array([5, 10, 30, 60, 100, 150, 200, 300.]); from scipy.special import erf
for mb in (1e9, 1e10, 1e11): Lm, S = B.gauss(mb); z = r[:, None] / np.sqrt(2 * S[None]); g = (Lm * (erf(z) - 2 / math.sqrt(math.pi) * z * np.exp(-z * z))).sum(1); P(f"INFO halo of {mb:.0e}: M200 {B.halo(mb)[0]:.2e}, R200 {B.halo(mb)[2]:.0f} kpc; mass of the Gaussians over the counted one at {r.astype(int).tolist()} kpc: {(g/B.cold(r,mb)).round(3)}")
P(f"[{time.time()-t0:.0f} s] " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); sys.exit(BAD > 0)
