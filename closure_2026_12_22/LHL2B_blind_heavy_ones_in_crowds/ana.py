"""LHL2B: the statistic. y = ln width in 3 classes x 4 rings; S = the weighted middle-to-edge contrast that best tells t = 0 from t = 1.25, each class with its own free factor.
  python3 -B ana.py hist       histograms of the simulated skies
  python3 -B ana.py known      known answers (a) to (e), no real speed
  python3 -B ana.py real       DESI, once, after PLAN.md
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True
from sky import *; from desi import ring, clas; import wid; from scipy.interpolate import CubicSpline
W2 = (.5, .4); LG = []; BAD = []; NB = 100; T_ = np.array(TT); LET = {}
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
def bins(dv): return np.minimum((np.abs(dv) / wid.DB).astype(int), NB - 1)
def hist(shape, *ix): return np.bincount(np.ravel_multi_index(ix, shape), minlength=int(np.prod(shape))).reshape(shape).astype("f4")
def build():
    o = {}
    for kind in ("um", "wrong", "simba"):
        z = np.load(f"{OUT}/{kind}.npz"); A, v = z["A"], z["v"].astype(int); c = simba() if kind == "simba" else np.load(OUT + "/cat.npz"); X = c["P"] / float(c["L"]); q, t, h = A[:, 0].astype(int), A[:, 1].astype(int), A[:, 2].astype(int); cl, r, b = clas(A[:, 3]), ring(A[:, 4]), bins(A[:, 5]); rm = np.minimum((X * 3).astype(int), 2) @ np.array([1, 3, 9])
        nq, nt = q.max() + 1, t.max() + 1; o[kind + "_room"] = hist((nq, nt, 27, 4, 4, NB), q, t, rm[h], cl, r, b)
        k = q == 0; o[kind + "_view"] = hist((nt, NV, 4, 4, NB), t[k], v[k], cl[k], r[k], b[k])
        if kind == "um":
            for ax in range(3): o[f"half{ax}"] = hist((nt, 2, 4, 4, NB), t[k], (X[h[k], ax] >= .5).astype(int), cl[k], r[k], b[k])
    np.savez(OUT + "/hist.npz", **o)
_h = {}
def hs():
    if not _h: z = np.load(OUT + "/hist.npz"); _h.update({k: z[k] for k in z.files}); _h["n"] = {k: np.load(OUT + "/counts.npz")[k] for k in ("main", "own", "near", "far")}
    return _h
def w_(H, W=2000., w2=W2): return wid.fit(H, W, w2)[0]
def bias(n, p, W=2000., w2=W2, m=500, seed=5):
    """small-number shift of ln width in every cell"""
    rng = np.random.default_rng(seed); p = p[..., :int(W / wid.DB)]; o = np.zeros(n.shape)
    for i in np.ndindex(*n.shape):
        if n[i] > 0: q = p[i] / p[i].sum(); D = rng.multinomial(int(round(n[i])), q.astype(float) / q.astype(float).sum(), m); o[i] = w_(D, W, w2).mean() - w_(p[i][None], W, w2)[0]
    return o
def cov(n, W=2000., w2=W2, m=300, seed=6):
    """covariance of DESI's ln widths: whole crowds drawn from the box (main amount, t 0.5) at DESI's rates"""
    k = (seed, W, w2, n.tobytes())
    if k in LET: return LET[k]
    if "pairs" not in LET:
        z = np.load(OUT + "/um.npz"); A = z["A"]; s = (A[:, 0] == 0) & (A[:, 1] == 2); A, v = A[s], z["v"][s].astype(int); key = v * 100000 + A[:, 2].astype(int); o = np.argsort(key, kind="stable"); LET["pairs"] = (key[o], clas(A[o, 3]), ring(A[o, 4]), bins(A[o, 5]))
    key, c, r, b = LET["pairs"]; uq, st, ct = np.unique(key, return_index=True, return_counts=True); cc = c[st]; N = hist((4, 4), c, r); rt = n / N; top = rt.max(1); th = rt / top[:, None]; rng = np.random.default_rng(seed); Hs = []
    for _ in range(m):
        u = np.repeat(np.arange(len(uq)), rng.poisson(top[cc])); i = np.repeat(st[u], ct[u]) + np.concatenate([np.arange(x) for x in ct[u]]); i = i[rng.random(len(i)) < th[c[i], r[i]]]; Hs.append(hist((4, 4, NB), c[i], r[i], b[i]))
    LET[k] = np.cov(w_(np.array(Hs)[..., :int(W / wid.DB)], W, w2).reshape(m, 16).T); return LET[k]
def weights(C, d, use, outer=False):
    """w for the 16 cells: best contrast for the signal d with a free factor per class; outer: the plain mean of rings 3 and 4 is the factor"""
    ix = np.flatnonzero(use.ravel()); X = [((np.arange(16) // 4) == c).astype(float) for c in range(4) if use[c].any()]
    if outer: X += [((np.arange(16) == 4 * c + 2) * 1. - (np.arange(16) == 4 * c + 3)) for c in range(4) if use[c].any()]
    X = np.array(X).T[ix]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); a = d.ravel()[ix]; g = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ a); u = Ci @ (a - X @ g); w = np.zeros(16); w[ix] = u / (u @ a) * 1.25; return w
class Reader:
    """the box as a ruler: S of the box for every t; reads any set of ln widths"""
    def __init__(s, n, q="main", W=2000., w2=W2, use=None, outer=False, g=None, rooms=None, src="um_room"):
        s.W, s.w2 = W, w2; H = hs()[src][QN.index(q)]; H = H if rooms is None else H[:, rooms]; tot = H.sum(1); s.p = tot[2]; g = np.zeros(4) if g is None else np.array(g); s.use = np.zeros((4, 4), bool) if use is None else use
        if use is None: s.use[:3] = True
        s.bias = bias(n, s.p, W, w2); s.m = w_(tot, W, w2) + g; f = lambda m: CubicSpline(T_, m.reshape(len(T_), 16)); s.f = f(s.m); d = s.f(1.25) - s.f(0.)
        nr = H.shape[1]; J = np.array([w_(tot - H[:, i], W, w2) for i in range(nr)]).reshape(nr, len(T_), 16); s.J = J; x = J[:, 2] - J[:, 2].mean(0); s.Cb = (nr - 1) / nr * x.T @ x; s.C = cov(n, W, w2) + s.Cb; s.w = weights(s.C, d, s.use, outer); s.tt = np.linspace(-1, 3, 401); q_ = lambda c: np.where(s.tt < T_[0], c(T_[0]) + c(T_[0], 1) * (s.tt - T_[0]), np.where(s.tt > 2, c(2.) + c(2., 1) * (s.tt - 2), c(np.clip(s.tt, T_[0], 2))))
        s.curve = q_(CubicSpline(T_, s.m.reshape(-1, 16) @ s.w)); s.at = lambda t: float(np.interp(t, s.tt, s.curve)); s.sb = lambda t: math.sqrt((nr - 1) * np.var([np.interp(t, T_, j @ s.w) for j in s.J])); s.sd = math.sqrt(s.w @ cov(n, W, w2) @ s.w); s.n = n
    def S(s, y): return float((y - s.bias).ravel()[s.use.ravel()] @ s.w[s.use.ravel()])
    def t(s, S): return float(np.interp(S, np.maximum.accumulate(s.curve), s.tt))
    def y(s, H): return w_(H, s.W, s.w2)
def known():
    H = hs(); n = H["n"]["main"]; R = Reader(n); f3 = lambda a: np.array2string(np.asarray(a), precision=3, suppress_small=True, max_line_width=200)
    P("ln width of the box less its own at the edge, rings 1 to 3, classes N 2, 3-4, 5-8, 9+"); 
    for t in (0., 1.): m = R.f(t).reshape(4, 4); P(f"  t {t:g}: " + f3(m[:, :3] - m[:, 3:]).replace("\n", ""))
    P("weights of the 12 cells: " + f3(R.w[:12].reshape(3, 4)).replace("\n", "")); P("small-number shifts: " + f3(R.bias[:3]).replace("\n", "")); P(f"S of the box at t 0, 0.5, 1, 1.25, 1.5, 2: " + f3([R.at(t) for t in (0, .5, 1, 1.25, 1.5, 2)]) + f"; error of S expected: DESI {R.sd:.3f}, box {R.sb(.5):.3f}")
    nv = H["um_view"][2].sum((0, -1)) / NV; Rv = Reader(nv); ok = []
    for t in (0., .5, 1., 1.5):
        y = Rv.y(H["um_view"][TT.index(t)]); S = np.array([Rv.S(a) for a in y]); tm = Rv.t(S.mean()); ts = [Rv.t(a) for a in S]; ok.append(abs(tm - t) < .10); P(f"  planted {t:g} in 96 single views: t of the mean {tm:.3f}; mean of the t's {np.mean(ts):.3f}, scatter {np.std(ts):.2f}, median {np.median(ts):.3f}")
    ck(all(ok), "(a) planted 0, 0.5, 1, 1.5 come back within 0.10 in the mean")
    d = []
    for ax in range(3):
        h = H[f"half{ax}"]
        for sd in (0, 1):
            m = CubicSpline(T_, w_(h[:, sd]).reshape(6, 16) @ R.w); tt = R.tt[(R.tt >= -.5) & (R.tt <= 2)]
            for t in (0., .5, 1., 1.5): S = float(w_(h[TT.index(t), 1 - sd]).ravel() @ R.w); c = np.maximum.accumulate(m(tt)); g = np.gradient(m(tt), tt); x = float(np.interp(S, c, tt)) if c[0] < S < c[-1] else float(tt[-1] + (S - c[-1]) / g[-1]) if S >= c[-1] else float(tt[0] + (S - c[0]) / g[0]); d.append((ax, sd, t, x - t))
    d = np.array(d); P("  half against half, difference by axis and side (mean of four t): " + " ".join(f"{d[(d[:, 0] == a) & (d[:, 1] == b), 3].mean():+.2f}" for a in range(3) for b in (0, 1))); P("     by planted t: " + " ".join(f"{t:g}: {d[d[:, 2] == t, 3].mean():+.3f} (rms {np.sqrt((d[d[:, 2] == t, 3] ** 2).mean()):.2f})" for t in (0, .5, 1, 1.5)))
    ck(abs(d[:, 3].mean()) < .25 and all(abs(d[d[:, 2] == t, 3].mean()) < .25 for t in (0, .5, 1, 1.5)), f"(b) half against half within 0.25 in the mean: {d[:, 3].mean():+.3f}")
    h = H["simba_room"][0, 0]; tot = h.sum(0); y = w_(tot); S = float(y.ravel() @ R.w); J = np.array([w_(tot - h[i]).ravel() @ R.w for i in range(27)]); eS = math.sqrt(26 * np.var(J)); ts = R.t(S); e = math.hypot(eS, R.sb(1.5)); lo, hi = R.t(S - e), R.t(S + e); et = .5 * (hi - lo); P(f"  Simba, 96 directions, {tot.sum((-1)).astype(int)[:3].sum(0).tolist()} companions seen in all views; S {S:.3f} +- {e:.3f}; t {ts:.2f} ({lo:.2f} to {hi:.2f})")
    P("  Simba's ln width less the box's by ring, class factor (edge) taken off, t 1: " + f3((y - R.f(1.).reshape(4, 4) - (y - R.f(1.).reshape(4, 4))[:, 3:])[:3, :3]).replace("\n", "")); ck(abs(ts - 1.56) < 2 * math.hypot(et, .27), f"(c) Simba reads {ts:.2f} +- {et:.2f} against 1.56 +- 0.27: {abs(ts - 1.56) / math.hypot(et, .27):.1f} joint errors")
    sg = math.hypot(R.sd, R.sb(.5)); pw = (R.at(1.25) - R.at(0)) / sg; ck(pw >= 3.5, f"(d) power: t 0 and 1.25 lie {pw:.2f} sigma apart (DESI's sampling alone {(R.at(1.25) - R.at(0)) / R.sd:.2f})"); g1 = (R.at(1) - R.at(0)) / sg; P(f"     t 0 and 1 lie {g1:.2f} sigma apart")
    rng = np.random.default_rng(3); 
    for t in (0., .5, 1., 1.25, 1.5): x = R.at(t) + sg * rng.normal(size=200000); a, b = (x - R.at(0)) / sg, (x - R.at(1)) / sg; P(f"     chance of each word if the sky is t {t:g}: FAST {np.mean((a >= 3) & (b > -3)):.2f}, SLOW {np.mean((b <= -3) & (a < 3)):.2f}, BETWEEN {np.mean((a >= 3) & (b <= -3)):.2f}, CANNOT TELL {np.mean((a < 3) & (b > -3)):.2f}")
    s1 = Reader(n, w2=None); P(f"     beside, one bell curve only: power {(s1.at(1.25) - s1.at(0)) / math.hypot(s1.sd, s1.sb(.5)):.2f}")
    S = float(w_(H["wrong_room"][0, TT.index(1.)].sum(0)).ravel() @ R.w); x = R.t(S); S1 = float(w_(H["um_room"][0, TT.index(1.)].sum(0)).ravel() @ R.w); ck(abs(x - 1) >= .25, f"(e) sabotage: marks on other satellites, planted 1.0 read as {x:.2f} (right marks: {R.t(S1):.2f}); it must miss 1.0 by 0.25")
    P("LHL2 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/known.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__":
    {"hist": build, "known": known}[sys.argv[1]]()
