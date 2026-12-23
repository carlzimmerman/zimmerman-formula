"""LHL2B, the real sky.  python3 -B real.py mock V T  (a view of the box as if it were DESI)   |   python3 -B real.py real  (once, after PLAN.md)
Then score.py gives word B. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import ana; from ana import *; from scipy.cluster.vq import kmeans2; import time
f3 = lambda a, d=3: np.array2string(np.asarray(a), precision=d, suppress_small=True, max_line_width=220).replace("\n", "")
def wordA(a, b): return "FAST" if a >= 3 and b > -3 else "SLOW" if b <= -3 and a < 3 else "BETWEEN" if a >= 3 and b <= -3 else "CANNOT TELL"
def patches(d):
    h, i, inv = np.unique(d["host"], return_index=True, return_inverse=True); np.random.seed(4); lab = kmeans2(d["u"][i], 40, minit="++", seed=4)[1]; return lab[inv]
def hp(d, pt): return hist((40, 4, 4, NB), pt, clas(d["N"]), ring(d["R"]), bins(d["dv"]))
def read(R, H):
    """t, sigma, n0, n1 of a sky given as histograms by patch"""
    tot = H.sum(0); g = np.flatnonzero(H.sum((1, 2, 3)) > 0); k = len(g); S = R.S(R.y(tot)); J = np.array([R.S(R.y(tot - H[i])) for i in g]); eD = math.sqrt((k - 1) * np.var(J)); eB = R.sb(float(np.clip(R.t(S), -.5, 2))); e = math.hypot(eD, eB); n0, n1 = (S - R.at(0)) / e, (S - R.at(1)) / e
    return dict(S=S, eD=eD, eB=eB, e=e, t=R.t(S), lo=R.t(S - e), hi=R.t(S + e), n0=n0, n1=n1, word=wordA(n0, n1))
def rows(D):
    n = {k: hist((4, 4), clas(d["N"]), ring(d["R"])).astype(int) for k, d in D.items()}; H = {k: hp(d, patches(d)) for k, d in D.items()}; u = lambda c=(0, 1, 2), r=(0, 1, 2, 3): np.array([[a in c and b in r for b in range(4)] for a in range(4)])
    L = [("main", "main", {}, "main"), ("all lost galaxies kept", "main", dict(q="one"), "one"), ("half of the main number", "main", dict(q="half"), "half"), ("pull changed as in Simba", "main", dict(g=(-.01, -.015, -.01, 0)), "main"), ("pull changed more strongly", "main", dict(g=(.05, .03, .01, 0)), "main"), ("speeds up to 1500 only", "main", dict(W=1500.), "main"), ("clusters of 9 and more too", "main", dict(use=u((0, 1, 2, 3))), "main"), ("N = 2 to 4 only", "main", dict(use=u((0, 1))), "main"), ("without the nearest ring", "main", dict(use=u(r=(1, 2, 3))), "main"), ("own redshifts only", "own", {}, "main"), ("two outer rings for the factor only", "main", dict(outer=True), "main"), ("z below 0.12", "near", {}, "main"), ("z above 0.12", "far", {}, "main"), ("beside: one bell curve", "main", dict(w2=None), "main")]
    out = {}
    for nm, s, kw, q in L:
        if s not in D: continue
        R = Reader(n[s], **kw); r = read(R, H[s]); pw = (R.at(1.25) - R.at(0)) / r["e"]; out[nm] = dict(r, q=q, power=pw); P(f"  {nm:36s} S {r['S']:+.3f} +- {r['e']:.3f} (sky {r['eD']:.3f}, box {r['eB']:.3f}); t {r['t']:+.2f} ({r['lo']:+.2f} to {r['hi']:+.2f}); n0 {r['n0']:+.2f}, n1 {r['n1']:+.2f}; {r['word']}; t 0 and 1.25 are {pw:.1f} sigma apart")
        if nm == "main": R0 = R
    r = out["main"]; tot = H["main"].sum(0); y = R0.y(tot) - R0.bias; J = np.array([R0.y(tot - h) for h in H["main"]]); ey = np.sqrt(39 * J.var(0)); P("each ring and class (no vote), width of the sky, km/s (the wider bell), its error, and the box at t 0, 1, best:")
    for c in range(4): P(f"  class {('N 2', 'N 3-4', 'N 5-8', 'N 9+')[c]:6s} sky {f3(np.exp(y[c]), 0)} +- {f3(np.exp(y[c]) * ey[c], 0)}; box t 0 {f3(np.exp(R0.f(0.).reshape(4, 4)[c]), 0)}, t 1 {f3(np.exp(R0.f(1.).reshape(4, 4)[c]), 0)}; companions {n['main'][c].tolist()}")
    C = cov(n["main"]) + R0.Cb; ix = np.arange(12); X = np.array([(ix // 4 == c) * 1. for c in range(3)]).T; Ci = np.linalg.inv(C[:12, :12])
    def chi(t): d = (y.ravel() - R0.f(t))[:12]; g = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ d); e = d - X @ g; return e @ Ci @ e, g
    tg = np.arange(-.5, 2.01, .05); x = [chi(t)[0] for t in tg]; b = tg[int(np.argmin(x))]; P(f"chi-square of the 12 widths, 3 free factors: t 0 {chi(0.)[0]:.1f}, t 1 {chi(1.)[0]:.1f}, least {min(x):.1f} at t {b:.2f} (9 less 1 left); the factors at t 1: {f3(np.exp(chi(1.)[1]))}")
    for c in range(3): RR = Reader(n["main"], use=u((c,))); q = read(RR, H["main"]); P(f"  class {c} alone: t {q['t']:+.2f} ({q['lo']:+.2f} to {q['hi']:+.2f})"); out[f"class {c} alone"] = q
    B = hs()["um_view"][1].sum((0, -1)) / NV; P("companions by ring over the box's, scaled to the outermost ring (no vote): " + f3((n["main"] / B) / (n["main"] / B)[:, 3:], 2)); return out
if __name__ == "__main__":
    if sys.argv[1] == "mock":
        z = np.load(OUT + "/um.npz"); A = z["A"]; k = (z["v"] == int(sys.argv[2])) & (A[:, 0] == 0) & (A[:, 1] == TT.index(float(sys.argv[3]))); a = A[k]; X = np.load(OUT + "/cat.npz")["P"][a[:, 2].astype(int)]; rows({"main": dict(host=a[:, 2], N=a[:, 3], R=a[:, 4], dv=a[:, 5], u=X)}); sys.exit()
    assert os.path.exists(HERE + "/PLAN.md") and not os.path.exists(HERE + "/real.json"); P("speeds of the real sky read at " + time.strftime("%Y-%m-%d %H:%M:%S %Z")); out = rows({k: dict(np.load(f"{OUT}/desi_{k}.npz")) for k in ("main", "own", "near", "far")})
    json.dump(out, open(HERE + "/real.json", "w"), indent=0); P("LHL2 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/real.out", "w").write("\n".join(LG) + "\n")
