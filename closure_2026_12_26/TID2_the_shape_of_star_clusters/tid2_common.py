"""TID2, after both readings (no vote), asked for by the independent reader of the paper: what if a part of the flattening is THE SAME in all clusters at the same share of their tidal radius, whatever the tide does there?
1. RIVAL: every star of a cluster gets the direction of a star of some other cluster that lies equally far out. Then all clusters share one flattening and only the pattern of the tide is lost. What does the fit with a free constant say of such a sky? (The reader did this with a smooth curve: READER2/r2_profile.py in the paper's folder.)
2. SHARE: the fit with a free constant and, besides, a free share of that common flattening. What is left of F is only what changes from cluster to cluster as the tide asks. On the real shapes, in both programs and in every way of counting lost stars, and on made-up skies whose truth is known (each with the common flattening of its own stars).
3. WANTS: besides, free terms for dust, distance, height on the sky and number of stars, the four of the second program's own hardest check (BLIND/attack.py, 6), without and with the common flattening. The squeeze of the disc goes with height and distance, so these terms take a part of the tide's own pattern too: made-up skies show how much.
python3 -B -W ignore tid2_common.py first <real | seen (the 664 clusters without a vote) | tide_1 | tide-edge_1 | flat_1 | law_1 ...>  the first program's shapes ; second <real | newton_0 | law_0 | drawn_0 ...>  the second program's ; table -> tid2_common.out, tid2_common.json"""
import json, os, sys; import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BIG2 = os.path.join(HERE, "..", "..", "_external_data", "tid2"); RB = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0001]); RM = .5 * (RB[1:] + RB[:-1])
def curve(r, c2, who, W):
    """mean cos 2a in ten rings, every cluster with its weight W, whatever its number of stars"""
    n = np.bincount(who, minlength=len(W)); w = W[who] / n[who]; j = np.clip(np.searchsorted(RB, r, side="right") - 1, 0, 9); return np.array([(w[j == a] * c2[j == a]).sum() / w[j == a].sum() for a in range(10)])
def mixed(r, a, who, W, g):
    """for every star the direction of a star of the sky that lies equally far out (one of the 400 next to it in distance, chosen by the weight of its cluster)"""
    n = np.bincount(who, minlength=len(W)); w = W[who] / n[who]; o = np.argsort(r); C = np.cumsum(w[o]); N = len(r); k = np.empty(N, int); k[o] = np.arange(N); lo, hi = np.clip(k - 200, 0, N - 401), np.clip(k + 200, 400, N - 1); b = np.where(lo > 0, C[lo - 1], 0.); return a[o[np.clip(np.searchsorted(C, b + g.random(N) * (C[hi] - b)), 0, N - 1)]]
def first(sky):
    from tid2_lib import clusters, radii, askedof, noise, Fit, shape, side, pool
    from tid2_read import choose
    c, m = clusters(); H = radii(m); vote = c.seen664.values if sky == "seen" else ~c.seen664.values; P = [None] * len(c)
    if sky in ("real", "seen"):
        from tid2_after import real
        for i, p, q in real(c, m): P[i] = (p, q)
        O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; sq = None
    else:       # tid2_read.fake once more, with the places kept
        import inspect, tid2_read; s = inspect.getsource(tid2_read.fake); a = "O[i] = shape(p[o[s]], q[o[s]])"; assert s.count(a) == 1; ns = dict(vars(tid2_read)); ns["P"] = P; exec(s.replace(a, "P[i] = (p[o[s]], q[o[s]]); " + a), ns); kind, num = sky.split("_"); O = ns["fake"](c, H, kind.split("-")[0], int(num), edge=kind.endswith("-edge")); old = np.load(os.path.join(BIG2, "sky_%s.npy" % sky)); assert np.allclose(np.nan_to_num(O), np.nan_to_num(old)); sq = np.clip(c.sq.values, 1, 3.14)
    X = [];
    for i in np.flatnonzero(vote):
        if P[i] is None: continue
        p, q = P[i]; k = p * p + q * q < 1; p, q = p[k] - np.median(p[k]), q[k] - np.median(q[k]); X.append(np.c_[np.full(len(p), i), np.hypot(p, q), np.arctan2(q, p)])
    X = np.concatenate(X); who, r, a = X[:, 0].astype(int), np.minimum(X[:, 1], 1.), X[:, 2]; v = noise(askedof("base", c, H, sq=sq), c.n.values); W = np.where(np.isfinite(v), 1 / (v + .003), 0); C = curve(r, np.cos(2 * a), who, W); U = np.full(len(c), np.nan); G = {i: j for i, j in zip(*[iter(sum(([i, np.flatnonzero(who == i)] for i in np.unique(who)), []))] * 2)}
    for i, j in G.items(): U[i] = (r[j] * np.interp(r[j], np.r_[0, RM, 1], np.r_[0, C, C[-1]])).sum() / r[j].sum()
    ws = [("each cluster's own list", ("base", "edge", "law", "lawedge")), ("four curves", ("four_newton_far", "four_newton_edge", "four_canonical_far", "four_canonical_edge")), ("one curve", ("one_newton_far", "one_newton_edge", "one_canonical_far", "one_canonical_edge"))]; T = {}
    for nm, t in ws:
        A = [askedof(x, c, H, sq=sq) for x in t]; k = vote & np.all([np.isfinite(x[:, 0]) for x in A], 0) & np.isfinite(O[:, 0]) & np.isfinite(U); N, L, lose = choose(O, c, k, *A)[:3]; T[nm] = (N[:, 0], L[:, 0], noise(N, c.n.values), k, lose)
    st = lambda q, k: (q[k] - q[k].mean()) / q[k].std(); wants = lambda k: np.stack([st(np.nan_to_num(c.AV.values), k), st(np.log(c.distance_50.values), k), st(np.log(abs(c.b.values) + .5), k), st(np.log(c.n.values.astype(float)), k)], 1)
    def fit(y, N, L, v, *more):
        f = Fit(y, N, L, v)
        if more:
            f.X = np.c_[(f.X, *more)]
            for _ in range(25): b, e = f.fit(); f.t2 = np.clip(f.t2 * np.mean(np.clip(e * e / (f.v + f.t2), 0, 9)) / .985, 1e-5, .2)
        return f.read(200)
    res = dict(curve=C.tolist()); null = {nm: [] for nm in T}; bent = lambda b: np.array([np.nan if i not in G else (r[G[i]] * np.interp(r[G[i]], np.r_[0, RM, 1], np.r_[0, C, C[-1]] * (np.clip(np.r_[0, RM, 1], .01, 1) / .6) ** b)).sum() / r[G[i]].sum() for i in range(len(c))])
    for d in range(12 if sky in ("real", "seen") else 0):
        b = mixed(r, a, who, W, np.random.default_rng([5, d])); y = np.full(len(c), np.nan)
        for i, j in G.items(): y[i] = shape(r[j] * np.cos(b[j]), r[j] * np.sin(b[j]))[0]
        for nm, (N, L, v, k, _) in T.items(): null[nm].append(Fit(y[k], N[k], L[k], v[k]).fit()[0].tolist())
    for nm, (N, L, v, k, lose) in T.items(): b, e = fit(O[k, 0], N[k], L[k], v[k]); b2, e2 = fit(O[k, 0], N[k], L[k], v[k], U[k]); w1, w2 = fit(O[k, 0], N[k], L[k], v[k], wants(k)), fit(O[k, 0], N[k], L[k], v[k], U[k], wants(k)); res[nm] = dict(n=int(k.sum()), lose=lose, F=[b[0], e[0]], wants=[w1[0][0], w1[1][0]], both=[w2[0][0], w2[1][0]], bent=[fit(O[k, 0], N[k], L[k], v[k], bent(b)[k])[0][0] for b in (-.4, .4)] if null[nm] else None, share=[b2[0], e2[0], b2[2], e2[2], b2[1], e2[1]], rival=[float(np.mean([x[0] for x in null[nm]])), float(np.std([x[0] for x in null[nm]], ddof=1))] if null[nm] else None)
    return res
def second(sky):
    B = os.path.join(HERE, "BLIND"); sys.path.insert(0, B); import core, pickle, pandas as pd; from core import EXT, measure
    def free(y, N, L, v, U, B, E=None, seed=3):
        """the second program's fit, with a constant and more columns"""
        g = np.isfinite(y + N + L + v + (0 if U is None else U)); y, N, L, v = y[g], N[g], L[g], v[g]; X = np.c_[N - L, np.ones(g.sum())]; X = X if U is None else np.c_[X, U[g]]; X = X if E is None else np.c_[X, E[g]]; z = y - L; tau = .05 ** 2
        for _ in range(4): w = 1 / (v + tau); a = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * z)); e = z - X @ a; tau = max((w ** 2 * (e ** 2 - v)).sum() / (w ** 2).sum(), 1e-5)
        rng = np.random.default_rng(seed); bs = []
        for _ in range(B): k = rng.integers(0, len(z), len(z)); Xk = X[k]; bs.append(np.linalg.solve(Xk.T @ (Xk * w[k, None]), Xk.T @ (w[k] * z[k])))
        return a, np.std(bs, 0) if B else None
    if sky in ("real", "seen"):
        z = pickle.load(open(EXT + "/read.pkl", "rb")); c, P = core.clusters(); o = pd.read_pickle(EXT + "/open.pkl"); s = pd.read_pickle(EXT + "/sealed.pkl"); x, y = s.x.values, s.y.values; G = o.groupby("id").indices; vote = ~c.vote.values if sky == "seen" else c.vote.values; xy = [(x[G[i]], y[G[i]]) for i in c.id]; Y, V = z["Y"], z["V"]; g = lambda f: np.load(EXT + "/ask_%s.npz" % f)["A"]; asked = {w: (g("newton_%s_main" % w), g("lawc_%s_main" % w)) for w in ("far", "thin")}
    else:       # mock.py once more: only its first half, with the places kept
        import inspect; s = open(os.path.join(B, "mock.py")).read(); a = "    Y=np.array([measure("; assert s.count(a) == 1; s = s[:s.index(a)] + "    return c,xy\n"; ns = {}; exec(s, ns); t, num = sky.split("_"); c, xy = ns["main"](t, int(num)); z = pickle.load(open(EXT + "/mock_%s.pkl" % sky, "rb")); Y, V, asked = z["Y"], z["V"], z["asked"]; vote = np.ones(len(c), bool); assert np.allclose(np.nan_to_num(np.array([measure(p[None], q[None])[0] for p, q in xy[:50]])), np.nan_to_num(Y[:50]), atol=1e-6)
    v = V[:, 0] ** 2; v = np.maximum(v, .2 * np.nanmedian(v[vote])); X = []
    for i in np.flatnonzero(vote): p, q = xy[i]; p, q = p - np.median(p), q - np.median(q); X.append(np.c_[np.full(len(p), i), np.hypot(p, q), np.arctan2(q, p)])
    X = np.concatenate(X); who, r, a = X[:, 0].astype(int), X[:, 1], X[:, 2]; W = np.where(np.isfinite(v), 1 / (v + .003), 0); C = curve(np.minimum(r, 1.), np.cos(2 * a), who, W); U = np.full(len(c), np.nan); G = {i: np.flatnonzero(who == i) for i in np.unique(who)}
    for i, j in G.items(): u = r[j] / np.median(r[j]); w = u ** 3 / (4 + u * u); U[i] = (w * np.interp(r[j], np.r_[0, RM, 1], np.r_[0, C, C[-1]])).sum() / w.sum()
    con = {w: [core.mean(q[vote][:, 4], np.maximum(V[vote][:, 4] ** 2, .2 * np.nanmedian(V[vote][:, 4] ** 2)), 1)[0] for q in asked[w]] for w in asked}; cy = core.mean(Y[vote][:, 4], np.maximum(V[vote][:, 4] ** 2, .2 * np.nanmedian(V[vote][:, 4] ** 2)))[0]; way = min(asked, key=lambda w: min(abs(cy - q) for q in con[w])); N, L = (q[:, 0] for q in asked[way]); res = dict(curve=C.tolist()); null = []
    def bent(b):
        Z = np.full(len(c), np.nan)
        for i, j in G.items(): u = r[j] / np.median(r[j]); w = u ** 3 / (4 + u * u); Z[i] = (w * np.interp(r[j], np.r_[0, RM, 1], np.r_[0, C, C[-1]] * (np.clip(np.r_[0, RM, 1], .01, 1) / .6) ** b)).sum() / w.sum()
        return Z
    for d in range(12 if sky in ("real", "seen") else 0):
        b = mixed(np.minimum(r, 1.), a, who, W, np.random.default_rng([5, d])); y = np.full(len(c), np.nan)
        for i, j in G.items(): y[i] = measure((r[j] * np.cos(b[j]))[None], (r[j] * np.sin(b[j]))[None])[0, 0]
        null.append(free(y[vote], N[vote], L[vote], v[vote], None, 0)[0][0])
    b, e = free(Y[vote, 0], N[vote], L[vote], v[vote], None, 200); b2, e2 = free(Y[vote, 0], N[vote], L[vote], v[vote], U[vote], 200); st = lambda q: (q[vote] - q[vote].mean()) / q[vote].std(); E = np.stack([st(c.AV50.values), st(np.log(c.distance_50.values)), st(np.log(abs(c.b.values) + .5)), st(np.log(c.n.values.astype(float)))], 1); w1, w2 = (free(Y[vote, 0], N[vote], L[vote], v[vote], q, 200, E) for q in (None, U[vote])); res["one curve"] = dict(n=int(vote.sum()), lose=way, F=[b[0], e[0]], wants=[w1[0][0], w1[1][0]], both=[w2[0][0], w2[1][0]], bent=[free(Y[vote, 0], N[vote], L[vote], v[vote], bent(b)[vote], 0)[0][0] for b in (-.4, .4)] if null else None, share=[b2[0], e2[0], b2[2], e2[2], b2[1], e2[1]], rival=[float(np.mean(null)), float(np.std(null, ddof=1))] if null else None); return res
OUTD = os.path.join(BIG2, "common"); os.makedirs(OUTD, exist_ok=True)
if sys.argv[1] in ("first", "second"):
    for sky in sys.argv[2:]:
        f = os.path.join(OUTD, "%s_%s.json" % (sys.argv[1], sky)); R = dict(first=first, second=second)[sys.argv[1]](sky); json.dump(R, open(f, "w"), default=float)
        for nm in R:
            if nm != "curve": q = R[nm]; print("%-6s %-12s %-24s %4d clusters, %-9s F %+.3f +- %.3f constant free; with a free share of the common flattening too: F %+.3f +- %.3f, share %+.2f +- %.2f; with dust, distance, height, star number free: %+.3f +- %.3f, and with the common flattening too: %+.3f +- %.3f%s" % (sys.argv[1], sky, nm, q["n"], q["lose"], *q["F"], *q["share"][:4], *q["wants"], *q["both"], "" if not q["rival"] else "; a sky with the common flattening alone reads F %+.3f, scatter %.3f" % tuple(q["rival"])), flush=True)
elif sys.argv[1] == "table":
    import glob; OUT, J = [], {}; say = lambda x: (print(x), OUT.append(x)); D = {}
    for f in sorted(glob.glob(os.path.join(OUTD, "*.json"))): a, b = os.path.basename(f)[:-5].split("_", 1); D[a, b] = json.load(open(f))
    ways = [("first", "each cluster's own list"), ("first", "four curves"), ("first", "one curve"), ("second", "one curve")]; J["curve"] = {a: D[a, "real"]["curve"] for a in ("first", "second")}
    say("mean cos 2a in ten rings, 0 to 1 tidal radii, every cluster alike: first %s; second %s" % tuple(" ".join("%.3f" % x for x in J["curve"][a]) for a in ("first", "second")))
    say("\n1. A SKY IN WHICH ALL CLUSTERS SHARE ONE FLATTENING, read with a constant free (12 draws)")
    for a, w in ways: q = D[a, "real"][w]; J.setdefault("rival", {})[a + ", " + w] = v = [*q["F"], *q["rival"], (q["F"][0] - q["rival"][0]) / np.hypot(q["F"][1], q["rival"][1])]; say("   %-6s program, %-24s real F %+.3f +- %.3f; such a sky %+.3f, scatter %.3f; the real clusters stand %.1f errors above it" % (a, w, *v))
    say("   the shape of that common flattening bent (steeper or less steep outward, by the power 0.4 of the distance): F with its share free " + "; ".join("%s, %s: %+.2f and %+.2f" % (a, w, *D[a, "real"][w]["bent"]) for a, w in ways)); J["bent"] = {a + ", " + w: D[a, "real"][w]["bent"] for a, w in ways}
    say("   THE 664 CLUSTERS WITHOUT A VOTE, the same: " + "; ".join("%s, %s: constant free %+.2f +- %.2f, such a sky %+.2f, with the share free %+.2f +- %.2f" % (a, w, *D[a, "seen"][w]["F"], D[a, "seen"][w]["rival"][0], *D[a, "seen"][w]["share"][:2]) for a, w in ways)); J["seen"] = {a + ", " + w: {f: D[a, "seen"][w][f] for f in ("F", "rival", "share", "wants", "both")} for a, w in ways}
    say("\n2. AND 3. THE TIDE'S PATTERN BESIDE A FREE SHARE OF THAT FLATTENING"); say("   %-34s %-22s %-22s %-22s %-22s" % ("", "constant free", "+ common flattening", "+ dust, distance, ...", "+ both"))
    kinds = dict(real=("real",), Newton=("tide", "newton"), flat=("flat", "drawn"), law=("law",))
    for a, w in ways:
        for kd, pre in kinds.items():
            Z = [D[x][w] for x in D if x[0] == a and x[1].split("_")[0].split("-")[0] in pre]; V = {f: [z[f][0] for z in Z] for f in ("F", "share", "wants", "both")}
            if kd == "real": q = Z[0]; J.setdefault("real", {})[a + ", " + w] = {f: q[f][:2] for f in V}; say("   %-6s, %-24s %s" % (a, w, "  ".join("%+.3f +- %.3f       " % tuple(q[f][:2]) for f in V)))
            else: J.setdefault(kd, {})[a + ", " + w] = {f: [min(v), max(v), float(np.mean(v)), float(np.std(v, ddof=1)), len(v)] for f, v in V.items()}; say("      %d made-up skies, %-12s %s" % (len(Z), dict(Newton="Newton", flat="born flat", law="the law")[kd], "  ".join("%+.2f to %+.2f (%+.2f) " % (min(v), max(v), np.mean(v)) for v in V.values())))
    say("\n4. HOW LARGE THE COMMON PART IS (its free share, beside what is asked; what is asked has a common part of its own)")
    for a, w in ways: z = lambda x: D[x][w]["share"][2:4]; N_ = [z(x)[0] for x in D if x[0] == a and x[1].split("_")[0].split("-")[0] in kinds["Newton"]]; J.setdefault("how large", {})[a + ", " + w] = v = [*z((a, "real")), min(N_), max(N_), float(np.mean(N_)), *z((a, "seen"))]; say("   %-6s, %-24s real %.2f +- %.2f; made-up skies of Newton %.2f to %.2f (mean %.2f); the 664 clusters without a vote %.2f +- %.2f" % (a, w, *v))
    open(os.path.join(HERE, "tid2_common.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "tid2_common.json"), "w"), indent=1, default=float)
