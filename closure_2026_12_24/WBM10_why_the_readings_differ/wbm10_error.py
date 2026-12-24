#!/usr/bin/env python3
"""WBM10, after the reading, no vote: is it the error of motion measured against the orbital speed?  python3 -B wbm10_error.py FOOT
 1. middle of r against that ratio in every pool of both zones (same bins for all)
 2. how weak pairs and their partners differ in it, for the matchings of the walk
 3. the matched comparison again, with the ratio in the place of the plain error; nothing else changed.  Shares read on the same 128 skies of each gravity as in the walk"""
from wbm10_read import *
f = sys.argv[1]; X = Foot(f); D = Data(); V = {l: D.real(l, "all") for l in L9.SAM}
rel = lambda p: p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3) - np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3)))
for l in L9.SAM: D.P[l]["rel"] = rel(D.P[l])
E = np.log([.002, .005, .01, .02, .03, .045, .07, .2]); print(f, "1. middle of r, by error over orbital speed (per cent):", " ".join("%.1f-%.1f" % (100 * np.exp(a), 100 * np.exp(b)) for a, b in zip(E, E[1:])))
for z in "UR":
    for pl in POOLS + ("weak",):
        s = X.S[z, "strong" if pl == "weak" else pl]; l = s["list"]; b = s["a"] if pl == "weak" else s["b"]; r = D.r(l, V[l])[b]; i = np.digitize(D.P[l]["rel"][b], E) - 1; ref = np.median(r[(i <= 2)]) if (i <= 2).sum() > 100 else 0.
        print("   %-5s %-7s" % (dict(U="near", R="far")[z], pl), " ".join("%+.3f(%.3f)" % (np.median(r[i == k]), .8 / np.sqrt((i == k).sum())) if (i == k).sum() > 40 else "      -      " for k in range(7)), " pairs", [int((i == k).sum()) for k in range(7)])
print("2. middle error over orbital speed, per cent: weak pairs | all strong | balanced | 3 nearest")
for z in "UR": s = X.S[z, "strong"]; x = D.P[z]["rel"]; print("   ", z, "%.2f | %.2f | %.2f | %.2f" % tuple(100 * np.exp(q) for q in (np.median(x[s["a"]]), *(wmed(x[s["b"]], s[k]) for k in ("one", "all", "near")))))


def sets(z, k, swap):
    """k nearest strong pairs (or all, k = 0), balanced to the weak ones; swap: the ratio in the place of the plain error"""
    p = dict(D.P[z]); s = X.S[z, "strong"]; a, b = s["a"], s["b"]
    if swap: p["lnerr"] = p["rel"]
    if k:
        A, B = M5.feats(p, a, z), M5.feats(p, b, z); d, j = cKDTree(B).query(A, k=k); q = np.bincount(j.ravel(), minlength=len(b)).astype(float); fd = float((d[:, 0] < 3).mean())
    else: q, fd = np.ones(len(b)), 1.
    i = np.flatnonzero(q); w, off = balance(p, a, b[i], q[i]); o = np.zeros(len(b)); o[i] = w; return a, b, o, fd, off


def read(nm, w):
    y = {}
    for h, g in (("N", "N"), ("B", "B_" + f)):
        y[h] = {}
        for z in "UR": x = np.log(D.sky("main", z, g)[:128]); a, b, q = w[z][:3]; y[h][z] = wmeds(x[:, a], np.ones(len(a))) - wmeds(x[:, b], q)
    v = {z: float(wmed(np.log(V[z][w[z][0]]), np.ones(len(w[z][0]))) - wmed(np.log(V[z][w[z][1]]), w[z][2])) for z in "UR"}; q = L9.share(f, v, y["N"], y["B"], "match")
    print("   %-52s share %+.2f +- %.2f (from Newton %+.1f, from the law %+.1f)  near %+.2f far %+.2f   found %.2f / %.2f, off %.0e, effective %d / %d" % (nm, *[q["all"][k] for k in ("A", "err", "zN", "zB")], q["near"]["A"], q["far"]["A"], w["U"][3], w["R"][3], max(w["U"][4], w["R"][4]), *(1 / (w[z][2] ** 2).sum() for z in "UR")), flush=True)
    return {z: (v[z], y["N"][z], y["B"][z]) for z in "UR"}


print("3."); K = {}
for k in (0, 10, 3):
    for swap in (False, True): K[k, swap] = read("%s, matched in %s" % ("all strong pairs" if not k else "%d nearest" % k, "error over speed" if swap else "plain error"), {z: sets(z, k, swap) for z in "UR"})
for k in (0, 10, 3):
    d = {z: K[k, True][z][0] - K[k, False][z][0] for z in "UR"}; dn = {z: K[k, True][z][1] - K[k, False][z][1] for z in "UR"}; g = sum(X.w[z] * X.d[z] for z in "UR"); print("   the change by the swap, %s: %+.2f +- %.2f" % (k or "all", sum(X.w[z] * (d[z] - dn[z].mean()) for z in "UR") / g, np.std(sum(X.w[z] * dn[z] for z in "UR"), ddof=1) / g))
