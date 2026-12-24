#!/usr/bin/env python3
"""WBM10, after everything, no vote: what drives the rise among strong pairs, old and new?   python3 -B wbm10_cause.py
 1. the middle of r in the same steps of the ratio, old and new lists side by side (one curve?)
 2. the ratio split: slope with ln(error in km/s) and with ln(orbital speed), both freed of the kind of star. The error alone: +a, 0. A fixed extra speed (hidden stars, any unseen motion in km/s): 0, -a. Noise beyond the stated error: +a, -a
 3. deciles of r, ratio 7 to 20 against 1 to 4.5 per cent, and what a factor on the stated errors would do on the same pairs"""
from wbm10_predict import *
D = New(); T = {l: table(D.P[l]) for l in L9.SAM}; T.update({l: table(D.S7[l]) for l in ("N", "cN")}); r = {}; sk = {}
for l, (p, k) in T.items():
    v = D.real(l, "all") if l in L9.SAM else W.arr({c: D.N["%s_main|%s" % (l, c)] for c in W.COLS})[1]; r[l] = np.log(v[k]) - D.base(p) @ D.co; p["vc"] = np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); p["sv"] = p["rel"] + p["vc"]
NM = [("old wide, near", ("U",)), ("old wide, far", ("R",)), ("old close", ("cU", "cR")), ("new wide", ("N",)), ("new close", ("cN",))]; E = np.log([.005, .01, .02, .03, .045, .07, .12, .2]); g = np.random.default_rng(6); print("1. steps of the ratio, per cent: 0.5-1 1-2 2-3 3-4.5 4.5-7 7-12 12-20")
for nm, ls in NM:
    R, x = np.concatenate([r[l] for l in ls]), np.concatenate([T[l][0]["rel"] for l in ls]); i = np.digitize(x, E); print("   %-15s" % nm, " ".join("%+.3f(%.3f)" % (np.median(R[i == j]), .8 / np.sqrt((i == j).sum())) if (i == j).sum() > 40 else "      -      " for j in range(1, 8)))
print("2. slopes with ln(error in km/s) | ln(orbital speed)")
for nm, ls in NM:
    P = {k: np.concatenate([T[l][0][k] for l in ls]) for k in KIND + ["sv", "vc"]}; R = np.concatenate([r[l] for l in ls]); lev = np.concatenate([np.full(len(r[l]), i) for i, l in enumerate(ls)]); c = lambda x: np.clip(x, *np.quantile(x, [.01, .99]))
    C = np.concatenate([np.stack([lev == i for i in range(len(ls))], 1).astype(float), c(P["sv"])[:, None], c(P["vc"])[:, None]] + [basis(P[k]) for k in KIND], 1); n = len(ls); q = lad(C, R)[n:n + 2]; e = np.std([lad(C, R, g.exponential(size=len(R)))[n:n + 2] for _ in range(16)], axis=0, ddof=1); print("   %-15s %+.3f +- %.3f | %+.3f +- %.3f" % (nm, q[0], e[0], q[1], e[1]), flush=True)
print("3. deciles of r, large minus small ratio, new wide pairs"); p, R = T["N"][0], r["N"]; hi, lo = (p["rel"] > np.log(.07)) & (p["rel"] < np.log(.2)), (p["rel"] > np.log(.01)) & (p["rel"] < np.log(.045)); d = np.arange(1, 10) / 10
print("   real           ", " ".join("%+.2f" % x for x in np.quantile(R[hi], d) - np.quantile(R[lo], d)), " pairs", int(hi.sum()), int(lo.sum()))
m = T["R"][1]; base = D.sky("main", "R", "N")[:20][:, m].astype(float); pr = T["R"][0]; clean = base[:, pr["rel"] < np.log(.02)].ravel(); w = g.choice(clean, (2, 200000)); eps = g.choice(np.exp(p["rel"][hi]), 200000); a = g.random(200000) * 2 * np.pi
for k in (1., 1.5, 2., 2.5, 3.):
    f_ = lambda s: np.quantile(np.log(np.hypot(w[0] * np.cos(a) + g.normal(size=200000) * s, w[0] * np.sin(a) + g.normal(size=200000) * s)), d); print("   errors x %.1f    " % k, " ".join("%+.2f" % x for x in f_(k * eps) - f_(eps)))
