#!/usr/bin/env python3
"""WBM14, shown, no vote: one kind of star (the kind of the weak pairs) at four pulls. ln of the middle speed over Newton's skies `main` for the weak pairs and for the 3 most alike pairs of the strong, middle and close pools; beside it what the law's skies ask. Double-looking pairs out.
Error: scatter over the skies or over 200 resamplings, the larger.   python3 -B wbm14_pulls.py FOOT"""
from wbm14_kind import *
f = sys.argv[1]; cu = "p20"; P, F = load(); g = np.random.default_rng(6); J = {}
for z in ZA:
    o, wk = pools(P, z, f, cu); kw, kc = kept(P[z], cu), kept(P["c" + z], cu) & (P["c" + z]["th"] >= THMIN); L = lambda x: np.log(np.maximum(x, 1e-4)); X, B, C = L(sky14(z)[:, kw]), L(sky("main", z, "B_" + f)[:, kw]), L(sky14("c" + z)[:, kc]); m, mc = np.median(X, 0), np.median(C, 0); r, rc = L(speed(F, z)[kw]) - m, L(speed(F, "c" + z)[kc]) - mc; y = cut(P[z], kw)["gN"] / A0[f]; yc = cut(P["c" + z], kc)["gN"] / A0[f]
    S = [("close", rc, C - mc, None, o["close"]["b"], o["close"]["near"], yc), ("strong", r, X - m, B - m, o["strong"]["b"], o["strong"]["near"], y), ("middle", r, X - m, B - m, o["middle"]["b"], o["middle"]["near"], y), ("weak", r, X - m, B - m, wk, np.ones(len(wk)) / len(wk), y)]
    for nm, R, N, Q, b, w, yy in S: n = wmeds(N[:, b], w); a = wmeds(R[b][None], w)[0] - n.mean(); bt = np.std([wmeds(R[b][None], w * g.exponential(size=len(b)))[0] for _ in range(200)], ddof=1); J[z, nm] = (a, max(n.std(ddof=1), bt), (wmeds(Q[:, b], w).mean() - n.mean()) if Q is not None else np.nan, float(np.exp(np.average(np.log(yy[b]), weights=w))))
    print(f, z, "  ".join("%s (%.2g a0) %+.3f +- %.3f [law %+.3f]" % (nm, J[z, nm][3], *J[z, nm][:3]) for nm in ("close", "strong", "middle", "weak")))
for t, zs in (("all lists", ZA), ("far and never-used", ("R", "N"))):
    o = []
    for nm in ("close", "strong", "middle", "weak"): e = np.array([J[z, nm][1] for z in zs]); w = np.array([J[z, "strong"][1] ** -2 for z in zs]); w /= w.sum(); o.append("%s %+.3f +- %.3f [law %+.3f]" % (nm, w @ [J[z, nm][0] for z in zs], np.sqrt((w ** 2) @ e ** 2), w @ [J[z, nm][2] for z in zs]))
    print(f, t, "  ".join(o))
