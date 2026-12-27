"""WBM28, second program, AFTERWARDS, NO VOTE: rows by colour asked for by the lead after the rules were frozen and run after the frozen reading was written down. Same pairs as the main reading, cut by the colours of both stars; line shifts, error scale, scatter, inner companions and unrelated share all fitted anew in every row.
argv: rows | checks (C2 and C4 on row a) | made PHI FIRST LAST (made-up speeds on row a; nothing locked is opened) | why (which bins disagree)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; ARG = sys.argv[1:]; sys.argv = ["x", "none"]
from read2 import *
c1, c2 = S["bp_rp1"], S["bp_rp2"]; red = lambda x: base & (c1 > x) & (c2 > x); a = red(.6); quiet = (S["radial_velocity_error1"] < 1.3 * S["e01"]) & (S["radial_velocity_error2"] < 1.3 * S["e02"]); tb = load_tab("main"); out = {}


def locked(): z = np.load(REPO / "_external_data" / "wbm28" / "locked_dv.npz"); assert (z["source_id1"] == S["source_id1"]).all(); return z["dv"]


def worlds(use): L2 = lib(2); W2 = weights(S, L2); c = lambda D: {k: v[use] for k, v in D.items()}; return c(S), c(W2), c(L2)


if ARG[0] == "rows":
    dv = locked()
    for nm, use in (("a: both redder than 0.6", a), ("b: both redder than 0.7", red(.7)), ("c: both redder than 0.8", red(.8)), ("d: the rest of a, one star 0.6 or bluer", base & ~a), ("a, both stars quiet", a & quiet)): both(nm, S, tb, use, dv, out); both(nm + ", each pair for itself", S, tb, use, dv, out, T=False, pairwise=True)
if ARG[0] == "checks":
    dv = locked(); F = Fit(S, tb, a).give(dv[a]); r = F.run("phi"); p = r["p"]; Sb, W2, L2 = worlds(a); sb = s[a]; f = lambda x: [(np.abs(x) > 3 * sb).sum(), (np.abs(x) > 5 * sb).sum(), np.diff(np.percentile(x / sb, (16, 84)))[0] / 2]; Q = []
    for i in range(24): d = make_sky(Sb, sb, W2, L2, np.random.default_rng([28, 19, i]), r["v"], r["v"], np.exp(p[3]), p[0], p[1], p[2], F.c); Q.append(f(d - F.X @ line_shift(F.X, d, sb, Sb["vc"])[0]))
    m = np.mean(Q, 0); x = f(dv[a] - F.X @ F.c); z = [(x[j] - m[j]) / m[j] ** .5 for j in (0, 1)]; w = x[2] / m[2] - 1; print("C2 on a: over 3 %d, foretold %.1f (%.1f errors); over 5 %d, %.1f (%.1f); middle 68 per cent %.3f, %.3f (%+.1f per cent) -> %s" % (x[0], m[0], z[0], x[1], m[1], z[1], x[2], m[2], 100 * w, "met" if max(map(abs, z)) < 3 and abs(w) < .05 else "FAILED"), flush=True); out["C2"] = [x[0], m[0], x[1], m[1], x[2], m[2]]; out["C2"] = [float(y) for y in out["C2"]]
    ref = Fit(S, tb, a, pairwise=True).give(dv[a]).run("phi"); show("a, each pair for itself", ref, "phi"); k = np.flatnonzero(a); c = np.digitize(s[k], np.quantile(s[k], np.arange(1, 20) / 20)); out["C4"] = []
    for i in range(10):
        g = np.random.default_rng([28, 21, i]); o = {n: tb[n].copy() for n in ("OT", "OF", "OI")}
        for j in range(20):
            u = k[c == j]; b = g.permutation(u)
            for n in ("OT", "OF"): o[n][u] = tb[n][b]
        r = Fit(S, tb, a, odds=o).give(dv[a]).run("phi"); q = Fit(S, tb, a, odds=o, pairwise=True).give(dv[a]).run("phi"); show("C4 on a, shuffle %d" % i, r, "phi"); print("    pair by pair: %.2f +- %.2f, over 0 %.1f; best ln L %+.1f against A1's own" % (q["v"], q["e"], q["d0"], q["lm"] - ref["lm"]), flush=True); out["C4"].append(dict(box=r, pair=q, gain=q["lm"] - ref["lm"]))
if ARG[0] == "made":
    v = float(ARG[1]); Sb, W2, L2 = worlds(a); F, Fp = Fit(S, tb, a), Fit(S, tb, a, pairwise=True); R = []
    for i in range(int(ARG[2]), int(ARG[3])): d = make_sky(Sb, s[a], W2, L2, np.random.default_rng([28, 23, i, int(v * 10)]), v, v, c=PLANT); r, q = F.give(d).run("phi"), Fp.give(d).run("phi"); R.append((r["v"], r["e"], r["d0"], q["v"], q["e"], q["d0"])); print("on a, planted %.0f sky %d: boxes %.2f +- %.2f (over 0 %.1f) | pair by pair %.2f +- %.2f (%.1f)" % (v, i, *R[-1]), flush=True)
    R = np.array(R); print("on a, planted %.0f: boxes %.2f +- %.2f, pair by pair %.2f +- %.2f, %d skies" % (v, R[:, 0].mean(), R[:, 0].std(ddof=1) / len(R) ** .5, R[:, 3].mean(), R[:, 3].std(ddof=1) / len(R) ** .5, len(R)))
if ARG[0] == "why":
    dv = locked()
    for nm, use in (("a", a), ("c", red(.8)), ("d", base & ~a), ("a, joint error under 0.4", a & (s < .4)), ("a, joint error 0.4 and over", a & (s >= .4))):
        F = Fit(S, tb, use).give(dv[use]); tail = lambda h: "over 3 %.0f, over 5 %.0f, over 8.5 %.1f" % (h[6:].sum(), h[9:].sum(), h[11:].sum()); q = np.array([1., .1, 1e-3, 0.]); r = F.run("phi"); P = F.chance(np.array(r["p"]), r["v"], r["v"]).sum(0); l0, p0 = F.best(0., q, "phi"); P0 = F.chance(p0, 0, 0).sum(0); li = np.array(p0); li[3] = -30; Pw = F.chance(li, 0, 0).sum(0); x = np.abs(F.r)
        print("%s: %d pairs | seen %s | best (phi %.2f) %s | none, refitted %s | none and none inside %s | largest difference %.1f km/s, over 5 km/s %d, over 10 %d | ln L best over none %.1f" % (nm, F.n, tail(np.bincount(F.b, minlength=NB)), r["v"], tail(P), tail(P0), tail(Pw), x.max(), (x > 5).sum(), (x > 10).sum(), r["d0"])); print("   shifts by colour", F.c[:4].round(2), "by brightness", F.c[4:].round(2), "| spread of difference / error, middle 68 per cent %.2f" % (np.diff(np.percentile((dv[use] - F.X @ F.c) / F.s, (16, 84)))[0] / 2), flush=True)
json.dump(out, open(EXT / ("after_%s%s.json" % (ARG[0], "".join("_" + x for x in ARG[1:]))), "w"))
