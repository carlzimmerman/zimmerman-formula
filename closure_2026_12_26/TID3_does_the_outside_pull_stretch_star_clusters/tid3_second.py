"""TID3, after both readings (no vote): the second program's stored shapes, set beside the first program's. (1) The hearts seen from the side. (2) How far the real sky lies from the second program's own made-up skies. (3) All hearts together.
(4), (5), (6) were asked for by the independent reader of the paper: is what is left above Newton MOND's pattern, does noise in what MOND asks make U too small, and where does a law stand that switches off faster.
Uses BLIND/chain.py as it stands and changes nothing there. python3 -B -W ignore tid3_second.py -> tid3_second.out, tid3_second.json"""
import os, re, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(HERE, "BLIND"); sys.path.insert(0, B); os.chdir(B)
from chain import *; from ask_real import real
OUT, J = [], {}; say = lambda s: (print(s), OUT.append(s)); c, P = clusters(); R = pickle.load(open(EXT3 + "/read3.pkl", "rb")); Y, V = R["Y"], R["V"]; le = json.load(open("liberr.json"))
get = lambda t, k: np.load(EXT3 + "/ask_%s_%s.npz" % (t, k))["A"][:, :2]; sc = lambda k: (stretch(c.R.values, A0.get(k, A0["A"])) / stretch(R0, A0.get(k, A0["A"])))[:, None]; N = get("main", "N"); M = {k: N + (get("main", k) - get("main", "N2")) * sc(k) for k in "ABCQ"}
say("1. THE HEARTS SEEN FROM THE SIDE, second program (its own measure of the heart; A, B, C, Q as in its report)")
f = np.degrees(np.arccos(np.clip(c.c2f.values, -1, 1)) / 2)
for lo, hi in ((0, 15), (15, 30), (0, 30), (0, 18.435)):
    q = (f >= lo) & (f < hi); o, e = mean3(Y[q, 0], V[q, 0]); n = mean3(N[q, 0], V[q, 0])[0]; v = {k: [float(x) for x in ((o - n) / (mean3(M[k][q, 0], V[q, 0])[0] - n), e / (mean3(M[k][q, 0], V[q, 0])[0] - n))] for k in M}; J["%g to %g" % (lo, hi)] = v
    say("   l direction %g to %g degrees from the line, %d clusters: heart %.4f +- %.4f, Newton %.4f, MOND %s; share of the way to MOND: %s" % (lo, hi, q.sum(), o, e, n, " ".join("%.4f" % mean3(M[k][q, 0], V[q, 0])[0] for k in M), "; ".join("%s %.2f +- %.2f" % (k, *v[k]) for k in v)))
say("2. THE REAL SKY AND THE SECOND PROGRAM'S OWN MADE-UP SKIES (made before the reading; the fit that votes; lost stars by four groups of spread, as in the reading)")
S = {}
for l in open("OUT_skyfit.txt"):
    m = re.match(r"([ABN]) (\d) groups A: K (-?[\d.]+)\+-[\d.]+ B (-?[\d.]+)\+-.*?\| B: K (-?[\d.]+)\+-[\d.]+ B (-?[\d.]+)\+-.*\| ([A-Z ]+)$", l)
    if m: S.setdefault(m.group(1), []).append((float(m.group(3)), float(m.group(5)), m.group(7).strip(), float(m.group(4)), float(m.group(6))))
al = [x for k in S for s in S[k] for x in s[:2]]; J["Newton skies"] = [min(x for s in S["N"] for x in s[:2]), max(x for s in S["N"] for x in s[:2])]; J["MOND skies"] = [min(x for k in "AB" for s in S[k] for x in s[:2]), max(x for k in "AB" for s in S[k] for x in s[:2])]; J["words"] = {k: sorted({s[2] for s in S[k]}) + [len(S[k])] for k in S}
say("   Newton's skies %.2f to %.2f, MOND's %.2f to %.2f; words %s" % (*J["Newton skies"], *J["MOND skies"], J["words"]))
for j, k in enumerate("AB"):
    u, e = R["R"][k]["K"][:2]; e = float(np.hypot(e, le[k]["K"])); m = float(np.mean([s[j] for s in S[k]])); n = float(np.mean([s[j] for s in S["N"]])); J["sky " + k] = [float(u), e, m, n, (m - u) / e, (u - n) / e, (1 - u) / e, u / e]
    say("   set %s: real %.3f +- %.3f; MOND's skies made and read with this set %.3f on average, %.1f errors above it; Newton's skies %.3f, %.1f errors below it; U = 1 lies %.1f errors away, U = 0 %.1f" % (k, *J["sky " + k][:3], J["sky " + k][4], n, *J["sky " + k][5:]))
for j, k in enumerate("AB"):
    u, e = R["R"][k]["B"][:2]; e = float(np.hypot(e, le[k]["B"])); m, n = (float(np.mean([s[3 + j] for s in S[q]])) for q in (k, "N")); J["guard " + k] = [float(u), e, m, n, (m - u) / e]; say("   the guard, set %s: real %.3f +- %.3f; MOND's skies %.3f on average, %.1f errors above it; Newton's skies %.3f" % (k, u, e, m, (m - u) / e, n))
u, e = R["R"]["C"]["K"][:2]; e = float(np.hypot(e, le["C"]["K"])); J["sky C"] = [float(u), e, None, None, None, None, (1 - u) / e, u / e]; say("   set C: real %.3f +- %.3f; no skies were made; U = 1 lies %.1f errors away, U = 0 %.1f" % (u, e, (1 - u) / e, u / e))
g = np.isfinite(Y[:, 0]); o, e = mean3(Y[:, 0], V[:, 0]); n = mean3(N[:, 0], V[:, 0])[0]; J["excess"] = [float(o - n), float(e)]; say("3. All hearts together: %.4f more than Newton asks, +- %.4f" % (o - n, e))
say("4. IS WHAT IS LEFT ABOVE NEWTON MOND'S PATTERN? What MOND asks beyond Newton is dealt to the wrong clusters, 40 times; the program's own fit")
PP, EE = get("P", "N") - N, get("E", "N") - N; D = {k: M[k] - N for k in "ABC"}; rng = np.random.default_rng(26); perm = [rng.permutation(len(c)) for _ in range(40)]; fitu = lambda y, d, f: fits(y, V, N, d, PP, EE, B=2)[f][0]; z = rng.normal(size=N.shape) * np.sqrt(V + .03 ** 2)
for k in "ABC":
    v = {}
    for name, y in (("real sky", Y[:, :2]), ("Newton alone", N + z), ("Newton and a fifth of MOND's pattern", N + .2 * D[k] + z), ("Newton and the excess seen, alike in all", N + np.array([J["excess"][0], .019]) + z)): a = [fitu(y, D[k][q], "K") for q in perm]; v[name] = [float(fitu(y, D[k], "K")), float(np.mean(a)), float(np.std(a, ddof=1))]
    J["dealt " + k] = v; say("   set %s: %s" % (k, "; ".join("%s: right clusters %.2f, wrong ones %.2f (scatter %.2f)" % (n, *q) for n, q in v.items())))
g = np.isfinite(Y[:, 0] + V[:, 0] + N[:, 0]); w = 1 / (V[g, 0] + .03 ** 2); x = np.stack([np.ones(g.sum()), c.c2f.values[g]], 1); C = np.linalg.inv(x.T @ (x * w[:, None])); slope = lambda y: (C @ (x.T @ (w * y[g])))[1]; d = Y[g, 0] - N[g, 0]; d = d - x @ (C @ (x.T @ (w * d))); e = np.sqrt((C @ ((x * (w * d)[:, None]).T @ (x * (w * d)[:, None])) @ C)[1, 1]); J["slope"] = [float(slope(Y[:, 0] - N[:, 0])), float(e), *[float(slope(D[k][:, 0])) for k in "ABC"]]
say("   the hearts' excess over Newton grows with cos 2f (1 from the side, -1 end on) by %.4f +- %.4f; MOND asks %.4f %.4f %.4f (A, B, C)" % tuple(J["slope"]))
say("5. DOES NOISE IN WHAT MOND ASKS MAKE U TOO SMALL? Asked by one half of the made-up clusters, tested with the other half (mean of three ways to halve them, each both ways)")
def crossed(d, q, guard, N=N, Y=Y):
    """as the program's K or B, but the asked step d is tested with a second, independent one, q; N: what Newton asks, from the same half as d"""
    n = len(c); st = lambda a: np.r_[a[:, 0], a[:, 1]]; o, e = np.ones(n), np.zeros(n); X = [np.r_[e, o], st(PP), st(EE)] + ([np.r_[o, e]] if guard else []); A, Q = np.stack([st(d)] + X, 1), np.stack([st(q)] + X, 1); y, v = st(Y[:, :2] - N), st(V); g = np.isfinite(y + v + A.sum(1) + Q.sum(1)); A, Q, y, v = A[g], Q[g], y[g], v[g]; t = .03 ** 2
    for _ in range(6): w = 1 / (v + t); a = np.linalg.solve(Q.T @ (A * w[:, None]), Q.T @ (w * y)); r = y - A @ a; t = max((w ** 2 * (r ** 2 - v)).sum() / (w ** 2).sum(), 1e-5)
    return a[0]
for k in "ABC":
    v = []
    for s_ in (1, 2, 3): h = [(get("s%d%d" % (s_, i), k) - get("s%d%d" % (s_, i), "N2")) * sc(k) for i in (0, 1)]; v += [[crossed(h[i], h[1 - i], gd, get("s%d%d" % (s_, i), "N")) for gd in (False, True)] for i in (0, 1)]
    J["crossed " + k] = [float(x) for x in np.mean(v, 0)]; say("   set %s: vote %.2f, guard %.2f; as read %.2f, %.2f; the crossed vote is %.1f of the program's errors above 0" % (k, *J["crossed " + k], R["R"][k]["K"][0], R["R"][k]["B"][0], J["crossed " + k][0] / J["sky " + k][1]))
say("   The check of this check: made-up shapes with a known U; the two halves get noise of their own, made from the differences between the real halves (three splits, both signs)")
half_ = lambda t, k: [get("s%d%d" % (t, i), k) for i in (0, 1)]; z2 = rng.normal(size=N.shape) * np.sqrt(V + .03 ** 2)
for k in "ABC":
    dN, dD = {}, {}
    for t in (1, 2, 3): a, b, q = half_(t, "N"), half_(t, k), half_(t, "N2"); dN[t] = (a[0] - a[1]) / 2 ** .5; dD[t] = ((b[0] - q[0]) - (b[1] - q[1])) * sc(k) / 2 ** .5
    v = {}
    for u in (0., .2, 1.):
        got = []
        for t1, t2 in ((1, 2), (2, 3), (3, 1)):
            for g1, g2 in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                Na, Nb, Da, Db = N + g1 * dN[t1], N + g2 * dN[t2], D[k] + g1 * dD[t1], D[k] + g2 * dD[t2]; y = N + u * D[k] + z2; Nf, Df = (Na + Nb) / 2, (Da + Db) / 2; got.append([crossed(Df, Df, False, Nf, y), np.mean([crossed(Da, Db, False, Nf, y), crossed(Db, Da, False, Nf, y)]), np.mean([crossed(Da, Db, False, Na, y), crossed(Db, Da, False, Nb, y)])])
        v["U %g" % u] = [float(x) for x in np.mean(got, 0)]
    b0 = float(crossed(D[k], D[k], False, N, N + z2)); J["check " + k] = v; J["check, no noise in what is asked " + k] = b0
    say("   set %s (this sky without noise in what is asked reads %.2f for U = 0): " % (k, b0) + "; ".join("true %s: as read %.2f, crossed with one Newton for both halves %.2f, each half with its own Newton %.2f" % (n[2:], *q) for n, q in v.items()))
say("6. A LAW THAT SWITCHES OFF FASTER (the standard one): 0.59 of MOND's step on canonical")
for k in "AB": u, e, m, n = J["sky " + k][:4]; J["faster " + k] = (n + .59 * (m - n) - u) / e; say("   set %s: by the program's own skies its answer would read %.2f, %.1f errors above the real sky" % (k, n + .59 * (m - n), J["faster " + k]))
open(os.path.join(HERE, "tid3_second.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "tid3_second.json"), "w"), indent=1)
