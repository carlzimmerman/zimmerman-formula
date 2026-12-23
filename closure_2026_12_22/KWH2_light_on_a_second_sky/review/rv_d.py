from rv_lib import *; import time, json; t0 = time.time(); from scipy.stats import chi2, norm
D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; R12 = list(range(12)); FTS = ("canonical", "alt"); MU = (3.5, 5., 6.3, 7., 8., 10.); T5 = [(f, m, .5) for f in FTS for m in MU]
FI = [(f, m, t) for f in FTS for m in (2., 2.5, 3., 3.5, 4., 4.5, 5., 5.6, 6.3, 7., 7.5, 8., 9., 10.) for t in (.5, .8, .95)]
B1, B2 = ([D.bin(b) for b in range(4)] for D in (D1, D2)); M1, M2 = mods(B1, FI + ["ORD"]), mods(B2, FI + ["ORD"]); pp = lambda r: [(B1, M1, r, None), (B2, M2, r, None)]
print("== light, both skies, row without rings beyond 400, stiffnesses between the page's (S over ordinary halos)"); o = fit(pp(V4), "ORD")
for f in FTS:
    for t in (.5, .8, .95): print(f"{f} theta {t:g}: " + "; ".join(f"{m:g} {math.sqrt(max(fit(pp(V4), (f, m, t)) - o, 0)):.2f}" for m in sorted({k[1] for k in FI})), flush=True)
print("\n== extra flat signal beyond 250 kpc, free for each mass bin, no prior (0 to 4), for every model alike")
def free(r, k, lo=0., hi=4.):
    g = np.arange(lo, hi + .01, .25); tot = 0; E = []
    for b in range(4):           # A held at 1: the company is under 0.15 everywhere
        c = []
        for e in g:
            q = 0
            for B, M in ((B1, M1), (B2, M2)): x = np.zeros(12); x[9:] = e; W = icov(B[b]["C"], B[b]["n"], r); d = (B[b]["y"] - M[k][b] - x - CO[0][b])[:, :, r].reshape(-1, len(r)); q = q + np.einsum("ij,jk,ik->i", d, W, d)
            c.append(q.min())
        tot += min(c); E.append(float(g[int(np.argmin(c))]))
    return tot, E
for n, r in (("main", V), ("no rings beyond 400", V4), ("twelve rings, 60 to 1000 kpc", R12)):
    o, e = free(r, "ORD"); print(f"{n}: ordinary {o:.1f} E {e}"); [print(f"   {f}: " + "; ".join(f"{m:g} {math.sqrt(max(c - o, 0)):.2f} E {E}" for m in MU for c, E in [free(r, (f, m, .5))]), flush=True) for f in FTS]
print("\n== line 1 (light in the weak row with extra signal E, and the lone pairs) at theta 0.5, least over 3.5 5 6.3 8 10")
J = json.load(open(os.path.dirname(HERE) + "/kwh2_line1.json"))
for E in (0., .5, 1., 1.5, 2.):
    e = np.zeros((4, 12)); e[:, 9:] = E
    for f in FTS:
        s = S(pp(V4), [(f, m, .5) for m in (3.5, 5., 6.3, 7., 8., 10.)], extra=e)[1]; print(f"E {E:g} {f}: " + "; ".join(f"{n.split('|')[1]} {min(math.hypot(s[f, float(m), .5], v['pairs'][m]) for m in ('3.5', '5', '6.3', '8', '10')):.2f}" for n, v in J.items() if n.startswith(f + "|")), flush=True)
SM = json.load(open(os.path.dirname(HERE) + "/kwh2_sum.json")); ns = lambda c, k=5: float(norm.isf(chi2.sf(c, k) / 2)); print("\n== the page's sum with the same extra signal (rows of light: only the one without rings beyond 400), plain errors, 5 numbers")
for E in (0., .5, 1., 1.5, 2.):
    e = np.zeros((4, 12)); e[:, 9:] = E; print(f"E {E:g}: " + "; ".join(f"{f} " + "%.2f at theta %g, %g" % min((ns(S(pp(V4), [(f, q['mu'], q['th'])], extra=e)[1][f, q['mu'], q['th']] ** 2 + q['other'] ** 2 + q['bullet'] ** 2 + q['mw'] ** 2), q['th'], q['mu']) for q in SM[f]["table"] if q["mu"] >= 6.) for f in FTS), flush=True)
print("\n== strength of the light: one factor on the joint fit's ordinary halos"); F = fit(pp(V), "ORD", full=True)
for lab, D, src in (("KiDS", D1, "0.2"), ("KiDS, 0.3 behind", D1, "0.3"), ("DECADE", D2, "0.2"), ("DECADE, 0.3 behind", D2, "0.3"), ("DECADE, extra sources left", D2, "left"), ("DECADE, two far bins", D2, "far"), ("DECADE, box", D2, "box")):
    for n, r in (("all rings", V), ("250 to 630 kpc", [9, 10]), ("inside 250 kpc", V[:9])):
        a = e = 0; P = []
        for b in range(4): x = D.bin(b, src=src); m = (M2["ORD"][b][F["ij"][b]])[r]; W = icov(x["C"], x["n"], r); u, w = m @ W @ x["y"][r], m @ W @ m; a += u; e += w; P.append(f"{u / w:.2f}+-{w ** -.5:.2f}")
        print(f"{lab}, {n}: {a / e:.3f} +- {e ** -.5:.3f}; by mass bin " + " ".join(P))
print("\n== DECADE's light 10 per cent weaker or stronger; rows combined; N and X free for each sky")
def line(lab, parts):
    for f in FTS: o, s = S(parts, [k for k in T5 if k[0] == f]); print(f"{lab}, {f}: ordinary {o:.1f}; " + " ".join(f"{s[f, m, .5]:.2f}" for m in MU), flush=True)
for fa in (.9, 1.1):
    B = [dict(x, y=x["y"] * fa, C=x["C"] * fa ** 2) for x in B2]
    for n, r in (("main", V), ("no rings beyond 400", V4)): line(f"DECADE x {fa}, {n}", [(B1, M1, r, None), (B, M2, r, None)])
for lab, kw in (("scatter 0.25", dict(scat=.25)), ("0.3 behind", dict(src="0.3")), ("lone by 0.6 dex", dict(l6=1))):
    p = []
    for D in (D1, D2): k = dict(kw); l = k.pop("l6", 0); B = [D.bin(b, sel=D.c["l6"] if l else None, **k) for b in range(4)]; p.append((B, mods(B, T5 + ["ORD"]), V4, None))
    line(f"no rings beyond 400 and {lab}", p)
for n, r in (("main", V), ("no rings beyond 400", V4)):
    for f in FTS: g = lambda k: fit([(B1, M1, r, None)], k) + fit([(B2, M2, r, None)], k); o = g("ORD"); print(f"each sky its own N and X, {n}, {f}: ordinary {o:.1f}; " + " ".join(f"{math.copysign(abs(g((f, m, .5)) - o) ** .5, g((f, m, .5)) - o):.2f}" for m in MU), flush=True)
print(f"{time.time()-t0:.0f} s")
