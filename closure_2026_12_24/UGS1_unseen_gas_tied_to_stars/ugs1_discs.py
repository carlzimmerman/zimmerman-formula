"""UGS1, discs: edge, edge minus inside, line widths with the unseen gas in the law. python3 -W ignore -B ugs1_discs.py check | read
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")]
import ugs1_gas as U, numpy as np, gsh1_edge as E; A, P = E.A, E.P; L10 = np.log10; LG = []
def S(s): print(s, flush=True); LG.append(s)
def misses(G, s, a0):
    o = []
    for g in G: ms, mg = L10(g["Ms"]), L10(g["Mg"]); b = np.maximum(g["st"] * (1 + U.molec(ms, s)) + g["gs"], 1.) + U.G * U.halo(ms, mg, g["r"], s) / g["r"]; y = L10(g["V"]) - L10(P.law(b, g["r"], a0)); o.append((y[-1], np.median(y[g["i"]])))
    return np.array(o).T
def sl(y, G, w=None): return A.beta(y, np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]), w, .5, 5)
def three(G, s, a0): e, i = misses(G, s, a0); return sl(e - i, G), sl(e, G), sl(i, G), float(np.median(e)), float(np.median(i))
def fore(t, s, a0, e=.12):
    if "sl" not in t: t["sl"] = A.slopes(t["ms"], t["mg"])
    a, b = t["sl"]; o = 0.; mg = t["mg"] + t["eg"] ** 2 * b; r = t["r"]
    for x, w in zip(*A.GH): ms = t["ms"] + e * e * a + e * x; o = o + w / A.GH[1].sum() * L10(P.law(1.12 * P.G * 10 ** ms / r * (1 + U.molec(ms, s)) + 1.28 * P.G * 10 ** mg / r + U.G * U.halo(ms, mg, r, s) / r, r, a0))
    return o
def width(t, s, a0): y = t["v"] - fore(t, s, a0); return A.beta(y, t["x"], t["mb"]), float(np.median(y))
NO = U.SET("NONE"); c0 = U.A0["canonical"]; L = E.atlas(); FR = E.prep(E.apertif(L) + E.wallaby(L)); SP = E.prep(E.sparc())
if sys.argv[1] == "check":
    ok = []; a = three(FR, NO, c0); b = three(SP, NO, c0); t = A.sample(); w = width(t, NO, c0)[0]; ok.append(max(abs(a[0] + .072), abs(b[0] + .050), abs(a[1] + .047), abs(b[1] + .055), abs(w + .062)) < .003); S("no gas put in: fresh edge minus inside %+.4f, edge %+.4f; SPARC %+.4f, %+.4f; line widths %+.4f (the record: -0.072 -0.047 -0.050 -0.055 -0.062): %s" % (a[0], a[1], b[0], b[1], w, ok[-1]))
    rng = np.random.default_rng(5101)
    for lab, H in (("fresh", FR), ("SPARC", SP)):
        r_ = {}
        for h in (0., 2.):
            put = [dict(g, gs=g["gs"] + U.G * h * g["Ms"] / g["r"][-1] * np.ones(len(g["r"])), g0=g["gs"]) for g in H]; o = []
            for _ in range(30):
                F = [dict(g, gs=g["g0"]) for g in E.fake(put, rng, c0)]; plain = three(F, NO, c0); mended = np.array([(lambda y: (y[-1], np.median(y[g["i"]])))(L10(g["V"]) - L10(P.law(g["st"] + g["gs"] + U.G * h * g["Ms"] / g["r"][-1], g["r"], c0))) for g in F]).T; o.append((*plain[:2], sl(mended[0] - mended[1], F), sl(mended[0], F)))
            r_[h] = np.mean(o, 0); S("%s, %g star masses planted inside the last ring (mass as r): law alone reads edge minus inside %+.3f, edge %+.3f; with the planted gas put in %+.3f, %+.3f (one sample scatters by %.3f, %.3f)" % (lab, h, *r_[h], *np.std(o, 0)[:2]))
        d = r_[2.] - r_[0.]; ok.append(d[1] < -.03 and abs(d[2]) < .012 and abs(d[3]) < .012); S("   planted less plain: law alone %+.3f (edge minus inside), %+.3f (edge); gas put in %+.3f, %+.3f: edge %s; edge minus inside drop beyond 0.03: %s" % (*d, ok[-1], d[0] < -.03))
    S("ALL PASSED" if all(ok) else "NOT ALL PASSED"); S(U.END); open(os.path.join(HERE, "ugs1_discs_check.out"), "w").write("\n".join(LG) + "\n")
if sys.argv[1] == "read":
    R = {}; t = A.sample(); J = json.load(open(os.path.join(A.HERE, "gsh1_edge.json"))); JW = json.load(open(os.path.join(A.HERE, "gsh1.json")))
    S("fresh %d, SPARC %d galaxies, line widths %d. Last ring, kpc (16/50/84): fresh %s, SPARC %s; line-width ring %s; star share of the ordinary mass: %s, %s, %s" % (len(FR), len(SP), len(t["ms"]), *["/".join("%.2g" % q for q in np.percentile(v, (16, 50, 84))) for v in ([g["r"][-1] for g in FR], [g["r"][-1] for g in SP], t["r"], [g["Ms"] / (g["Ms"] + g["Mg"]) for g in FR], [g["Ms"] / (g["Ms"] + g["Mg"]) for g in SP], 1 / (1 + 10 ** (t["mg"] - t["ms"])))]))
    for lab, H in (("fresh", FR), ("SPARC", SP)): S("%s, unseen gas of BEST inside the last ring, star masses: molecular %.3f, hot %.3f, cool %.3f" % (lab, *[np.median(v) for v in ([mol for g in H for mol in [U.mol(L10(g["Ms"]))]], [U.beta(g["r"][-1]) for g in H], [2.3 * U.line(g["r"][-1]) for g in H])]))
    ew = math.hypot(.021, 0), .014
    for ft, a0 in U.A0.items():
        er = (J["final|" + ft]["err"], .014); erw = JW[ft]["models"]["law"]["err"]; wt = np.array([1 / v ** 2 for v in er]); base = None
        S("[%s] observed less law with the gas put in: slope on gas share. Errors: fresh %.3f, SPARC %.3f, widths %.3f" % (ft, *er, erw)); S("  %-26s | edge minus inside fresh SPARC both (errors) share | edge fresh SPARC, share | widths, share | middle miss at the edge fresh SPARC, widths" % "gas")
        for n, s in [("none", NO)] + list(U.VAR.items()):
            f, p = three(FR, s, a0), three(SP, s, a0); w = width(t, s, a0); d = (f[0] * wt[0] + p[0] * wt[1]) / wt.sum(); ed = (f[1] * wt[0] + p[1] * wt[1]) / wt.sum(); q = (d, ed, w[0]); base = base or q; sh = [1 - a / b for a, b in zip(q, base)]; e_ = wt.sum() ** -.5; R[ft + "|" + n] = dict(d=d, z=d / e_, e=sh[0], edge=ed, edge_share=sh[1], width=w[0], width_share=sh[2], width_z=w[0] / erw, level=(f[3], p[3], w[1]), fresh=f, sparc=p)
            S("  %-26s | %+.3f %+.3f %+.3f (%+.1f) %4.0f%% | %+.3f %+.3f %4.0f%% | %+.3f (%+.1f) %4.0f%% | %+.3f %+.3f %+.3f" % (n, f[0], p[0], d, d / e_, 100 * sh[0], f[1], p[1], 100 * sh[1], w[0], w[0] / erw, 100 * sh[2], f[3], p[3], w[1]))
    S("How much is needed (canonical): total star masses h that bring the slope to zero, and what of it lies inside the last ring (median). none: no amount up to 3,000 does it")
    def need(f):
        x = np.geomspace(.1, 3000, 20); y = [f(h) for h in x]; k = np.flatnonzero((np.array(y[:-1]) < 0) & (np.array(y[1:]) >= 0))
        return None if not len(k) else (float(np.exp(np.interp(0, (y[k[0]], y[k[0] + 1]), np.log((x[k[0]], x[k[0] + 1]))))), max(y))
    for n, sh in U.SHAPES:
        o = []
        for lab, H in (("fresh", FR), ("SPARC", SP)):
            ins = float(np.median([sh(g["r"][-1]) for g in H]))
            for k, kn in ((1, "edge"), (0, "edge minus inside")):
                r = need(lambda h: three(H, (lambda S_, r_, h=h: h * S_ * sh(r_)), c0)[k]); 
                if r is None: r = (None, max(three(H, (lambda S_, r_, h=h: h * S_ * sh(r_)), c0)[k] for h in (3, 10, 30, 100, 300, 1000)))
                o.append("%s %s: %s" % (lab, kn, "none, best %+.3f" % r[1] if r[0] is None else "total %.3g, inside the ring %.2g, edge level then %+.3f" % (r[0], r[0] * ins, three(H, (lambda S_, r_, h=r[0]: h * S_ * sh(r_)), c0)[3]))); R["need|%s|%s|%s" % (n, lab, kn)] = (r[0], None if r[0] is None else r[0] * ins)
        r = need(lambda h: width(t, (lambda S_, r_, h=h: h * S_ * sh(r_)), c0)[0]); o.append("widths: " + ("none" if r is None else "total %.3g, inside the ring %.2g" % (r[0], r[0] * float(np.median(sh(t["r"])))))); S("  %-28s %s" % (n, " | ".join(o)))
    S(U.END); json.dump(R, open(os.path.join(HERE, "ugs1_discs.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ugs1_discs.out"), "w").write("\n".join(LG) + "\n")
if sys.argv[1] == "close":   # after the reading: gas packed close in, where the edge would count it; and how much brings the trend to 2 errors
    wt = np.array([1 / .021 ** 2, 1 / .014 ** 2]); two = 2 * wt.sum() ** -.5; S("Gas packed close in, canonical. h star masses in all; slopes left over: edge minus inside (fresh, SPARC, both, errors), edge (fresh, SPARC), widths; middle miss at the edge (fresh, SPARC), inside (fresh, SPARC)")
    for n, sh in (("mass as r, edge 20 kpc", lambda r: U.line(r, 20.)), ("mass as r, edge 40 kpc", lambda r: U.line(r, 40.)), ("ring of gas at 0.6 to 1 of the last ring", None)):
        for h in (.5, 1., 2., 4., 8.):
            if sh is None:
                o = []
                for H in (FR, SP):
                    m = []
                    for g in H: q = np.clip((g["r"] / g["r"][-1] - .6) / .4, 0, 1); b = np.maximum(g["st"] + g["gs"], 1.) + U.G * h * g["Ms"] * q / g["r"]; y = L10(g["V"]) - L10(P.law(b, g["r"], c0)); m.append((y[-1], np.median(y[g["i"]])))
                    e, i = np.array(m).T; o.append((sl(e - i, H), sl(e, H), sl(i, H), np.median(e), np.median(i)))
                w = float("nan")
            else: s = lambda S_, r_, h=h: h * S_ * sh(r_); o = [three(H, s, c0) for H in (FR, SP)]; w = width(t_, s, c0)[0] if "t_" in globals() else width(globals().setdefault("t_", A.sample()), s, c0)[0]
            d = (o[0][0] * wt[0] + o[1][0] * wt[1]) / wt.sum(); S("  %-42s h %.1f | %+.3f %+.3f %+.3f (%+.1f) | %+.3f %+.3f | %+.3f | edge %+.3f %+.3f inside %+.3f %+.3f" % (n, h, o[0][0], o[1][0], d, 2 * d / two, o[0][1], o[1][1], w, o[0][3], o[1][3], o[0][4], o[1][4]))
    x = [np.array([g["x"] for g in H]) for H in (FR, SP)]; S("size of the last ring with gas share at equal mass, dex per dex: fresh %+.2f, SPARC %+.2f" % tuple(sl(L10(np.array([g["r"][-1] for g in H])), H) for H in (FR, SP))); S(U.END); open(os.path.join(HERE, "ugs1_discs_close.out"), "w").write("\n".join(LG) + "\n")
