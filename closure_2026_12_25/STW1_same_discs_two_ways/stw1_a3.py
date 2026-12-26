"""STW1 addendum A3, first program: a0 from lines built, on ALFALFA's lines. Rules: ADDENDUM_A3.md, committed alone before this file.
    nice -n 5 python3 -B -W ignore stw1_a3.py mock                  known answer (b): made-up discs on the law, a0 = 0.8e-10, ALFALFA's errors and cut
    nice -n 5 python3 -B -W ignore stw1_a3.py read                  H1 to H4
    nice -n 5 python3 -B -W ignore stw1_a3.py lines                 shown: PLG1's first two lines, line against line
    nice -n 5 python3 -B -W ignore stw1_a3.py rows                  shown: what the builder's own choices do to a0
    nice -n 5 python3 -B -W ignore stw1_a3.py apart                 shown: ALFALFA's discs without a FASHI line in LWT1's table, and the same galaxies read twice
    nice -n 5 python3 -B -W ignore stw1_a3.py plg1 [_both]          shown: PLG1's part A on A1's mended list with ALFALFA's two slips mended as well (its own signal to noise, widths at rest)
Everything that builds lines is LWT1's, through stw1_a2.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import json, math, os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, stw1_a2 as P; L, A, T, say, L10 = P.L, P.A, P.T, P.say, np.log10
UNIT = L.A0["canonical"] / 9.3603e-11; AT = dict(np.load(os.path.join(L.EX, "car1", "atlas.npz"))); WAYS = (("masses as listed", False), ("errors of masses undone", True)); NEED = 15.
def fields(ms, hi, D, inc, W, k, eg):
    e = dict(ms=ms, mg=hi + L.HE, eg=eg, Rd=L.KD * AT["a50"][k] * D * 1e3 / 206265, sersic=np.nan_to_num(AT["n"][k], nan=1.4), inc=inc, W=W, D=D, k=k); e["mb"], e["x"] = L.xof(e["ms"], e["mg"]); return e
def keep(e): return L.cut(e, (e["ms"] >= 9.3) & (e["ms"] < 11.3) & (e["D"] >= 30) & (e["inc"] >= 45) & np.isfinite(e["Rd"]) & (e["Rd"] > 0))
def strong(e, col="snr"): V = dict(ms=e["ms"], hi=e["mg"] - L.HE, lv=L10(e["W"] / 2 / np.sin(np.radians(e["inc"]))), W=e["W"], snr=e[col], tilt=e["inc"]); return L.cut(e, A.safe(V, NEED) & (e[col] >= NEED))
def alfalfa():
    """ALFALFA's discs of LSP1's table, widths at rest, star masses corrected, one scale of distance. Signal to noise is the survey's own, from its catalogue. The table's column (kept as `snt`) is that times sqrt(width / 200): my first reading took it for the survey's, and the cut then let broad lines in and kept narrow ones out (stw1_a3_read_first.out)"""
    d = pd.read_pickle(os.path.join(L.EX, "lsp1", "radio_all.pkl")); d = d[d.tel == "A"].drop_duplicates("k").reset_index(drop=True); z = d.cz.values.astype(float) / A.KM; s = 70 / T.H0; gr = d.gr.values.astype(float); e = fields(d.lms.values.astype(float) + A.shift(z, gr, "radio") + 2 * math.log10(s), d.lmhi.values.astype(float) + 2 * math.log10(s), d.D.values.astype(float) * s, d.inc.values.astype(float), d.W.values.astype(float) / (1 + z), d.k.values.astype(int), np.full(len(d), .06)); h = T.B.tsv("alfalfa_a100_haynes2018.tsv").drop_duplicates("AGC").set_index("AGC"); own = h.SNR.reindex(d.id.astype(str).str.lstrip("A").str.lstrip("0")).values.astype(float); assert np.isfinite(own).all(); e.update(snr=own, snt=d.snr.values.astype(float), z=z, wt=np.ones(len(d)), tel=np.full(len(d), "A")); return keep(e)
def fashi():
    s = 74 / T.H0; l = 2 * math.log10(s); t = L.table(); f = A.catalogue().reindex(t["n"]); t["C"] = f.completeness.values.astype(float); t["ms"] = t["ms"] + A.shift(f.v_opt.values.astype(float) / A.KM, t["gr"], "radio") + l; t["mg"] = t["mg"] + l; t["Rd"] = t["Rd"] * s; t["D"] = t["D"] * s; t["mb"], t["x"] = L.xof(t["ms"], t["mg"]); t["wt"] = 1 / np.maximum(t["C"], .05); t["tel"] = np.full(len(t["n"]), "F"); return keep(L.cut(t, t["comp"] == 0))
def curved():
    """STW1's discs with a curve and a line; those of ALFALFA would need their widths at rest: all here are FASHI's"""
    Q = [q for q in A.curves(True) if q["tel"] == "F" and AT["a50"][q["k"]] > 0]; R = [(q, T.curve_way(q), T.width_way(q)) for q in Q]; R = [r for r in R if r[1] is not None]; c = lambda i, j: np.array([r[i][j] for r in R]); e = fields(c(2, 3), c(2, 4), np.array([r[0]["D"] for r in R]), np.array([r[0]["tilt"] for r in R]), np.array([r[0]["W50"] for r in R]), np.array([r[0]["k"] for r in R]), np.full(len(R), .05)); e.update(yc=2 * c(1, 2) - L10(c(1, 0)), gc=c(1, 1) / c(1, 0), yw=2 * c(2, 2) - L10(c(2, 0)), gw=c(2, 1) / c(2, 0), n=np.array([r[0]["n"] for r in R])); return e
def rule(e):
    """the old way: one rule from width to speed at the ring"""
    hi = e["mg"] - L.HE; _, x = T.B.mbx(e["ms"], hi); r = np.zeros(len(hi)); w = L10(e["W"] / (2 * np.sin(np.radians(e["inc"]))) / 150.); lv = np.zeros(len(hi))
    for t, n, h in (("F", "width_fashi", 74.), ("A", "width_alfalfa", 70.)): k = e["tel"] == t; s = h / T.H0; lv[k] = T.NUM[n]["p0"] + T.NUM[n]["p1"] * w[k]; r[k] = T.ringof(hi[k] - 2 * math.log10(s)) * s
    lv = lv + math.log10(150.) + T.NUM["lean"] * x; own = T.G * (1.12 * 10 ** e["ms"] + 1.28 * 10 ** e["mg"]) / r; return 2 * lv - L10(r), own / r
def fall(r, e, w, g, n=100):
    X = np.stack([np.ones(len(w))] + [x - np.median(x) for x in (e["ms"], e["mg"], L10(e["D"] / 100))], 1)
    def fit(i):
        h = np.ones(len(i))
        for _ in range(25): t = h * w[i]; p = np.linalg.lstsq(X[i] * np.sqrt(t)[:, None], r[i] * np.sqrt(t), rcond=None)[0]; h = 1 / np.maximum(abs(r[i] - X[i] @ p), .03)
        return p[1:]
    i = np.arange(len(w)); return fit(i), np.std([fit(g.integers(0, len(w), len(w))) for _ in range(n)], 0, ddof=1)
def mock():
    """true masses, tilts, sizes = the listed ones; lines by the law with 0.8e-10; then ALFALFA's errors; ALFALFA's cut on discs moved a little in flux. The page asks for discs on the law: no tail. My first run had a tail of slow discs in it (1 in 10, half a normal of 0.15 dex) and missed by a hair, -0.032 / -0.032; with the tail, and before any cut, shown beside"""
    e0 = alfalfa(); d = L.donors("SPARC"); D_ = math.log10(.8e-10)
    for tail in (False, True):
        o, a, b_ = [], [], []
        for s in range(3):
            g = np.random.default_rng(900 + s); j = g.integers(0, len(e0["W"]), 9000); t = {k: v[j] for k, v in e0.items()}; n = len(j); N = lambda q: g.normal(size=n) * q; up = 10 ** g.uniform(-.5, .1, n); pk = L.pick(d, t["mb"], t["x"], K=6)[np.arange(n), g.integers(0, 6, n)][:, None]; lw = L.logw(t, .8e-10 * UNIT, None, d, pk, e=0., shrink=False) + N(.05); sl = np.where(g.random(n) < .1, abs(N(.15)), 0); lw = lw - sl * tail; W = 10 ** lw
            u = dict(t, W=W, snr=t["snr"] * up * np.sqrt(t["W"] / W), ms=t["ms"] + N(.12), mg=t["mg"] + N(1.) * t["eg"], Rd=t["Rd"] * 10 ** N(.05)); u["mb"], u["x"] = L.xof(u["ms"], u["mg"]); u["snt"] = u["snr"] * np.sqrt(W * (1 + t["z"]) / 200); u = keep(u); v = strong(u)
            for q, z in ((a, u), (o, v), (b_, strong(u, "snt"))): slp = L.density(z); q.append([P.a0of(P.misses(z, slp, d, w), z["wt"]) for _, w in WAYS])
        x, y, c_ = np.mean(o, 0) - D_, np.mean(a, 0) - D_, np.mean(b_, 0) - D_
        if not tail: ok = (abs(x) < .03).all(); say("discs on the law, scatter 0.05 dex, as the page asks")
        else: say("shown: the same with a tail of slow discs, 1 in 10")
        [say(f"   {('PASS' if abs(b) < .03 else 'FAIL') if not tail else '    '} three made-up surveys, planted a0 0.800e-10, {n}: back {.8 * 10 ** b:.3f}, {b:+.4f} dex; all discs before the cut {c:+.4f}; cut by the table's column, as I first read, {e_:+.4f}") for (n, _), b, c, e_ in zip(WAYS, x, y, c_)]
    say("KNOWN ANSWER (b): " + ("PASS" if ok else "NOT PASSED")); T.save("a3_mock")
def setup():
    F, Al, Q = strong(fashi()), strong(alfalfa()), curved(); slp = L.density({k: np.r_[F[k], Al[k]] for k in ("ms", "mg")}); return F, Al, Q, slp, L.donors("SPARC")
def read():
    F, Al, Q, slp, d = setup(); g = np.random.default_rng(13); say(f"STW1 A3, first program: ALFALFA {len(Al['W'])} discs (middle distance {np.median(Al['D']):.0f} Mpc), FASHI {len(F['W'])} ({np.median(F['D']):.0f}), with curves {len(Q['W'])} ({np.median(Q['D']):.0f}). One scale of distance, a0 in 1e-10, steps in dex. In brackets chance; 0.045 dex is shared by all built lines"); S = {}; J = {}
    near = {}
    for n, W in (("F", F), ("A", Al)): V = dict(ms=W["ms"], hi=W["mg"] - L.HE); N = [T.near(V, a, b, n=60) for a, b in zip(Q["ms"], Q["mg"] - L.HE)]; near[n] = N
    for lab, way in WAYS:
        Y = {n: P.misses(e, slp, d, way) for n, e in (("F", F), ("A", Al), ("Q", Q))}; R = {n: rule(e) for n, e in (("F", F), ("A", Al))}; wt = dict(F=F["wt"], A=Al["wt"]); one = np.ones(len(Q["W"])); say(f"\n{lab.upper()}")
        num = lambda n, i: np.array([P.a0of(Y[n][i], wt[n][i]), A.level(R[n][0][i], R[n][1][i], wt[n][i])]); v = {n: num(n, np.arange(len(wt[n]))) for n in "FA"}; b = {n: np.array([num(n, g.integers(0, len(wt[n]), len(wt[n]))) for _ in range(100)]) for n in "FA"}
        for n, t in (("F", "FASHI"), ("A", "ALFALFA")): say(f"   {t:8s} lines built {10 ** (v[n][0] + 10):.3f} ({b[n][:, 0].std(ddof=1):.3f}), by the rule {10 ** (v[n][1] + 10):.3f} ({b[n][:, 1].std(ddof=1):.3f})")
        h1, e1 = v["A"][0] - v["F"][0], math.hypot(b["A"][:, 0].std(ddof=1), b["F"][:, 0].std(ddof=1)); h3, e3 = v["A"][1] - v["A"][0], (b["A"][:, 1] - b["A"][:, 0]).std(ddof=1); say(f"   H1 ALFALFA less FASHI, lines built {h1:+.3f} +- {e1:.3f}: {'SAME' if abs(h1) < max(.06, 2 * e1) else 'NOT THE SAME'}"); h2 = {}
        for n, t in (("A", "ALFALFA"), ("F", "FASHI")):
            ok = [i for i, q in enumerate(near[n]) if q is not None]; M = np.array([near[n][i] for i in ok]); ok = np.array(ok); f = lambda j: np.array([T.a0(Q["yc"][ok[j]], Q["gc"][ok[j]]), P.a0of(Y["Q"][ok[j]], one[ok[j]]), T.a0(Q["yw"][ok[j]], Q["gw"][ok[j]]), P.a0of(Y[n][M[j].ravel()], wt[n][M[j].ravel()]), A.level(R[n][0][M[j].ravel()], R[n][1][M[j].ravel()], wt[n][M[j].ravel()])]); u = f(np.arange(len(ok))); c = np.array([f(g.integers(0, len(ok), len(ok))) for _ in range(200)]); q = lambda i, j: (u[i] - u[j], (c[:, i] - c[:, j]).std(ddof=1)); s = lambda i, j: "%+.3f +- %.3f" % q(i, j); h2[n] = q(0, 3)
            say(f"   {len(ok)} discs with curves and {t}'s discs like them (middle {np.median((F if n == 'F' else Al)['D'][M]):.0f} Mpc): curve {10 ** (u[0] + 10):.3f}, their own lines built {10 ** (u[1] + 10):.3f}, by the rule {10 ** (u[2] + 10):.3f}; look-alikes, lines built {10 ** (u[3] + 10):.3f}, by the rule {10 ** (u[4] + 10):.3f}\n      step, lines built {s(0, 3)} (curve less own line {s(0, 1)}, own line less look-alikes {s(1, 3)}); by the rule {s(0, 4)}")
        say(f"   H2 step to ALFALFA's discs, lines built {h2['A'][0]:+.3f} +- {h2['A'][1]:.3f}: {'GONE' if abs(h2['A'][0]) < max(.05, 2 * h2['A'][1]) else 'STANDS'}"); say(f"   H3 rule less lines built, ALFALFA {h3:+.3f} +- {e3:.3f}: {'THE RULE READS LOW' if h3 < -.05 and h3 < -3 * e3 else 'NOT SO'}; FASHI {v['F'][1] - v['F'][0]:+.3f}")
        for n, t, e in (("A", "ALFALFA", Al), ("F", "FASHI", F)):
            r = P.owna0(Y[n], v[n][0]); p, s_ = fall(r, e, wt[n], g); y, gn = R[n]; de = .01; z = np.clip((y - T.law(gn, v[n][1])) / ((T.law(gn, v[n][1] + de) - T.law(gn, v[n][1] - de)) / (2 * de)), -1.5, 1.5); p2, s2 = fall(z, e, wt[n], g, 40); w_ = "" if n == "F" else f"   H4 {'GONE' if abs(p[2]) < max(.10, 2 * s_[2]) else 'THERE'}"; say(f"   {t:8s} slope of log a0, lines built: star mass {p[0]:+.3f}, hydrogen {p[1]:+.3f}, distance {p[2]:+.3f} +- {s_[2]:.3f}; by the rule {p2[0]:+.3f}, {p2[1]:+.3f}, {p2[2]:+.3f} +- {s2[2]:.3f}{w_}")
            J[f"{lab} {n}"] = dict(built=10 ** v[n][0], rule=10 ** v[n][1], fall=p.tolist(), n=len(e["W"]))
            say("      by distance, lines built (rule): " + "; ".join(f"{lo} to {hi} Mpc {10 ** (P.a0of(Y[n][k], wt[n][k]) + 10):.2f} ({10 ** (A.level(y[k], gn[k], wt[n][k]) + 10):.2f})" for lo, hi in ((30, 60), (60, 90), (90, 130), (130, 180), (180, 400)) for k in [(e["D"] >= lo) & (e["D"] < hi)] if k.sum() > 40))
        J[lab] = dict(H1=(h1, e1), H2=h2["A"], H2_fashi=h2["F"], H3=(h3, e3))
    json.dump(J, open(os.path.join(HERE, "stw1_a3_read.json"), "w"), indent=1, default=float); T.save("a3_read")
def lines():
    """PLG1's first two lines with lines on both sides: halos of light's lines are read as if they had been seen"""
    F, Al, _, slp, d = setup(); m = P.desi("all"); EF = np.array([9.6, 9.9, 10.2, 10.4, 10.6, 10.9, 11.2]); g = np.random.default_rng(17); say("STW1 A3, shown, no vote: PLG1's first two lines, line against line. Errors of PLG1's part A on the mended list; its catalogue distances (no change of scale) for halo and disc alike")
    for t, e, h in (("FASHI", F, 74.), ("ALFALFA", Al, 70.)):
        s = h / T.H0; l = 2 * math.log10(s); e = dict(e, ms=e["ms"] - l, mg=e["mg"] - l, Rd=e["Rd"] / s, D=e["D"] / s); e["mb"], e["x"] = L.xof(e["ms"], e["mg"]); md = np.polyval(m, e["ms"] - 10.4); cl = np.digitize(md, EF) - 1; w = e["wt"]; p = L.pick(d, e["mb"], e["x"], K=3); xc = np.array([A.middle(e["mb"][cl == i], w[cl == i]) for i in range(6)]); climb = lambda a: np.polyfit(xc - xc.mean(), a, 1)[0]
        for lab, way in WAYS:
            kw = {} if way else dict(e=0., shrink=False); Y = P.misses(e, slp, d, way); base = Y - L10(e["W"])[:, None]; f = lambda Y, i=None: (P.a0of(Y if i is None else Y[i], w if i is None else w[i]), np.array([P.a0of((Y if i is None else Y[i])[(cl if i is None else cl[i]) == q], (w if i is None else w[i])[(cl if i is None else cl[i]) == q]) for q in range(6)])); a, c = f(Y); ch = np.std([climb(f(Y, g.integers(0, len(w), len(w)))[1]) for _ in range(60)], ddof=1); say(f"\n{t}, {lab}: {len(w)} discs; measured a0 {10 ** (a + 10):.3f}, by class " + " ".join(f"{10 ** (x + 10):.2f}" for x in c) + f"; climb {climb(c):+.3f} +- {ch:.3f} (chance)")
            for q, E in (("three", (.151, .143)), ("frozen", (.197, .238))):
                o = [f(base + L.logw(e, ("light", P.PJ[q]["halo"]["A"], P.PJ[q]["halo"]["B"], m, sq), slp, d, p, **kw)[:, None]) for sq in (False, True)]; ah = np.mean([x[0] for x in o]); chh = np.mean([climb(x[1]) for x in o]); say(f"   {P.NAME[q]:40s} a0 {10 ** (ah + 10):.3f}, by class " + " ".join(f"{10 ** (x + 10):.2f}" for x in np.mean([x[1] for x in o], 0)) + f" | L1 {ah - a:+.3f} +- {E[0]:.3f}: {abs(ah - a) / E[0]:.1f} errors | climb {chh:+.3f}, L2 {chh - climb(c):+.3f} +- {E[1]:.3f}: {abs(chh - climb(c)) / E[1]:.1f} errors")
    T.save("a3_lines")
def rows():
    F, Al, Q, slp, d = setup(); say("STW1 A3, shown, no vote: a0 from lines built (1e-10, masses as listed) when the builder's choices change; the same change for all"); ap = L.donors("Apertif")
    for t, kw, don in (("as read", {}, d), ("hydrogen radius +0.05 dex", dict(rh=.05), d), ("hydrogen radius -0.05 dex", dict(rh=-.05), d), ("own motion 6 km/s", dict(sig=6.), d), ("own motion 12 km/s", dict(sig=12.), d), ("star discs +0.05 dex", dict(size=.05), d), ("star discs -0.05 dex", dict(size=-.05), d), ("no bulges", dict(bulge=False), d), ("gas layouts of Apertif", {}, ap), ("one side 1.3 times the other", dict(lop=.13), d), ("star masses +0.1 dex", dict(s=.1), d), ("star masses -0.1 dex", dict(s=-.1), d)):
        o = []
        for e in (Al, F, Q): p = L.pick(don, e["mb"], e["x"], K=3); o.append(P.a0of(np.stack([L10(e["W"]) - L.logw(e, 10 ** la * UNIT, slp, don, p, e=0., shrink=False, **kw) for la in P.LA], 1), e.get("wt", np.ones(len(e["W"])))))
        say(f"   {t:32s} ALFALFA {10 ** (o[0] + 10):.3f}, FASHI {10 ** (o[1] + 10):.3f}, discs with curves {10 ** (o[2] + 10):.3f}")
    T.save("a3_rows")
def apart():
    """the page says that no disc of ALFALFA's has a FASHI line in our table. That holds for LSP1's table, not for LWT1's, which is FASHI's side here (the second writer's find)"""
    F, Al, Q, slp, d = setup(); G = np.load(os.path.join(L.EX, "gsh1", "fashi.npz")); sg = dict(zip(G["n"], G["sga"])); fk = np.array([sg[n] for n in F["n"]]); allk = np.array([sg[n] for n in fashi()["n"]]); g = np.random.default_rng(19); inl, both = np.isin(Al["k"], allk), np.isin(Al["k"], fk); one = np.ones(len(Al["k"])); say(f"STW1 A3, shown, no vote: of ALFALFA's {len(one)} discs {inl.sum()} have a FASHI line in LWT1's table, {both.sum()} of them pass FASHI's cuts too"); at = {k: i for i, k in enumerate(fk)}; j = np.array([at[k] for k in Al["k"][both]])
    for lab, way in WAYS:
        Y, Z = P.misses(Al, slp, d, way), P.misses(F, slp, d, way); f0 = P.a0of(Z, F["wt"]); b = lambda M, w: np.std([P.a0of(M[q], w[q]) for q in (g.integers(0, len(w), len(w)) for _ in range(100))], ddof=1); u, eu = P.a0of(Y[~inl], one[~inl]), b(Y[~inl], one[~inl]); A_, B_ = Y[both], Z[j]; o = one[both]; a, c = P.a0of(A_, o), P.a0of(B_, o); e = np.std([P.a0of(A_[q], o) - P.a0of(B_[q], o) for q in (g.integers(0, len(o), len(o)) for _ in range(100))], ddof=1)
        say(f"{lab}: discs without a FASHI line {10 ** (u + 10):.3f} ({eu:.3f} dex), less all of FASHI's {u - f0:+.3f}; the same {both.sum()} galaxies read twice: by ALFALFA's numbers {10 ** (a + 10):.3f}, by FASHI's {10 ** (c + 10):.3f}: {a - c:+.3f} +- {e:.3f}")
    q = lambda x, y: float(np.median(x[both] - y[j])); say(f"these galaxies, ALFALFA less FASHI, middle: log width {q(L10(Al['W']), L10(F['W'])):+.4f}, distance {q(L10(Al['D']), L10(F['D'])):+.4f}, hydrogen mass {q(Al['mg'], F['mg']):+.4f}, star mass {q(Al['ms'], F['ms']):+.4f}, sine of tilt {q(L10(np.sin(np.radians(Al['inc']))), L10(np.sin(np.radians(F['inc'])))):+.4f}"); T.save("a3_apart")
def plg1(light=""):
    """A1's list 'all' once more, with ALFALFA's own signal to noise in the cut and its widths at rest. Written to another folder; no file of A1's is touched"""
    own, keep_, store = A.radio, T.save, A.STORE; D = pd.read_pickle(os.path.join(L.EX, "lsp1", "radio_all.pkl")); D = D[D.tel == "A"].drop_duplicates("k").set_index("k"); h = T.B.tsv("alfalfa_a100_haynes2018.tsv").drop_duplicates("AGC").set_index("AGC"); sn = pd.Series(h.SNR.reindex(D.id.astype(str).str.lstrip("A").str.lstrip("0")).values.astype(float), D.index); p1 = T.NUM["width_alfalfa"]["p1"]
    def radio(*a, **k): V = own(*a, **k); t = V["tel"] == "A"; V["snr"][t] = sn.reindex(V["k"][t]).values; V["lv"][t] = V["lv"][t] - p1 * L10(1 + V["z"][t]); V["W"][t] = V["W"][t] / (1 + V["z"][t]); return V
    A.STORE = os.path.join(store, "own_signal" + light); A.radio = radio; T.save = lambda *_: None; A.lists(); f = os.path.join(A.STORE, "list_all.pkl"); M = pd.read_pickle(f); M0 = pd.read_pickle(os.path.join(store, "list_all.pkl")); r = ((M.kind == "radio") & (M.tel == "A")).values; r0 = ((M0.kind == "radio") & (M0.tel == "A")).values; assert abs(M.lv[r].astype(float) - T.NUM["lean"] * M.x[r].astype(float) - math.log10(150.) - T.NUM["width_alfalfa"]["p0"] - p1 * L10(M.W[r].astype(float) / 2 / np.sin(np.radians(M.inc[r].astype(float))) / 150.)).max() < 1e-6
    M.loc[r, "lv"] = M.lv[r].astype(float) - p1 * L10(1 + M.cz[r].astype(float) / A.KM); M.to_pickle(f); T.OUT[:] = []; note = f"STW1 A3, shown, no vote: PLG1's part A on A1's mended list with ALFALFA's own signal to noise in the cut ({M.k[r].nunique()} of its discs, before {M0.k[r0].nunique()}) and its widths at rest"; T.save = lambda name, R=None: (T.OUT.insert(0, note), keep_(name.replace("a1_part_all", "a3_plg1"), R)); A.part("all", light); T.save, A.radio, A.STORE = keep_, own, store
if __name__ == "__main__": dict(mock=mock, read=read, lines=lines, rows=rows, apart=apart, plg1=plg1)[sys.argv[1]](*sys.argv[2:])
