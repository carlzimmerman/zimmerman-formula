"""GWP17: gas-rich discs and a supply of cold charge that runs out (FROZEN_CRITERIA.md). python3 -W ignore -B gwp17.py A | B | C | word
A: GSH1's 8,523 discs; B: SWI2's 282 discs; C: WLS1's lone galaxies; each -> gwp17_<X>.out / .json, known answers and sabotages among them; word: the word -> gwp17_word.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; mode = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); D23 = os.path.join(HERE, ".."); B16 = os.path.join(D23, "..", "_external_data", "gwp16"); import numpy as np
XS, AS, MS, ETA, FT = (5.41, 8., 12.5, 20., 30., 60.), (.5, 1.), (1e10, 1e11), (0., 1., 1.5, 2., 2.7, 3.5, 5., 7., 10.), ("canonical", "alt"); AK = dict(canonical=2888.307771, alt=3490.54384); LG = []; GN = np.geomspace(.006, .3, 60)
VAR = {"": {}, "growth 0.5 alone": dict(aa=(.5,)), "growth 1 alone": dict(aa=(1.,)), "runs of 1e10 Msun alone": dict(mm=(1e10,)), "runs of 1e11 Msun alone": dict(mm=(1e11,)), "rings of A at 0.7": dict(ring=.7), "rings of A at 1.4": dict(ring=1.4), "loss goes as one over the speed": dict(slow=1)}
def P(s=""): print(s, flush=True); LG.append(s)
_t = {}
def table(ft, mm=MS, aa=AS):
    """miss of the pull against the law, dex, [X, ordinary pull over a0]"""
    if (ft, mm, aa) not in _t:
        o = []
        for X in XS:
            q = []
            for M in mm:
                for a in aa: z = np.load("%s/%s_%g_%g_%g.npz" % (B16, ft, M, X, a)); y = z["g"] / 10 ** z["d"] / AK[ft]; x = y * y / (1 + y); q.append(np.interp(np.log(GN), np.log(x[::-1]), z["d"][::-1]))
            o.append(np.mean(q, 0))
        _t[ft, mm, aa] = np.array(o)
    return _t[ft, mm, aa]
def miss(ft, x, X, mm=MS, aa=AS):
    t = table(ft, mm, aa); u = np.clip((np.log(np.clip(x, GN[0], GN[-1])) - np.log(GN[0])) / np.log(GN[1] / GN[0]), 0, len(GN) - 1.001); i = u.astype(int); f = u - i; L = np.log(XS); w = np.clip(np.log(X), L[0], L[-1]); j = np.clip(np.searchsorted(L, w) - 1, 0, len(XS) - 2); h = (w - L[j]) / (L[j + 1] - L[j]); g = lambda k: (1 - f) * t[k, i] + f * t[k, i + 1]; return (1 - h) * g(j) + h * g(j + 1)
def supply(Ms, Mg, eta, ft, slow=0, turned=0): s = (Mg if turned else Ms) / (Ms + Mg); return 5.41 * (1 + eta * s * (150 / (4.30091e-6 * (Ms + Mg) * AK[ft]) ** .25 if slow else 1))
def logv(T, ft, eta, mm=MS, aa=AS, slow=0, turned=0, none=0):
    """log speed at the ring: V^2 of the ordinary matter st + gs at r (kpc), masses Ms and Mg"""
    v2 = T["st"] + T["gs"]; g = v2 / T["r"]; a = AK[ft]; l = g / 2 + np.sqrt(g * g / 4 + a * g); return .5 * np.log10(T["r"] * l) + (0 if none else .5 * miss(ft, g / a, supply(T["Ms"], T["Mg"], eta, ft, slow, turned), mm, aa))
ok = []; t_ = lambda c, s: (ok.append(bool(c)), P(("PASS " if c else "FAIL ") + s)); kw = lambda v: {k: q for k, q in VAR[v].items() if k != "ring"}
def window(E, z, lim=2):
    x = np.linspace(E[0], E[-1], 4001); i = np.all([np.abs(np.interp(x, E, q)) < lim for q in z], 0); return (float(x[i].min()), float(x[i].max())) if i.any() else None
def save(R):
    P("KNOWN ANSWERS: " + ("ALL PASS" if all(ok) else "%d FAIL" % (len(ok) - sum(ok)))); P("GWP17; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); R["known"] = all(ok); json.dump(R, open(os.path.join(HERE, "gwp17_%s.json" % mode), "w"), indent=1); open(os.path.join(HERE, "gwp17_%s.out" % mode), "w").write("\n".join(LG) + "\n")
if mode == "A":
    sys.path.insert(0, os.path.join(D23, "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import gsh1 as G; old = G.D.fore; now = {}
    def fore(T, model, a0, **k): return logv(T, *model[1:3], **model[3]) if isinstance(model, tuple) else old(T, model, a0, **k)
    G.D.fore = fore; R = {}; st = json.load(open(os.path.join(G.HERE, "gsh1.json"))); ref = G.sample(); rng = lambda: np.random.default_rng(3102)
    a, b = table("canonical", (1e10,)), table("canonical", (1e11,)); i = GN >= .01; q = np.abs(a - b)[:, i]; t_(q.mean() < .04, "(3) similarity: runs of 1e10 and 1e11 Msun differ by %.3f dex on the mean, %.3f at most" % (q.mean(), q.max()))
    for ft in FT:
        t = dict(ref); b0 = st[ft]["models"]["law"]; j = G.judge(t, ("f", ft, 0., dict(none=1)), G.P.A0[ft], rng()); t_(abs(j["beta"] - b0["beta"]) < .001 and abs(j["err"] - b0["err"]) < .002, "(1) %s, no miss: beta %+.4f +- %.4f, GSH1 stored for the law %+.4f +- %.4f" % (ft, j["beta"], j["err"], b0["beta"], b0["err"]))
        o = []; rg = np.random.default_rng(7); m = ("f", ft, 2.7, {})
        for _ in range(3): f = G.fore(dict(t, eg=t["eg"] * 0), m, G.P.A0[ft], e=1e-6); v = f + rg.normal(size=len(f)) * .06; u = dict(t, ms=t["ms"] + .12 * rg.normal(size=len(f)), mg=t["mg"] + .06 * rg.normal(size=len(f)), eg=np.full(len(f), .06)); u.pop("sl", None); u["mb"] = G.L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - G.mid(np.clip(u["mb"], 8.5, 11.5)); o.append([G.beta(v - G.fore(u, z, G.P.A0[ft]), u["x"], u["mb"]) for z in (m, "law")])
        o = np.mean(o, 0); t_(abs(o[0]) < .01 and o[1] < 0, "(2) %s, made-up speeds with eta 2.7: read with this model %+.3f, with the law alone %+.3f" % (ft, *o)); R[ft] = {}
        for v in VAR:
            t = dict(ref); t["r"] = t["r"] * VAR[v].get("ring", 1.); R[ft][v] = {}
            for e in ETA if v else ETA + ("turned",): m = ("f", ft, e, kw(v)) if e != "turned" else None; J = [G.judge(t, ("f", ft, x, dict(turned=1)), G.P.A0[ft], rng()) for x in ETA] if e == "turned" else G.judge(t, m, G.P.A0[ft], rng()); R[ft][v][str(e)] = [x["z"] for x in J] if e == "turned" else dict(z=J["z"], beta=J["beta"], err=J["err"], chance=J["chance"], thirds=J["thirds"], by_mass=J["by_mass"])
            z = [R[ft][v][str(e)]["z"] for e in ETA]; P("  [%s] %-32s beta over its error at eta %s: %s; window %s" % (ft, v or "as frozen", " ".join("%g" % e for e in ETA), " ".join("%+.1f" % x for x in z), window(ETA, [z])))
            if not v:
                for e in ETA: x = R[ft][v][str(e)]; P("      eta %4g: beta %+.3f +- %.3f; middle miss in gas-poor, middle, gas-rich third %s; beta by mass %s" % (e, x["beta"], x["err"], " ".join("%+.3f" % y for y in x["thirds"]), " ".join("%s: %+.3f" % y for y in x["by_mass"].items())))
        z = R[ft][""]["turned"]; t_(min(map(abs, z)) > 2, "(4) SABOTAGE, %s, gas drives matter out: beta over its error %s: passes at no eta" % (ft, " ".join("%+.1f" % x for x in z)))
    save(R)
if mode == "B":
    sys.path.insert(0, os.path.join(D23, "SWI2_star_discs_from_images")); import swi2 as W; S, SM = W.S, W.SM; L = W.light(); H = {w: W.dress(w, L) for w in SM}; R = {}; BM = ((9, 9.75), (9.75, 10.4), (10.4, 12))
    def edge(H, f):
        """SWI2's own reading: each galaxy weighs its stars inside with model f true, then f forecasts the last ring"""
        n = [len(g["r"]) for g in H]; c = lambda k: np.concatenate([g[k] for g in H]); e = lambda k: np.repeat([float(g[k]) for g in H], n); r, V, eV, st, gs, i, Ms, Mg = c("r"), c("V"), c("eV"), c("st"), c("gs"), c("i"), e("Ms"), e("Mg"); j, last, s2, C, Y = np.repeat(np.arange(len(H)), n), np.cumsum(n) - 1, (eV / V / math.log(10)) ** 2 + .03 ** 2, [], []
        for u in S.U: q = 10 ** u; b = st * q + gs; k = b > 1; y = np.log10(V) - f(dict(r=r, Ms=Ms * q, Mg=Mg, st=np.where(k, st * q, 1.), gs=np.where(k, gs, 0.))); C.append(np.bincount(j, np.where(i, y * y / s2, 0))); Y.append(y[last])
        C, Y = np.array(C), np.array(Y); w = np.exp(-.5 * (C - C.min(0))); return (w / w.sum(0) * Y).sum(0)
    for ft in FT:
        ERR = {w: W.ld("swi2_t0.json")[ft][w] for w in SM}; E1 = {w: math.hypot(ERR[w]["chance"][0], math.sqrt(sum(v[0] ** 2 for v in ERR[w]["shift"].values()))) for w in SM}; WT = np.array([E1[w] ** -2 for w in SM]); WT = WT / WT.sum(); jn = W.join(ERR); pk = {w: S.pack(H[w]) for w in SM}
        def run(f): y = {w: edge(H[w], f) for w in SM}; b = [S.slope(y[w], pk[w])[0] - ERR[w]["false"][0] for w in SM]; return float(WT @ b), [[float(np.median(y[w][(pk[w]["mb"] >= a) & (pk[w]["mb"] < z)])) for a, z in BM] for w in SM]
        b0 = run(lambda T: logv(T, ft, 0., none=1))[0]; bl = WT @ [ERR[w]["b"][0] for w in SM]; t_(abs(b0 - bl) < .001 or abs(b0 - jn["b"]) < .001 if "b" in jn else abs(b0 - bl) < .001, "(1) %s, no miss: slope %+.4f, SWI2 stored for the law %+.4f, joined error %.4f" % (ft, b0, bl, jn["eb"])); R[ft] = {}
        for v in VAR:
            if "ring" in VAR[v]: continue
            R[ft][v] = {str(e): (lambda x: dict(b=x[0], z=x[0] / jn["eb"], level=x[1]))(run(lambda T: logv(T, ft, e, **kw(v)))) for e in ETA}; z = [R[ft][v][str(e)]["z"] for e in ETA]; P("  [%s] %-32s slope over its error at eta %s: %s; window %s" % (ft, v or "as frozen", " ".join("%g" % e for e in ETA), " ".join("%+.1f" % x for x in z), window(ETA, [z])))
            if not v:
                for e in ETA: x = R[ft][v][str(e)]; P("      eta %4g: slope %+.3f +- %.3f; middle edge miss at log ordinary mass 9 to 9.75, to 10.4, to 12: fresh %s, SPARC %s" % (e, x["b"], jn["eb"], *[" ".join("%+.3f" % y for y in q) for q in x["level"]]))
        z = [run(lambda T: logv(T, ft, e, turned=1))[0] / jn["eb"] for e in ETA]; t_(min(map(abs, z)) > 2, "(4) SABOTAGE, %s, gas drives matter out: slope over its error %s: passes at no eta" % (ft, " ".join("%+.1f" % x for x in z)))
    save(R)
if mode == "C":
    sys.path.insert(0, os.path.join(D23, "GWP16_light_of_lone_galaxies")); import gwp16_lib as Q; from gwp16_lib import heights, bfit, jack, lawmass, ring, NEAR, OUT, ALL, SYS; F = Q.Field(); m = F.tm(); R = {}; s = F.s; Ms = 10 ** s.lms.values; rad = (s.kind == "radio").values; Mg = np.where(rad, 1.33 * 10 ** s.lmhi.fillna(9).values, 10 ** s.lmg.fillna(9).values)
    for ft in FT:
        M = 10 ** lawmass(s, ft); tab = Q.runs(ft); base = Q.WG.names(ft); mine = {}; T3 = {(aa, only): np.array([Q.lens(tab, M, X, aa, only) for X in XS]) for aa in (AS, (.5,), (1.,)) for only in ((None, 0, 1) if aa == AS else (None,))}
        for v in VAR:
            if "ring" in VAR[v]: continue
            k = kw(v); t = T3[k.get("aa", AS), {(1e10,): 0, (1e11,): 1}.get(k.get("mm"))]
            for e in ETA: X = supply(Ms, Mg, e, ft, k.get("slow", 0)); L = np.log(XS); w = np.clip(np.log(X), L[0], L[-1]); j = np.clip(np.searchsorted(L, w) - 1, 0, len(XS) - 2); h = ((w - L[j]) / (L[j + 1] - L[j]))[:, None]; n = np.arange(len(M)); F.T["g17 %s %g" % (v, e)] = F.spread((1 - h) * t[j, n] + h * t[j + 1, n]); mine[v, e] = len(base) + len(mine)
        F.T["share"] = F.spread(np.repeat((Ms / (Ms + Mg))[:, None], Q.NR, 1)); B = F.sums(base + ["g17 %s %g" % k for k in mine] + ["share"]); g = lambda q: jack(lambda x: heights(x, m, q, bfit(x, q), 0, ALL, (NEAR, OUT)), B); a, _, c = g((0,)); n, en, _ = g((0, 1)); R[ft] = {}
        hh = lambda q, k, r: (lambda t: (m[None] * t[..., 7 + k])[..., slice(*r)].sum() / (m[None] * t[..., 7])[..., slice(*r)].sum())(B.sum(0)[list(q)]); W0_ = B.sum(0)[[0, 1]]; P("  [%s] middle star share of the lenses %.2f" % (ft, (m[None] * W0_[..., -1])[..., slice(*NEAR)].sum() / (m[None] * W0_[..., 0])[..., slice(*NEAR)].sum()))
        for v in VAR:
            if "ring" in VAR[v]: continue
            R[ft][v] = {}
            for e in ETA: k = mine[v, e]; N = hh((0, 1), k, NEAR); q = hh((0,), k, OUT) / hh((0,), k, NEAR); R[ft][v][str(e)] = dict(shape=q, height=N, zs=(a[1] - q * a[0]) / np.hypot(np.sqrt(c[1, 1] - 2 * q * c[0, 1] + q * q * c[0, 0]), SYS), zh=(n[0] - N) / np.hypot(en[0], .12))
            z = [[R[ft][v][str(e)][k] for e in ETA] for k in ("zs", "zh")]; P("  [%s] %-32s eta %s: shape %s; height %s; window %s" % (ft, v or "as frozen", " ".join("%g" % e for e in ETA), " ".join("%+.1f" % x for x in z[0]), " ".join("%+.1f" % x for x in z[1]), window(ETA, z)))
    ok.append("ALL PASS" in open(os.path.join(D23, "GWP16_light_of_lone_galaxies", "gwp16_known.out")).read()); save(R)
if mode == "word":
    A, B, C = (json.load(open(os.path.join(HERE, "gwp17_%s.json" % x))) for x in "ABC"); assert A["known"] and B["known"] and C["known"], "NOT EVALUABLE"
    for ft in FT:
        def word(v):
            b = v if v in B[ft] else ""; za, zb = [A[ft][v][str(e)]["z"] for e in ETA], [B[ft][b][str(e)]["z"] for e in ETA]; c = [[C[ft][b][str(e)][k] for e in ETA] for k in ("zs", "zh")]; pa, pb = np.abs(za) < 2, np.abs(zb) < 2; pc = np.all(np.abs(c) < 2, 0); two = pa & pb
            if (two & pc).any(): w = "ONE NUMBER CARRIES ALL THREE"
            elif two.any(): w = "THE DISCS ONLY" + (", THE LIGHT IS AGAINST IT" if (np.abs(c).max(0)[two] >= 3).all() else "")
            else: w = "NOT ENOUGH"
            return w, [e for e, x in zip(ETA, two & pc) if x], window(ETA, [za]), window(ETA, [zb]), window(ETA, c), window(ETA, [za, zb] + c)
        f = lambda w: "none" if w is None else "%.1f to %.1f" % w; w = word(""); P("[%s] %s; eta that pass all three: %s" % (ft, w[0], w[1])); P("   windows of eta at 2 errors: A %s, B %s, C %s, all three %s" % tuple(f(x) for x in w[2:])); ch = []
        for v in list(VAR)[1:]: x = word(v); ch += [v] * (x[0] != w[0]); P("     %-32s %s; A %s, B %s, C %s, all three %s" % (v, x[0] if x[0] != w[0] else "=", *[f(y) for y in x[2:]]))
        P("   THE WORD [%s]: %s%s" % (ft, w[0], " [FRAGILE: %s]" % "; ".join(ch) if ch else ", no row changes it"))
    P("GWP17; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "gwp17_word.out"), "w").write("\n".join(LG) + "\n")
