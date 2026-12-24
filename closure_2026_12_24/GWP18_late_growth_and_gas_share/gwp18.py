"""GWP18: do gas-rich discs turn slower because they grew later? (FROZEN_CRITERIA.md)
python3 -W ignore -B gwp18.py known | expect                 known answers 1 to 4 on made-up speeds and stored numbers; what the test answers if the law alone, or halos tied to stars, were true
python3 -W ignore -B gwp18.py A|B|C canonical|alt VARIANT    one piece of the reading -> _external_data/gwp18/read_*.json        VARIANT 0 to 4
python3 -W ignore -B gwp18.py word                           -> gwp18_word.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; HERE = os.path.dirname(os.path.abspath(__file__)); D23 = os.path.join(HERE, "..", "..", "closure_2026_12_23"); D22 = os.path.join(HERE, "..", "..", "closure_2026_12_22"); sys.path.insert(0, os.path.join(D23, "GWP17_when_the_charge_runs_out")); sys.argv = ["gwp17.py", "none"]
import numpy as np, gwp17 as S17; from gwp17 import XS, GN, AK, FT, B16; HERE = os.path.dirname(os.path.abspath(__file__)); B18 = os.path.join(D23, "..", "_external_data", "gwp18")
AG, ETA, LAM, CEIL, MS = (.25, .5, .7, 1., 1.4, 2.8), (0., 1., 2., 3., 4.5, 7.), (0., .15, .3, .47, .67, 1., 1.5), .47, (1e10, 1e11); JW = json.load(open(os.path.join(D22, "GSH1_gas_share_of_equal_discs", "gsh1_width.json"))); MID = np.poly1d(JW["mid"])
VAR = [("", {}), ("middle growth 0.5", dict(am=.5)), ("middle growth 1", dict(am=1.)), ("runs of 1e10 Msun alone", dict(mm=(1e10,))), ("runs of 1e11 Msun alone", dict(mm=(1e11,)))]; LG = []; END = "GWP18; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
def files(ft, M, X, a):
    """the runs behind one node: where growth is not told apart (X 30 and 60) GWP16's two"""
    if X > 25: return ["%s/%s_%g_%g_%g.npz" % (B16, ft, M, X, b) for b in (.5, 1.)]
    return ["%s/%s_%g_%g_%g.npz" % (B16 if a in (.5, 1.) else B18, ft, M, X, a)]
_t = {}
def table(ft, mm=MS):
    """miss of the pull against the law, dex, [growth, X, ordinary pull over a0]"""
    if (ft, mm) not in _t:
        def one(p): z = np.load(p); y = z["g"] / 10 ** z["d"] / AK[ft]; x = y * y / (1 + y); return np.interp(np.log(GN), np.log(x[::-1]), z["d"][::-1])
        _t[ft, mm] = np.array([[np.mean([one(p) for M in mm for p in files(ft, M, X, a)], 0) for X in XS] for a in AG])
    return _t[ft, mm]
def node(v, N): L = np.log(N); w = np.clip(np.log(v), L[0], L[-1]); j = np.clip(np.searchsorted(L, w) - 1, 0, len(N) - 2); return j, (w - L[j]) / (L[j + 1] - L[j])
def share(Ms, Mg): return np.log10(Mg / Ms) - MID(np.clip(np.log10(Ms + Mg), 8.5, 11.5))
def miss(ft, x, X, a, mm=MS):
    t = table(ft, mm); u = np.clip((np.log(np.clip(x, GN[0], GN[-1])) - np.log(GN[0])) / np.log(GN[1] / GN[0]), 0, len(GN) - 1.001); i = u.astype(int); f = u - i; j, h = node(X, XS); k, q = node(a, AG); o = 0
    for kk, wk in ((k, 1 - q), (k + 1, q)):
        for jj, wj in ((j, 1 - h), (j + 1, h)): o = o + wk * wj * ((1 - f) * t[kk, jj, i] + f * t[kk, jj, i + 1])
    return o
def logv(T, ft, eta, lam, am=.7, mm=MS):
    v2 = T["st"] + T["gs"]; g = v2 / T["r"]; A = AK[ft]; l = g / 2 + np.sqrt(g * g / 4 + A * g); v = .5 * np.log10(T["r"] * l)
    if am == "17": return v + .5 * S17.miss(ft, g / A, S17.supply(T["Ms"], T["Mg"], eta, ft))
    return v + .5 * miss(ft, g / A, S17.supply(T["Ms"], T["Mg"], eta, ft), am * 10 ** (lam * share(T["Ms"], T["Mg"])), mm)
def discs():
    sys.path.insert(0, os.path.join(D22, "GSH1_gas_share_of_equal_discs")); import gsh1 as G
    if not hasattr(G, "old18"):
        G.old18 = G.D.fore; G.D.fore = lambda T, m, a0, **k: logv(T, *m[1:4], **m[4]) if isinstance(m, tuple) else G.old18(T, m, a0, **k)
    return G
def rings():
    sys.path.insert(0, os.path.join(D23, "SWI2_star_discs_from_images")); import swi2 as W; return W
def edge(S, H, f, V=None):
    """SWI2's own reading, as in gwp17.py: each galaxy weighs its stars inside with model f true, then f forecasts the last ring. V: made-up speeds"""
    n = [len(g["r"]) for g in H]; c = lambda k: np.concatenate([g[k] for g in H]); e = lambda k: np.repeat([float(g[k]) for g in H], n); r, eV, st, gs, i, Ms, Mg = c("r"), c("eV"), c("st"), c("gs"), c("i"), e("Ms"), e("Mg"); V0 = c("V"); V = V0 if V is None else V; j, last, s2, C, Y = np.repeat(np.arange(len(H)), n), np.cumsum(n) - 1, (eV / V0 / math.log(10)) ** 2 + .03 ** 2, [], []
    for u in S.U: q = 10 ** u; b = st * q + gs; k = b > 1; y = np.log10(V) - f(dict(r=r, Ms=Ms * q, Mg=Mg, st=np.where(k, st * q, 1.), gs=np.where(k, gs, 0.))); C.append(np.bincount(j, np.where(i, y * y / s2, 0))); Y.append(y[last])
    C, Y = np.array(C), np.array(Y); w = np.exp(-.5 * (C - C.min(0))); return (w / w.sum(0) * Y).sum(0)
class Edges:
    def __init__(s, ft):
        W = rings(); s.S, s.SM = W.S, W.SM; L = W.light(); s.H = {w: W.dress(w, L) for w in s.SM}; s.E = {w: W.ld("swi2_t0.json")[ft][w] for w in s.SM}; e1 = {w: math.hypot(s.E[w]["chance"][0], math.sqrt(sum(v[0] ** 2 for v in s.E[w]["shift"].values()))) for w in s.SM}; w_ = np.array([e1[w] ** -2 for w in s.SM]); s.w = w_ / w_.sum(); s.eb = W.join(s.E)["eb"]; s.pk = {w: s.S.pack(s.H[w]) for w in s.SM}
    def slope(s, f, V=None): y = {w: edge(s.S, s.H[w], f, None if V is None else V[w]) for w in s.SM}; return float(s.w @ [s.S.slope(y[w], s.pk[w])[0] - (s.E[w]["false"][0] if V is None else 0) for w in s.SM]), float(np.median(np.concatenate([y[w] for w in s.SM])))
    def make(s, f): return {w: 10 ** f({**{k: np.concatenate([g[k] for g in s.H[w]]) for k in ("r", "st", "gs")}, **{k: np.repeat([float(g[k]) for g in s.H[w]], [len(g["r"]) for g in s.H[w]]) for k in ("Ms", "Mg")}}) for w in s.SM}
rng = lambda: np.random.default_rng(3102); rd = lambda *a: os.path.join(B18, "read_%s.json" % "_".join(map(str, a)))
def fill(z, axis_e, axis_l): from scipy.interpolate import RegularGridInterpolator as RG; e, l = np.linspace(ETA[0], ETA[-1], 141), np.linspace(LAM[0], LAM[-1], 151); return RG((ETA, LAM), np.array(z))(np.stack(np.meshgrid(e, l, indexing="ij"), -1)), e, l
if __name__ == "__main__" and ARG[0] in "ABC":
    ft, iv = ARG[1], int(ARG[2]); kw = VAR[iv][1]; R = {}; assert len([f for f in os.listdir(B18) if f.endswith(".npz")]) >= 64
    if ARG[0] == "A":
        G = discs(); t = G.sample(); cut = {"all": t, **({"low": G.sample(mmax=10.25), "high": G.sample(mmin=10.25)} if iv == 0 else {})}
        for e in ETA:
            for l in LAM: R["%g %g" % (e, l)] = {c: (lambda j: dict(beta=j["beta"], err=j["err"], z=j["z"], level=float(np.mean(j["thirds"]))))(G.judge(dict(T), ("g", ft, e, l, kw), G.P.A0[ft], rng(), redraw=100)) for c, T in cut.items()}
    if ARG[0] == "B":
        B = Edges(ft)
        for e in ETA:
            for l in LAM: b, lv = B.slope(lambda T: logv(T, ft, e, l, **kw)); R["%g %g" % (e, l)] = dict(beta=b, err=B.eb, z=b / B.eb, level=lv)
    if ARG[0] == "C": exec(open(os.path.join(HERE, "gwp18_light.py")).read())
    json.dump(R, open(rd(*ARG), "w")); print("read", *ARG, len(R))
if __name__ == "__main__" and ARG[0] == "known":
    ok = []; t_ = lambda c, s: (ok.append(bool(c)), P(("PASS " if c else "FAIL ") + s)); G = discs(); t = G.sample(); s17 = {x: json.load(open(os.path.join(D23, "GWP17_when_the_charge_runs_out", "gwp17_%s.json" % x))) for x in "AB"}
    for ft in FT:
        a, b = table(ft, (1e10,)), table(ft, (1e11,)); i = GN >= .01; q = np.abs(a - b)[..., i].mean((1, 2)); t_(q.max() < .04, "(3) %s: runs of 1e10 and 1e11 Msun differ on the mean by %s dex at growth %s" % (ft, " ".join("%.3f" % x for x in q), " ".join("%g" % x for x in AG)))
        B = Edges(ft); P("  [%s] miss of the pull, dex, at ordinary pull 0.03, 0.06, 0.1 a0; growth 0.25 0.5 0.7 1 1.4 2.8:" % ft)
        for j, X in enumerate(XS[:4]): P("      X %4g: %s" % (X, " | ".join(" ".join("%+.3f" % np.interp(np.log(p), np.log(GN), table(ft)[k, j]) for k in range(len(AG))) for p in (.03, .06, .1))))
        for e in (0., 2.):
            z = G.judge(dict(t), ("g", ft, e, 0., dict(am="17")), G.P.A0[ft], rng(), redraw=20)["beta"]; r = s17["A"][ft][""][str(e)]["beta"]; t_(abs(z - r) < .002, "(1) %s, A, eta %g: %+.4f, GWP17 %+.4f" % (ft, e, z, r)); z = B.slope(lambda T: logv(T, ft, e, 0., am="17"))[0]; r = s17["B"][ft][""][str(e)]["b"]; t_(abs(z - r) < .002, "(1) %s, B, eta %g: %+.4f, GWP17 %+.4f" % (ft, e, z, r))
        o, rg, m = [], np.random.default_rng(7), ("g", ft, 3., .47, {})
        for _ in range(3): f = G.fore(dict(t, eg=t["eg"] * 0), m, G.P.A0[ft], e=1e-6); v = f + rg.normal(size=len(f)) * .06; u = dict(t, ms=t["ms"] + .12 * rg.normal(size=len(f)), mg=t["mg"] + .06 * rg.normal(size=len(f)), eg=np.full(len(f), .06)); u.pop("sl", None); u["mb"] = G.L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - G.mid(np.clip(u["mb"], 8.5, 11.5)); o.append([G.beta(v - G.fore(u, z, G.P.A0[ft]), u["x"], u["mb"]) for z in (m, ("g", ft, 3., 0., {}))])
        o = np.mean(o, 0); t_(abs(o[0]) < .01 and o[1] < o[0], "(2) %s: made-up speeds of eta 3, lam 0.47: read with it %+.4f, with lam 0 %+.4f" % (ft, *o))
        for e in (2., 3.):
            a = [G.beta(t["v"] * 0 - G.fore(dict(t), ("g", ft, e, l, {}), G.P.A0[ft]), t["x"], t["mb"]) for l in (-.47, 0.)]; b = [B.slope(lambda T: logv(T, ft, e, l), B.make(lambda T: logv(T, ft, e, 0., am="17")))[0] for l in (-.47, 0.)]; t_(a[0] < a[1] and b[0] < b[1], "(4) SABOTAGE %s, eta %g: gas-rich grew earlier: slope lower than at lam 0 by %.4f in A, %.4f in B" % (ft, e, a[1] - a[0], b[1] - b[0]))
    P("KNOWN ANSWERS: " + ("ALL PASS" if all(ok) else "%d FAIL" % (len(ok) - sum(ok))) + " (C's part of 1 is in gwp18_light.out)"); P(END); open(os.path.join(HERE, "gwp18_known.out"), "w").write("\n".join(LG) + "\n")
if __name__ == "__main__" and ARG[0] == "expect":
    G = discs(); t = G.sample(); P("Made-up speeds without noise. A: slope over GSH1's error for the law; B: over SWI2's joined error, truth read with its own stars. No real speed is used.")
    for ft in FT:
        B = Edges(ft); eA = json.load(open(os.path.join(D22, "GSH1_gas_share_of_equal_discs", "gsh1.json")))[ft]["models"]["law"]["err"]; T0 = {"the law alone": "law", "halos tied to star mass (lensing)": "lensing"}
        for n, m in T0.items():
            a0 = G.P.A0[ft]; v = G.fore(dict(t), m, a0); V = B.make(lambda T: G.old18(dict(T), m, a0)); P("  [%s] truth: %s" % (ft, n))
            for e in ETA: P("      eta %3g, lam %s: A %s | B %s" % (e, " ".join("%g" % l for l in LAM), " ".join("%+.1f" % (G.beta(v - G.fore(dict(t), ("g", ft, e, l, {}), a0), t["x"], t["mb"]) / eA) for l in LAM), " ".join("%+.1f" % (B.slope(lambda T: logv(T, ft, e, l), V)[0] / B.eb) for l in LAM)))
    P(END); open(os.path.join(HERE, "gwp18_expect.out"), "w").write("\n".join(LG) + "\n")
if __name__ == "__main__" and ARG[0] == "word":
    assert "ALL PASS" in open(os.path.join(HERE, "gwp18_known.out")).read() and "ALL PASS" in open(os.path.join(HERE, "gwp18_light.out")).read(), "NOT EVALUABLE"; OUT = {}
    for ft in FT:
        def grids(iv): A, B, C = (json.load(open(rd(x, ft, iv))) for x in "ABC"); g = lambda f: [[f("%g %g" % (e, l)) for l in LAM] for e in ETA]; return dict(A=g(lambda k: A[k]["all"]["z"]), B=g(lambda k: B[k]["z"]), S=g(lambda k: C[k]["zs"]), H=g(lambda k: C[k]["zh"])), A, B
        def word(iv, ceil=CEIL):
            Z, A, B = grids(iv); F = {k: fill(z, 0, 0)[0] for k, z in Z.items()}; _, e, l = fill(Z["A"], 0, 0); ok = np.all([np.abs(z) < 2 for z in F.values()], 0); low = ok & (l <= ceil + 1e-9)[None]; q = np.sum([z * z for z in F.values()], 0); add = ""; at = None
            if ok.any(): r = np.where(low if low.any() else ok, q, np.inf); i = np.unravel_index(r.argmin(), r.shape); at = (float(e[i[0]]), float(l[i[1]]), {k: float(z[i]) for k, z in F.items()})
            if low.any() and iv == 0:
                D = {c: fill([[A["%g %g" % (x, y)][c]["z"] for y in LAM] for x in ETA], 0, 0)[0][i] for c in ("low", "high")}; at += (D,); add = ", IN THE WRONG PLACE" * (max(map(abs, D.values())) >= 2.5)
            two = np.abs(F["A"]) < 2; two &= np.abs(F["B"]) < 2; lt = (np.abs(F["S"]) < 2) & (np.abs(F["H"]) < 2); least = lambda m: float(l[m.any(0)].min()) if m.any() else None; best = np.sqrt(np.max([z * z for z in F.values()], 0)); lo = best[:, l <= ceil + 1e-9]
            return ("LATE GROWTH CARRIES IT" + add if low.any() else "ONLY WITH MORE SPREAD THAN HALOS HAVE" if ok.any() else "NOT ENOUGH"), at, dict(discs=least(two), light_eta=(float(e[lt.any(1)].min()), float(e[lt.any(1)].max())) if lt.any() else None, all=least(ok), nearest=float(lo.min()), nearest_free=float(best.min())), Z, A, B
        w = word(0); Z, A, B = w[3:]; P("\n%s" % ft); [P("  %s, errors from zero; lam %s" % (n, " ".join("%5g" % x for x in LAM)) + "".join("\n      eta %3g                      %s" % (e, " ".join("%+5.1f" % x for x in Z[k][i])) for i, e in enumerate(ETA))) for k, n in (("A", "A, discs by line width"), ("B", "B, last rings"), ("S", "C, light, shape"), ("H", "C, light, height"))]
        for e in ETA: x, y = "%g 0" % e, "%g 0.47" % e; P("  eta %3g: slope, dex per factor ten, lam 0 and at the ceiling 0.47: A %+.3f, %+.3f +- %.3f; B %+.3f, %+.3f +- %.3f; middle level at the ceiling A %+.3f, B %+.3f; D at the ceiling, below and above 10^10.25: %+.1f, %+.1f errors" % (e, A[x]["all"]["beta"], A[y]["all"]["beta"], A[y]["all"]["err"], B[x]["beta"], B[y]["beta"], B[y]["err"], A[y]["all"]["level"], B[y]["level"], A[y]["low"]["z"], A[y]["high"]["z"]))
        ch = []; say = lambda w: "%s; least lam for the discs %s, for all %s; eta the light allows %s; nearest point up to the ceiling misses by %.1f errors, with any lam %.1f%s" % (w[0], w[2]["discs"], w[2]["all"], w[2]["light_eta"], w[2]["nearest"], w[2]["nearest_free"], "; at eta %.2f lam %.2f %s%s" % (w[1][0], w[1][1], " ".join("%s %+.1f" % x for x in w[1][2].items()), "; D " + " ".join("%s %+.1f" % (k, float(v)) for k, v in w[1][3].items()) if len(w[1]) > 3 else "") if w[1] else ""); P("  as frozen: " + say(w)); b0 = w[0].split(",")[0]
        for iv in range(1, len(VAR)): x = word(iv); ch += [VAR[iv][0]] * (x[0] != b0); P("    %-26s %s" % (VAR[iv][0], say(x)))
        x = word(0, .67); ch += ["ceiling 0.67"] * (x[0].split(",")[0] != b0); P("    %-26s %s" % ("ceiling 0.67", say(x))); OUT[ft] = dict(word=w[0], fragile=ch, at=w[1], **w[2]); P("  THE WORD [%s]: %s%s, one program" % (ft, w[0], ", FRAGILE (%s)" % "; ".join(ch) if ch else ", no row changes it"))
    P("\n" + END); open(os.path.join(HERE, "gwp18_word.out"), "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(os.path.join(HERE, "gwp18_word.json"), "w"), indent=1, default=float)
