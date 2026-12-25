"""EXS1 second program: attacks on its own reading, after the word. No votes. Uses exs1b.py unchanged.
python3 -W ignore -B attack_b.py canonical|alt [made-up cause, to try the program before the reading]
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json
import numpy as np, exs1b as X
from scipy.interpolate import PchipInterpolator
from scipy.stats import chi2
P = print; ft = sys.argv[1]; L = X.load(); a = X.A0[ft]; C = X.getcal(ft); S = X.skies(ft); sg = np.load(X.F_("pre", ft))["sg"]; J = np.arange(L.n)
if len(sys.argv) > 2: lv = X.truth(L, sys.argv[2], ft) + np.random.default_rng(1).normal(0, .035, L.n)[L.D] + np.random.default_rng(2).normal(0, .03, len(L.r))
else: X.sealed(); lv = X.measured(L)
R = X.weigh(L, lv, a); n = X.ten(L, R, sg, J); extra, up = X.widen(C, 0, X.scatter(L, [x[:, :1] for x in R], sg, J, np.random.default_rng([98, X.FT.index(ft)]))); K, ln, _ = X.lines(C, S, 0, extra); hi, lo = ln["hi"], ln["lo"]; o = X.judge(n, K); say = lambda o, hi, lo: f"C {o['C']:.1f} at {X.pname(o['at'])}, G {o['G']:.1f}, none {o['none']:.1f}: {X.word(o, hi, lo)} (over {hi:.1f}, under {lo:.1f})"
P(f"==== {ft} ====\nas read: {say(o, hi, lo)}")
q = [X.judge(X.ten(L, R, sg, np.delete(J, i)), K) for i in J]; w = [X.word(x, hi, lo) for x in q]; c = np.array([x["C"] for x in q]); g = np.array([x["C"] - x["G"] for x in q])
P("1. one disc left out:", {k: w.count(k) for k in set(w)}, f"; C {c.min():.1f} ({L.name[c.argmin()]}) to {c.max():.1f} ({L.name[c.argmax()]}); C - G {g.min():.1f} ({L.name[g.argmin()]}) to {g.max():.1f}; other words from:", [str(L.name[i]) for i in J if w[i] != X.word(o, hi, lo)][:12])
P("2 and 3. numbers left out one at a time (lines worked out again)")
for name, use in [(f"without {X.NAMES[k]}", np.delete(X.ALL10, k)) for k in range(10)] + [("without all three levels", np.array([1, 2, 3, 5, 6, 8, 9])), ("edge only", np.arange(4)), ("without the star factor", np.arange(7))]: k_, l_, _ = X.lines(C, S, 0, extra, use); P(f"   {name:<26}", say(X.judge(n, k_), l_["hi"], l_["lo"]))
for p in sorted({o["at"]} | {1 + X.NB * i + int(np.argmin(o["curve"][1 + X.NB * i:1 + X.NB * (i + 1)])) for i in range(4)}): P(f"   best of its place, {X.pname(p):<9} C {o['curve'][p]:6.1f}; left, in errors: " + "  ".join(f"{m} {o['d'][k, p] / K['sd'][k, p]:+.1f}" for k, m in enumerate(X.NAMES)))
P("4. law's strength free (zeros and errors as at the listed strength); light on stars weighed again at that strength")
O = json.load(open(X.F_("lens", "both").replace(".npz", ".json"))); Y = X.printed(ft); M0 = X.light_rows(ft)[0]
def lit(s, w, b):
    """log light over law, blue and red, at strength a 10^s with broken charge"""
    a1 = a * 10 ** s; la = {}
    for col in ("blue", "red"):
        z = O[f"{ft} {col}"]; T0 = T1 = 0.
        for lw, lg in zip(z["lw"], z["lgas"]):
            rh = 10 ** np.polyval(z["size"], lw - 11); gi = .25 * 10 ** lg if col == "blue" else 0.; B = .5 * 10 ** lw + gi; V2 = X.law2(X.G * B / rh, rh, a)[0]; g_ = V2 / rh; B1 = g_ * g_ / (a1 + g_) * rh * rh / X.G; Rd = rh / 1.678; Rp = float(X.push_radius(10 ** lw + 10 ** lg, a1)); Ms = (B1 - gi) / (.5 + b * float(X.inside(w, rh, Rd, Rp))); T0 = T0 + X.rings(10 ** lw + 10 ** lg, a); T1 = T1 + X.rings(Ms + 10 ** lg, a1, b * Ms, (lambda r: X.inside(w, r, Rd, Rp)) if b else None)
        y, al, e = Y[col]; t0 = al * np.tile(T1 / T0, 2); la[col] = float(np.log10((y * t0 / e ** 2).sum() / (t0 ** 2 / e ** 2).sum() / ((y * al / e ** 2).sum() / (al ** 2 / e ** 2).sum())))
    return M0["blue"]["la"] + la["blue"], M0["red"]["la"] + la["red"]
for s in (0, -.05, -.1, -.15, -.2, -.25, -.3, -.4, -.5, -.6):
    m = X.judge(X.ten(L, X.weigh(L, lv, a * 10 ** s), sg, J), K); pl, be = X.PL[m["at"]]; b_, r_ = lit(s, pl, be); x = X.lightfit(M0, np.float64(b_ - M0["blue"]["la"]), np.float64(r_ - M0["red"]["la"])); by = {w_: (round(float(m["curve"][1 + X.NB * i:1 + X.NB * (i + 1)].min()), 1), X.BG[int(np.argmin(m["curve"][1 + X.NB * i:1 + X.NB * (i + 1)]))]) for i, w_ in enumerate(X.PLACES)}
    P(f"   a0 x {10 ** s:.2f} ({s:+.2f} dex): none {m['none']:6.1f}, G {m['G']:6.1f}, C {m['C']:6.1f} at {X.pname(m['at']):<8} {'under' if m['C'] < lo else 'over'} the line; light over law there blue {b_:+.3f}, red {r_:+.3f}, misfit {x:.1f} (two numbers); by place {by}")
P("5. assumed errors and dice")
for f in (.7, .85, 1.15, 1.3, 1.5): k_ = dict(K, W=K["W"] / f); m = X.judge(n, k_); P(f"   errors x {f}: C {m['C']:.1f}, G {m['G']:.1f}, none {m['none']:.1f} against the same lines: {X.word(dict(m, trend=o['trend'] / f), hi, lo)}; with the trend rule aside {X.word(m, hi, lo, False)}")
hs = [];
for t in range(6): rg = np.random.default_rng([5, t]); S2 = {c_: v[rg.integers(0, len(v), len(v))] for c_, v in S.items()}; C2 = {k_: v[rg.integers(0, len(v), len(v))] for k_, v in C.items()}; k_, l_, _ = X.lines(C2, S2, 0, extra, seed=t + 1); m = X.judge(n, k_); hs.append((round(l_["hi"], 1), round(l_["lo"], 1), round(m["C"], 1), round(m["G"], 1), X.word(m, l_["hi"], l_["lo"])))
P("   skies drawn again (hi, lo, C, G, word):", hs)
P("6. one number: how far the three stand apart"); T = json.load(open(X.F_("comp", ft).replace(".npz", ".json"))); LS = json.load(open(X.F_("light", ft).replace(".npz", ".json"))); g = lambda b: np.arcsinh(np.asarray(b, float) / .1); m0 = json.load(open(X.os.path.join(X.ROOT, "closure_2026_12_24", "CGS1B_blind_companions", f"cgs1b_main_{ft}.json")))
for i, w_ in enumerate(X.PLACES):
    H = np.concatenate([[o["H"][0]], o["H"][1 + X.NB * i:1 + X.NB * (i + 1)]]); CC = np.concatenate([[o["curve"][0]], o["curve"][1 + X.NB * i:1 + X.NB * (i + 1)]]); f = lambda bs, v: PchipInterpolator(g(bs), v)(g(X.FINE)); yc = ((.78 * f(X.CB, T[w_]) - m0["cmp"]) / m0["err"]) ** 2; yl = X.lightfit(M0, f(X.LB_, LS[w_]["blue"]["shift"]), f(X.LB_, LS[w_]["red"]["shift"])); yd = f(X.CB, H); yd2 = f(X.CB, CC); t = (yc - yc.min()) + (yl - yl.min()) + (yd - yd.min()); k = int(np.argmin(t)); r3 = lambda y, v: [round(float(X.FINE[y <= v][j]), 2) for j in (0, -1)] if (y <= v).any() else None
    P(f"   {w_:<5} least joint misfit above each one's best {t[k]:.1f} at beta {X.FINE[k]:.2f} (companions {yc[k]:.1f} of {yc.min():.1f}, light {yl[k]:.1f} of {yl.min():.1f}, discs {yd[k]:.1f} of {yd.min():.1f}); three-error ranges: companions {r3(yc, 9)}, light {r3(yl - yl.min(), 9)}, discs {r3(yd - yd.min(), 9)}; discs without the free loss, 95 per cent {r3(yd2 - yd2.min(), 3.84)}")
    V = {}
    for nm, (cb, cr) in dict(independent=None or (0, 0), shared=(1, 1)).items():
        sb, sr = M0["blue"]["s"], M0["red"]["s"]; D2 = sb * sb + sr * sr if nm == "independent" else max((sb - sr) ** 2 * 1.2, 1e-6); y = X.lightfit(dict(M0, D=dict(s=D2 ** .5)), f(X.LB_, LS[w_]["blue"]["shift"]), f(X.LB_, LS[w_]["red"]["shift"])); V[nm] = r3(y - y.min(), 4)
    P("         light allows if the two colours' errors are:", V)
P("7. without the reach slope the discs allow:"); k_, l_, _ = X.lines(C, S, 0, extra, np.delete(X.ALL10, 3)); m = X.judge(n, k_); P("  ", {w_: X.fmt(v) for w_, v in X.fromdiscs(m["H"]).items()}); k_, l_, _ = X.lines(C, S, 0, extra, np.array([1, 2, 3, 5, 6, 8, 9])); m = X.judge(n, k_); P("   without the levels:", {w_: X.fmt(v) for w_, v in X.fromdiscs(m["H"]).items()}); k_, l_, _ = X.lines(C, S, 0, extra, np.arange(7)); m = X.judge(n, k_); P("   without the star factor:", {w_: X.fmt(v) for w_, v in X.fromdiscs(m["H"]).items()})
P("EXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
