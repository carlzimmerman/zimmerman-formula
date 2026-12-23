"""LHL1B, second job: the scores of LHL1 addendum A2 (which rings object), their power and a forecast, with the blind lane's own code. Its numbers were in rings_blind.out before the first program's rings and power files were opened.
RB_STORE=<folder> nice python3 -W ignore -B rings_blind.py move   (moved pairs for the clocks the blind lane had not run; about 12 minutes)
RB_STORE=<folder> nice python3 -W ignore -B rings_blind.py        -> rings_blind.out
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MODE = sys.argv[1] if len(sys.argv) > 1 else "score"; sys.argv = ["x", "none"]
import os, time; import lhl1b_pairs as Q; NEW = os.environ.get("RB_STORE", ""); EXTRA = [("own", .08), ("one", 0.), ("one", 3.5), ("kwh", 6.3), ("kwh", 8.), ("kwh", 10.)]
def mv(j): Q.OWN = NEW; t = time.time(); Q.move(j); return j, time.time() - t
def domove():
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(NEW + "/mv", exist_ok=True)
    if not os.path.exists(NEW + "/prep.npz"): os.symlink(Q.OWN + "/prep.npz", NEW + "/prep.npz")
    with ProcessPoolExecutor(6) as ex:
        for j, t in ex.map(mv, [j for c in EXTRA for j in Q.O.JM if j[2] == c]): print(j, f"{t:.0f} s", flush=True)
def main():
    import lhl1b_score as Z, json, math, numpy as np; from lhl1b_score import WS, FT, TG, QN, KL, OL, EX0, OWN, KP; LG = []
    def P(s=""): print(s, flush=True); LG.append(s)
    SD, DR, FR = list(WS.SD), list(WS.DR), list(WS.FR); HERE = Q.HERE; CC = [("kwh", m) for m in (3.5, 5., 6.3, 8., 10.)] + [("one", m) for m in (0., 2., 3.5)] + [("own", y) for y in (.08, .13)]
    fl = lambda f, n, c, al: "_".join([f, n.replace(" ", "-"), c[0], "%g" % c[1], "%g" % al]) + ".json"; _c = {}
    def rd(f, n, c, al, s):
        k = fl(f, n, c, al)
        if k not in _c: p = OWN + "/mv/" + k; _c[k] = json.load(open(p if os.path.exists(p) else NEW + "/mv/" + k))
        return np.log(np.array(_c[k][s]))
    CC = [c for c in CC if all(any(os.path.exists(o + "/mv/" + fl(f, n, c, al)) for o in (OWN, NEW)) for f in FT for n, al in [(n, 1.) for n in FR] + [("main", .876), ("main", .852)])]; P("clocks: " + ", ".join(f"{a} {b:g}" for a, b in CC))
    r = Z.light(); z = np.load(EX0 + "/wgh1/score.npz"); D0, p0 = z["D"], z["p"]; X0, E0 = D0[:, :, 0], D0[:, :, 1]; sk = [[json.load(open(f"{OWN}/sky_{i}_{k}.json")) for k in SD] for i in range(5)]; ar = lambda s: np.log(np.array([[x[s] for x in y] for y in sk]))
    ALS = ((.8784, .1114), (.874, .098)); A0 = (.876, .852); SAVE = {}
    def chi2(y, e, a, s):
        """the lane's score, squared: y = data less model, one common factor with a prior a +- s, 5 per cent more error on each ring"""
        w = 1 / (e ** 2 + .05 ** 2); A = ((y * w).sum(-1) + a / s ** 2) / (w.sum(-1) + 1 / s ** 2); return ((y - A[..., None]) ** 2 * w).sum(-1) + ((A - a) / s) ** 2
    _g = {}
    def geo(s, f, c):
        """what the clock does to ln width, for one node of the sky: main and other fronts, and with halos times the weight"""
        k = (s, f, c)
        if k not in _g:
            n0 = lambda n: rd("canonical", "back first" if n == "back first" else "main", ("none", 0), 1., s); _g[k] = np.array([rd(f, n, c, 1., s) - n0(n) for n in FR]), np.array([rd(f, "main", c, al, s) - rd("canonical", "main", ("none", 0), al, s) for al in A0])
        return _g[k]
    def grade(X, E, G, q, sw=1.):
        """X (..., 5 rows, 13 draws, 4 rings). Returns pairs' score over no clock (weakest row), and the main row counted directly; the published draw or the mean of the others, whichever is less"""
        L, H = G; S = []; raw = None
        for h, (al, er) in enumerate(ALS):
            al = al / r[q]; a, s = .5 * math.log(al), .5 * er / al * sw; N = chi2(X, E, a, s); C = [chi2(X[..., i, :, :] - L[0], E[i], a, s) for i in range(5)] + [chi2(X[..., 0, :, :] - L[j], E[0], a, s) for j in (1, 2, 3)] + [chi2(X[..., 0, :, :] - H[h], E[0], a, s)]
            C = np.stack(C, -1); M = np.concatenate([np.moveaxis(N, -2, -1), np.repeat(N[..., 0, :][..., None], 4, -1)], -1); i = C.argmin(-1)[..., None]; x = (np.take_along_axis(C, i, -1) - np.take_along_axis(M, i, -1))[..., 0]; S += [np.sqrt(np.maximum(x[..., 0], 0)), np.sqrt(np.maximum(x[..., 1:].mean(-1), 0))]
            if h == 0: m = np.sqrt(C[..., 0]); raw = np.minimum(m[..., 0], m[..., 1:].mean(-1)); n_ = np.sqrt(N[..., 0, :]); raw0 = np.minimum(n_[..., 0], n_[..., 1:].mean(-1))
        return np.minimum.reduce(S), raw, raw0
    li = lambda f, c: KL[f]["0.5"][KP.MU7.index(c[1])] if c[0] == "kwh" else OL[f]["%g" % c[1]][0]; soft = [c for c in CC if c[0] == "kwh"]; own = [c for c in CC if c[0] == "own"]; one = [c for c in CC if c[0] == "one"]
    CUT = {"all rings": (1, 1, 1, 1), "beyond 200": (0, 0, 1, 1), "beyond 100": (0, 1, 1, 1), "inside 200": (1, 1, 0, 0), "no ring": (0, 0, 0, 0)}; SKY = {"as it was": ("one", 0.), "mended 1.56": ("main", 1.56), "mended 1.51": ("main", 1.51), "source C": ("main", -.11), "none lost": ("none", 0.)}
    ND = TG
    def nodes(q, t): return [("none|0", 1.)] if q == "none" else [(f"{q}|{x:g}", w) for x, w in zip(ND, np.linalg.solve(np.vander(np.array(ND), len(ND), increasing=True).T, np.array(t) ** np.arange(len(ND))))] if t in ND else [(f"{q}|{x:g}", w) for x, w in zip(ND, cub(t))]
    def cub(t): V = np.vander(np.array(ND), 4); return np.array([float(t) ** 3, float(t) ** 2, float(t), 1.]) @ np.linalg.pinv(V)      # the blind lane's cubic through the grid, as weights
    def err(cut, k=1.): return np.where(np.array(CUT[cut], bool), E0 * k, 100.)
    def table(cut, sky, power=False, ek=1., sw=1.):
        q, t = SKY[sky]; o = {}
        for s, w in nodes(q, t):
            if abs(w) < 1e-12: continue
            X = X0 + ar("one|0") - ar(s)
            if power: X = np.full_like(X, .5 * math.log(ALS[0][0] / r[q]))
            for f in FT:
                for c in CC:
                    g = grade(X, err(cut, ek), geo(s, f, c), q, sw)
                    for n, v in zip(("S", "raw", "none"), g): o[f, c, n] = o.get((f, c, n), 0.) + w * float(v)
        R = {}
        for f in FT:
            W = {c: math.hypot(li(f, c), o[f, c, "S"]) for c in soft}; b = min(W, key=W.get); R[f] = dict(W1=W[b], at=b[1], P1=min(o[f, c, "S"] for c in soft if c[1] in (3.5, 5.)), none=o[f, CC[0], "none"], **{f"m{c[1]:g}": o[f, c, "raw"] for c in one}, **{f"y{c[1]:g}": math.hypot(li(f, c), o[f, c, "S"]) for c in own}, **{f"p{c[1]:g}": o[f, c, "S"] for c in soft})
        return R
    HD = ["W1", "at", "none"] + [f"m{c[1]:g}" for c in one] + [f"y{c[1]:g}" for c in own]; row = lambda x: " | ".join(f"{x[k]:5.2f}" for k in HD)
    P("known answer, all rings, against lhl1b_score.json (kwh 5, own 0.13 with light, one 2 raw; largest difference):"); J = json.load(open(HERE + "/lhl1b_score.json"))["all"]; w = 0
    for s in ("one|0", "main|1.6", "none|0"):
        for f in FT:
            for c, k in ((("kwh", 5.), "S"), (("own", .13), "S"), (("one", 2.), "raw")): w = max(w, abs(float(grade(X0 + ar("one|0") - ar(s), E0, geo(s, f, c), s.split("|")[0])[k == "raw"]) - J[f"{s}|{f}|{c[0]}|{c[1]:g}"][k]))
    P(f"{'PASS' if w < 1e-6 else 'FAIL'} {w:.1e}")
    P("\nW1 = clock soft where held, least over stiffness (at), with light. none = no clock, m = one stiffness per Mpc, pairs alone, main row counted directly. y = threshold clock with light.")
    for f in FT:
        P(f"\n1. SCORES, {f}: cut, sky | " + " | ".join(HD))
        for cut in CUT:
            for s in SKY: R = table(cut, s); SAVE[f"score|{f}|{cut}|{s}"] = R[f]; P(f"  {cut:10s} {s:12s} | {row(R[f])}")
        P(f"\n2. POWER, {f}, data exactly where ordinary fall puts them, light as measured")
        for cut in CUT:
            for s in SKY: R = table(cut, s, True); SAVE[f"power|{f}|{cut}|{s}"] = R[f]; P(f"  {cut:10s} {s:12s} | {row(R[f])}  (pairs' part at 3.5, 5: {R[f]['p3.5']:.2f}, {R[f]['p5']:.2f})")
        P(f"\n3. FORECAST, {f}: the power, mended 1.56, with smaller errors (the 5 per cent per ring that the score adds is kept)")
        for nm, ek, sw in (("pairs half", .5, 1.), ("weight half", 1., .5), ("both half", .5, .5)):
            for cut in ("all rings", "beyond 200"): R = table(cut, "mended 1.56", True, ek, sw); SAVE[f"fore|{f}|{cut}|{nm}"] = R[f]; P(f"  {cut:10s} {nm:12s} | {row(R[f])}")
    # Monte Carlo: skies in which pairs fall in the ordinary way
    P("\n4. MANY SKIES (4,000) in which pairs fall in the ordinary way. Drawn: each ring's error, 5 per cent more per ring, the weight of lone pairs. The five rows share their pairs (covariance = the smaller variance). Light as measured. Smooth: every simulated draw the same. Rough: the 13 draws keep their own scatter. pairs = W1 without light; ex2 = 2 per Mpc over no clock, weakest row (W2 is the main row counted directly). Last number: share that reads at least what the real pairs read in that sky.")
    rg = np.random.default_rng(12); NM = 4000; e = E0[:, 0]
    def mc(q, t, ek, sw, rough, cut="all rings"):
        a = .5 * math.log(ALS[0][0] / r[q]); s = .5 * ALS[0][1] / (ALS[0][0] / r[q]) * sw; Y = np.zeros((NM, 5, 4))
        for i in range(4): C = np.minimum.outer((e[:, i] * ek) ** 2, (e[:, i] * ek) ** 2); Y[:, :, i] = rg.multivariate_normal(np.zeros(5), C, NM)
        Y += .05 * rg.normal(size=(NM, 1, 4)) + a + s * rg.normal(size=(NM, 1, 1)); X = np.repeat(Y[:, :, None], 13, 2); nd = [x for x in nodes(q, t) if abs(x[1]) > 1e-12]
        if rough: V = X0 + ar("one|0") - sum(w * ar(n) for n, w in nd); X = X + V - V.mean(1, keepdims=True)
        out = {}
        for f in FT:
            V = {}
            for c in soft + one + own: G = [sum(w * geo(n, f, c)[u] for n, w in nd) for u in (0, 1)]; V[c] = grade(X, err(cut, ek), G, q, sw)
            out[f] = dict(W1=np.min([np.hypot(li(f, c), V[c][0]) for c in soft], 0), pairs=np.min([V[c][0] for c in soft if c[1] <= 5], 0), W2=V["one", 2.][1], none=V["one", 2.][2], ex2=V["one", 2.][0], **{f"m{c[1]:g}": V[c][1] for c in one if c[1] != 2}, **{f"y{c[1]:g}": np.hypot(li(f, c), V[c][0]) for c in own})
        return out
    RUN = [("mended 1.56, smooth", "main", 1.56, 1., 1., 0, "all rings"), ("mended 1.56, rough", "main", 1.56, 1., 1., 1, "all rings"), ("as it was, rough", "one", 0., 1., 1., 1, "all rings"), ("source C, rough", "main", -.11, 1., 1., 1, "all rings"), ("none lost, rough", "none", 0., 1., 1., 1, "all rings"), ("beyond 200, mended, rough", "main", 1.56, 1., 1., 1, "beyond 200"), ("errors halved, mended, smooth", "main", 1.56, .5, .5, 0, "all rings")]
    for nm, *a in RUN:
        o = mc(*a)
        for f in FT:
            P(f"  {nm}, {f}: name median (16 to 84 per cent), share above 3, above 5, at or above the real reading")
            rl = SAVE[f"score|{f}|{a[-1]}|" + {("main", 1.56): "mended 1.56", ("one", 0.): "as it was", ("main", -.11): "source C", ("none", 0.): "none lost"}[a[0], a[1]]]; rl = dict(rl, W2=rl["m2"]) if a[2] == 1 else {}
            for k, v in o[f].items(): SAVE[f"mc|{f}|{nm}|{k}"] = [float(np.median(v)), float((v >= 3).mean()), float((v >= 5).mean())]; P(f"     {k:6s} {np.median(v):.2f} ({np.percentile(v, 16):.2f} to {np.percentile(v, 84):.2f})  {100 * (v >= 3).mean():5.1f}  {100 * (v >= 5).mean():5.1f}" + (f"  {100 * (v >= rl[k]).mean():5.1f} (real {rl[k]:.2f})" if k in rl else ""))
    open(HERE + "/rings_blind.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__": domove() if MODE == "move" else main()
