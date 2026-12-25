"""SRT1: is the calm charge at the edge of gas-rich discs still short of rest, so that they turn slowly there?
A ring where the charge has not come to rest lacks a part of the charge's pull: V^2 = V_law^2 - DEEP (V_law^2 - V_N^2) exp(-AGE / (X t)). t = settling time of that ring (srt1_size.py), by one of two clocks: MEET (the theory's own touches, X = 1 is the theory's own rate) and TURN (r / V).
X, one number for all discs, says how many times slower than that clock the charge settles. Each disc weighs its own stars by its inner rings with the same rule on them; then the rule has to forecast its last ring and a ring near 0.7 of the way out. In the right place nothing is left over.
python3 -W ignore -B srt1.py plan seed M | rules | run      plan and rules never set a measured speed beside the law
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import srt1_size as C; Z, S, L10, A0 = C.Z, C.S, C.L10, C.A0; import osw1 as O, numpy as np; EXT = O.EXT; OUT = []
CLOCKS = ("MEET", "TURN"); DEEP, AGE = C.DEEP, C.AGE; XN = dict(MEET=(0, .3, 1, 2, 3.5, 6, 10, 17, 30, 55, 100, 300), TURN=(0, 1, 3, 6, 10, 17, 30, 55, 100, 170, 300, 1000)); XG = {c: np.unique(np.r_[0, 1, np.geomspace(XN[c][1], XN[c][-1], 61)]) for c in CLOCKS}
NAMES = ("edge level", "edge gas", "edge mass", "edge clock", "0.7 level", "0.7 gas", "0.7 mass", "stars level", "stars gas", "stars mass"); FF, FG, PRI = O.FF, O.FG, O.PRI
KM = 4 * math.pi * C.GN * C.KPC ** 2 / 1e10 / C.COOL / C.GYR; KT = C.KPC / 1e5 / C.GYR       # MEET: t = KM r^2 / (V_law^2 - b); TURN: t = KT r / V, in Gyr with kpc and km/s
def P(s=""): print(s, flush=True); OUT.append(s)
def speed(b, r, a0, c, X, deep, own=None, creep=1.):
    """log10 speed where the charge has had AGE to settle; X = 0: the law. own: factor on the density, ring by ring"""
    L = S.law(np.maximum(b, 1.), r, a0)
    if not X: return L
    V2 = 10 ** (2 * L); gc = np.maximum(V2 - b, 1e-9 * V2); t = KM * r * r / gc if c == "MEET" else KT * r / np.sqrt(V2)
    if own is not None: t = t / own
    return .5 * L10(V2 - deep * gc * np.exp(-(AGE / (X * t)) ** creep))
def bracket(D, a0):
    """2 + slope of the charge's pull with radius, from each disc's own listed rings; 1 where the curve is flat; held between 0.5 and 3"""
    b = np.maximum(D["st"] + D["gs"], 1.); g = np.maximum(10 ** (2 * S.law(b, D["r"], a0)) - b, 1e-3) / D["r"]; o = np.ones(len(b))
    for a, e in zip(*(lambda c: (c[:-1], c[1:]))(np.searchsorted(D["id"], np.arange(len(D["ms"]) + 1)))):
        if e - a > 3: o[a:e] = 2 + np.gradient(np.log(g[a:e]), np.log(D["r"][a:e]))
    return np.clip(o, .5, 3)
def forecast(D, a0, fr, sh, c="MEET", X=0, deep=DEEP, own=None, creep=1.):
    """per disc: edge less forecast, ring near 0.7 less forecast, star factor (dex); as in osw1.py, with the unsettled part put in"""
    q, start, has, mid, last = fr; V = L10(np.maximum(D["V"], 1.)); st, gs, r = D["st"], D["gs"], D["r"]; law = lambda k: speed(st[k][:, None] * FF + gs[k][:, None], r[k][:, None], a0, c, X, deep, None if own is None else own[k][:, None], creep) + sh[k][:, None]
    n = np.diff(np.r_[start, len(q)]); w = np.add.reduceat(((V[q][:, None] - law(q)) / D["re"][q][:, None]) ** 2, start, 0) / np.maximum(1, n / 3)[:, None] + (FG / PRI) ** 2; w = np.exp(-.5 * (w - w.min(1)[:, None])); w /= w.sum(1)[:, None]
    o = np.full((len(last), 3), np.nan); m = np.maximum(mid[has], 0); o[has, 0] = V[last[has]] - (law(last[has]) * w).sum(1); o[has, 1] = np.where(mid[has] >= 0, V[m] - (law(m) * w).sum(1), np.nan); o[has, 2] = w @ FG; return o
def features(D, a0, F, W=None):
    X = O.design(D)[0]; e = np.cumsum(np.bincount(D["id"], minlength=len(D["ms"]))) - 1; t = L10(C.clocks((D["st"] + D["gs"])[e], D["r"][e], a0)[0]["MEET"]); a = [O.lines_(X, F[:, :, j], W) for j in range(3)]
    return np.concatenate([a[0][:, :3], O.lines_(np.c_[X, t - np.median(t)], F[:, :, 0], W)[:, -1:], a[1][:, :3], a[2][:, :3]], 1)
def nodes(D, a0, ft, shift=False, deep=DEEP, own=False, W=None, creep=1.):
    """the ten numbers at every place (clock, X)"""
    fr = O.frame(D); sh = D["shc" if ft == "canonical" else "sha"] if shift else np.zeros(len(D["r"])); w = bracket(D, a0) if own else None; F = [forecast(D, a0, fr, sh)] + [forecast(D, a0, fr, sh, c, X, deep, w, creep) for c in CLOCKS for X in XN[c][1:]]; f = features(D, a0, np.array(F), W); n = len(XN["MEET"]) - 1; return dict(MEET=f[:1 + n], TURN=np.r_[f[:1], f[1 + n:]])
def fine(N, c):
    u = lambda x: np.where(np.asarray(x, float) > 0, L10(np.maximum(x, 1e-9)), L10(XN[c][1]) - .5); return np.stack([np.interp(u(XG[c]), u(XN[c]), v) for v in N[c].T], 1)
def answer(N, z, Ci, tol, g):
    """misfit without unsettled charge, with a loss that goes with gas share (one free size, 1 = -0.055), with unsettled charge by each clock (one free X), and with both; bound: 95 per cent range of X beside a free loss by gas share, errors stretched so that the best fit is fair"""
    d = N["MEET"][0] - z; G = g @ Ci @ g; A = float(d @ Ci @ g / G); u = d - A * g; r = dict(gas=dict(chi=float(u @ Ci @ u), size=A), none=float(d @ Ci @ d), each={})
    for c in CLOCKS:
        q = fine(N, c) - z; x = ((q @ Ci) * q).sum(1); i = int(x.argmin()); B = q @ Ci @ g / G; y = x - B * B * G; j = int(y.argmin()); ok = XG[c][y <= y[j] + 4 * max(y[j] / 8, 1)]
        r["each"][c] = dict(chi=float(x[i]), X=float(XG[c][i]), left=float(q[i, 1]), own=float(x[np.argmin(abs(XG[c] - 1))]), both=float(y[j]), bX=float(XG[c][j]), size=float(B[j]), range=[float(ok.min()), float(ok.max())], all=x.tolist())
    b = min(CLOCKS, key=lambda c: r["each"][c]["chi"]); return dict(r, best=b, chi=r["each"][b]["chi"], X=r["each"][b]["X"], gain=r["none"] - r["each"][b]["chi"], over=r["each"][b]["chi"] - r["gas"]["chi"])
TRUE = dict(MEET7=("MEET", 7), MEET12=("MEET", 12), TURN30=("TURN", 30), TURN60=("TURN", 60)); YES = tuple(TRUE); NO = ("GAS", "MOSTER", "BEHROOZI"); CAUSES = ("LAW", "GAS", "FULL", "CURVE", "WEAK", "MOSTER", "BEHROOZI") + YES
def fake(D, t, rng, a0, ft):
    if t not in TRUE: return O.fake(D, t, rng, a0, ft)
    c, X = TRUE[t]; b = D["st"] + D["gs"]; s = speed(b, D["r"], a0, c, X, DEEP) - S.law(np.maximum(b, 1.), D["r"], a0); F = S.fake(dict(D, shc=s, sha=s), "FULL", rng, a0, ft); F["shc"], F["sha"] = D["shc"], D["sha"]; i = D["id"]; x = Z.mx(D)[1]      # from here as in osw1.fake: errors that all discs share
    e = {k: v * rng.normal() for k, v in O.SHARED.items()}; q = e["ds"] + e["ks"] * (x - np.median(x)); d = e["dd"]
    return dict(F, st=F["st"] * 10 ** (q[i] + d), gs=F["gs"] * 10 ** (e["dg"] + d), ms=F["ms"] + q + 2 * d, mg=F["mg"] + e["dg"] + 2 * d, r=F["r"] * 10 ** d, Rd=F["Rd"] * 10 ** d, last=F["last"] * 10 ** d, re=np.hypot(np.minimum(D["eV"] / np.maximum(F["V"], 1) / math.log(10), .1), .03))
PLANNED = O.PLANNED
def plan(seed, M):
    D = O.get(); g = O.groups(D); rng = np.random.default_rng(seed); R = {}
    for ft, a0 in A0.items():
        for t in CAUSES:
            for _ in range(M):
                F = fake(D, t, rng, a0, ft)
                for q in PLANNED: R.setdefault(f"{ft}|{t}|{q}", []).append({u: v.tolist() for u, v in nodes(S.sub(F, g[q]), a0, ft).items()})
    json.dump(R, open(os.path.join(EXT, f"srt1_plan_{seed}.json"), "w"))
def skies():
    W = {}
    for f in sorted(glob.glob(os.path.join(EXT, "srt1_plan_*.json"))):
        for k, v in json.load(open(f)).items(): W.setdefault(k, []).extend([{u: np.array(a) for u, a in q.items()} for q in v])
    return W
def zero(W, ft, q, boot=None):
    a = np.array([v["MEET"][0] for v in W[f"{ft}|LAW|{q}"]]); K = np.cov(a.T)
    if boot is not None: k = np.maximum(boot / a.std(0), 1.); K = K * np.outer(k, k)
    return a.mean(0), np.linalg.inv(K), np.sqrt(np.diag(K))
KEEP = {}; GAIN = 9.; WORDS = ("DO IT", "DO NOT", "CANNOT TELL")
def lines(W, ft, q, boot=None):
    """from skies. hi: 97.5 per cent of skies where unsettled charge makes the trend have a best misfit below it (the worst of four). over: the same for that misfit less the one of a plain loss by gas share. lo: 2.5 per cent of skies where something else makes the trend have a best misfit below it (the kindest of three)"""
    if (ft, q) not in KEEP: z, Ci, e = zero(W, ft, q); g = np.array([v["MEET"][0] for v in W[f"{ft}|GAS|{q}"]]).mean(0) - z; KEEP[ft, q] = z, Ci, e, g, {t: [answer(v, z, Ci, e[1], g) for v in W[f"{ft}|{t}|{q}"]] for t in CAUSES}
    z, Ci, e, g, M = KEEP[ft, q]; zb, Cb, eb = (z, Ci, e) if boot is None else zero(W, ft, q, boot); B = M if boot is None else {t: [answer(v, zb, Cb, eb[1], g) for v in W[f"{ft}|{t}|{q}"]] for t in NO}; h = lambda t, R, k: np.array([a[k] for a in R[t]])
    return (max(np.percentile(h(t, M, "chi"), 97.5) for t in YES), max(0., max(np.percentile(h(t, M, "over"), 97.5) for t in YES)), min(np.percentile(h(t, B, "chi"), 2.5) for t in NO)), M, (zb, Cb, eb, g)
def word(a, L): hi, ov, lo = L; return "DO NOT" if a["chi"] > hi and a["over"] > ov else "DO IT" if a["gain"] >= GAIN and a["chi"] < min(lo, hi) and a["over"] < 0 else "CANNOT TELL"
END = "SRT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def rules():
    W = skies(); P(f"{len(W['canonical|LAW|ALL'])} made-up skies for each cause and footing. Misfit on ten numbers. C = best misfit with unsettled charge (either clock, one free X); G = misfit with a plain loss by gas share (one free size)")
    for ft in A0:
        for q in PLANNED:
            L, M, (z, Ci, e, g) = lines(W, ft, q); P(f"\n{ft}, {q}: DO NOT if C > {L[0]:.0f} and C - G > {L[1]:.0f}; DO IT if C < {min(L[0], L[2]):.0f}, C < G and {GAIN:.0f} better than none. A true law leaves over by itself: " + ", ".join(f"{a} {b:+.3f} +- {c:.3f}" for a, b, c in zip(NAMES, z, e)))
            for t in CAUSES:
                raw = np.array([v["MEET"][0] for v in W[f"{ft}|{t}|{q}"]]).mean(0) - z; h = lambda k: np.array([a[k] for a in M[t]]); m = lambda k: np.array([a["each"]["MEET"][k] for a in M[t]]); seen = np.array([v["MEET"][0][1] - z[1] < -2 * e[1] for v in W[f"{ft}|{t}|{q}"]]); w = [word(a, L) if s else "NO TREND" for a, s in zip(M[t], seen)]; g_ = np.array([a["gas"]["chi"] for a in M[t]])
                P(f"  {t:9s} edge level {raw[0]:+.3f}, gas {raw[1]:+.3f}, clock {raw[3]:+.3f}, 0.7 gas {raw[5]:+.3f} | none {np.median(h('none')):.0f}, C {np.median(h('chi')):.0f} ({np.percentile(h('chi'), 2.5):.0f} to {np.percentile(h('chi'), 97.5):.0f}), G {np.median(g_):.0f}, C - G {np.median(h('over')):+.0f} ({np.percentile(h('over'), 2.5):+.0f} to {np.percentile(h('over'), 97.5):+.0f}); MEET X {np.median(m('X')):.1f}, beside a loss by gas share X {np.median(m('bX')):.1f} and size {np.median(m('size')):.2f} | " + ", ".join(f"{u} {np.mean([v == u for v in w]):.0%}" for u in WORDS + ("NO TREND",)) + f"; where the trend shows: " + ", ".join(f"{u} {np.mean([v == u for v, s in zip(w, seen) if s] or [0]):.0%}" for u in WORDS))
    P(END); open(os.path.join(HERE, "srt1_rules.out"), "w").write("\n".join(OUT) + "\n")
WAYS = {**O.WAYS, "a0 0.1 dex higher": dict(up=.1), "a0 0.1 dex lower": dict(up=-.1), "a shallower loss (0.47)": dict(deep=.47), "a deeper loss (0.67)": dict(deep=.67), "a slower creep to rest (power 0.7)": dict(creep=.7), "density from each disc's own curve": dict(own=True)}
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "srt1.py", "srt1_size.py", "srt1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    W, D, J = skies(), O.get(), {}; P("X = how many times slower than the clock; C = best misfit with unsettled charge (one free X), G = with a plain loss by gas share (one free size)")
    for ft, a0 in A0.items():
        J[ft] = {}; P(f"\n== {ft}")
        for name, G, kw in [(q, S.sub(D, k), {}) for q, k in O.groups(D).items()] + [(n, D, k) for n, k in WAYS.items()]:
            k = dict(kw); up, deep, own = k.pop("up", 0.), k.pop("deep", DEEP), k.pop("own", False); creep = k.pop("creep", 1.); G, sh = O.way(G, **k) if k else (G, False); a_ = a0 * 10 ** up
            N = nodes(G, a_, ft, sh, deep, own, creep=creep); o = forecast(G, a_, O.frame(G), G["shc" if ft == "canonical" else "sha"] if sh else np.zeros(len(G["r"]))); rng = np.random.default_rng(9); n = len(o); B = features(G, a_, np.repeat(o[None], 400, 0), np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(400)], float)).std(0)
            L, _, (z, Ci, e, g) = lines(W, ft, name if name in PLANNED else "ALL", B); a = answer(N, z, Ci, e[1], g); d = N["MEET"][0] - z; w = word(a, L) if d[1] < -2 * e[1] else "NO TREND TO EXPLAIN"; J[ft][name] = dict(n=n, word=w, lines=[float(v) for v in L], numbers=dict(zip(NAMES, [[float(p), float(q)] for p, q in zip(d, e)])), **a)
            P(f"  {name:36s} {n:3d} discs: edge level {d[0]:+.3f} +- {e[0]:.3f}, gas {d[1]:+.3f} +- {e[1]:.3f}, clock {d[3]:+.3f} +- {e[3]:.3f} | none {a['none']:.0f}; unsettled C = {a['chi']:.0f} ({a['best']} X {a['X']:.1f}); loss by gas share G = {a['gas']['chi']:.0f} (size {a['gas']['size']:.2f}); lines C {L[0]:.0f}, C - G {L[1]:.0f}, low {min(L[0], L[2]):.0f} -> {w}")
            if name == "ALL":
                P("       all ten, less what a true law leaves over: " + ", ".join(f"{u} {p:+.3f} +- {q:.3f}" for u, p, q in zip(NAMES, d, e)))
                for c, v in a["each"].items(): P(f"       {c}: best X {v['X']:.1f}, misfit {v['chi']:.0f}, gas trend left {v['left']:+.3f}" + (f"; at the theory's own rate {v['own']:.0f}" if c == "MEET" else "") + f"; beside a free loss by gas share: X {v['bX']:.1f} ({v['range'][0]:.1f} to {v['range'][1]:.1f}), size of the loss {v['size']:.2f}, misfit {v['both']:.0f}")
    m = [J[f]["ALL"]["word"] for f in A0]; w = m[0] if m[0] == m[1] else " / ".join(m); bad = [f"{f}: {k} {v['word']}" for f, u in zip(A0, m) for k, v in J[f].items() if v["word"] not in (u, "CANNOT TELL", "NO TREND TO EXPLAIN")]; J["word"] = dict(word=w, fragile=bad); P(f"\nWORD: EDGES SHORT OF REST {w}" + (", FRAGILE (" + "; ".join(bad) + ")" if bad else ", no row changes it"))
    json.dump(J, open(os.path.join(HERE, "srt1.json"), "w"), indent=1); P(END); open(os.path.join(HERE, "srt1.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    if sys.argv[1] == "plan": plan(int(sys.argv[2]), int(sys.argv[3]))
    if sys.argv[1] == "rules": rules()
    if sys.argv[1] == "run": run()
