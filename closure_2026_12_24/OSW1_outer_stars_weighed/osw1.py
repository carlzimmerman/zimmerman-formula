"""OSW1: do outer stars, heavier for their light than the tables say, make gas-rich discs look slow at their edge? With the law's strength as it stands, and with that strength set free.
Every disc weighs its own stars by its inner rings with the law true; then the law has to forecast its last ring and a ring near 0.7 of the way out. Under the right (k, s) nothing is left over: no level, no trend with gas share, mass or reach.
k = extra weight of outer stars (osw1_size.py, four shapes); s = log10 of the law's a0 over the one on record.
python3 -W ignore -B osw1.py plan seed M | rules | run      plan and rules never set a measured speed beside the law
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import osw1_size as Z; S, P_, L10, A0, EXT = Z.S, Z.P_, Z.L10, Z.A0, Z.EXT; import numpy as np; OUT = []
KN = dict(RISE=(0, .1, .2, .3), STEP2=(0, .25, .5, .75), STEP3=(0, .4, .8, 1.2), LATE=(0, .15, .3, .43)); SN = (-.9, -.6, -.3, 0., .2)       # places where the forecasts are worked out; between them a smooth curve
NAMES = ("edge level", "edge gas", "edge mass", "edge reach", "0.7 level", "0.7 gas", "0.7 mass", "stars level", "stars gas", "stars mass"); FG = np.linspace(-.8, .8, 41); FF = 10 ** FG; PRI = .25
def P(s=""): print(s, flush=True); OUT.append(s)
def get(): D = S.get(); D = S.sub(D, S.sets(D)["ALL"]); D["re"] = np.hypot(np.minimum(D["eV"] / np.maximum(D["V"], 1) / math.log(10), .1), .03); return D
S.RING = tuple(S.RING) + ("re",)
def frame(D):
    """rings used: inner ones (one disc length to half the last radius), the one nearest 0.7, the last"""
    c = np.searchsorted(D["id"], np.arange(len(D["ms"]) + 1)); r, n = D["r"], len(D["ms"]); last = c[1:] - 1; mid = np.full(n, -1); In = []
    for j in range(n):
        a, b = c[j], c[j + 1]; q = np.arange(a, b); u = r[a:b] / r[b - 1]; In.append(q[(r[a:b] >= D["Rd"][j]) & (u <= .5)]); m = q[(u > .55) & (u < .86)]
        if len(m): mid[j] = m[np.argmin(abs(r[m] / r[b - 1] - .7))]
    has = np.array([len(q) > 0 for q in In]); n = np.array([len(q) for q in In])[has]; return np.concatenate(In), np.r_[0, np.cumsum(n)[:-1]], has, mid, last
def forecast(D, a0, sh, fr):
    """per disc: edge less forecast, ring near 0.7 less forecast, and the star factor (dex) its inner rings ask for"""
    q, start, has, mid, last = fr; V = L10(np.maximum(D["V"], 1.)); st, gs, r = D["st"], D["gs"], D["r"]; law = lambda k: S.law(np.maximum(st[k][:, None] * FF + gs[k][:, None], 1.), r[k][:, None], a0) + sh[k][:, None]
    n = np.diff(np.r_[start, len(q)]); c = np.add.reduceat(((V[q][:, None] - law(q)) / D["re"][q][:, None]) ** 2, start, 0) / np.maximum(1, n / 3)[:, None] + (FG / PRI) ** 2; w = np.exp(-.5 * (c - c.min(1)[:, None])); w /= w.sum(1)[:, None]
    o = np.full((len(last), 3), np.nan); m = np.maximum(mid[has], 0); o[has, 0] = V[last[has]] - (law(last[has]) * w).sum(1); o[has, 1] = np.where(mid[has] >= 0, V[m] - (law(m) * w).sum(1), np.nan); o[has, 2] = w @ FG; return o
def design(D):
    """level, gas share, mass, mass squared, and an own offset for every survey after the first that has at least 8 discs with inner rings"""
    m, x = Z.mx(D); i = D["id"]; u = np.bincount(i, (D["r"] >= D["Rd"][i]) & (D["r"] <= .5 * D["last"][i]), minlength=len(m)) > 0; g = [1. * (D["src"] == k) for k in [k for k in range(3) if ((D["src"] == k) & u).sum() >= 8][1:]]; cen = lambda q: q - np.median(q); X = np.stack([np.ones(len(m)), cen(x), m - 10.3, (m - 10.3) ** 2] + [q - q.mean() for q in g], 1); return X, cen(L10(D["last"] / D["Rd"]))
def lines_(X, Y, W=None):
    """S.robust for many sets of numbers (rows of Y) at once: straight fits in which far discs count less; NaN or more than 0.6 dex off = left out"""
    ok = np.isfinite(Y) & (abs(Y) < .6); y = np.where(ok, Y, 0.); w0 = ok * (1. if W is None else W); w = w0.copy(); XX = X[:, :, None] * X[:, None, :]; out = w0 <= 0; n = (~out).sum(1); at = np.arange(len(Y))
    for _ in range(12):
        p = np.linalg.solve(np.einsum("aj,jpq->apq", w, XX) + 1e-9 * np.eye(X.shape[1]), np.einsum("aj,jp->ap", w * y, X)[..., None])[..., 0]; r = abs(y - p @ X.T); q = np.sort(np.where(out, np.inf, r), 1); s = 1.4826 * .5 * (q[at, (n - 1) // 2] + q[at, n // 2]); w = w0 * np.minimum(1, 1.5 * s[:, None] / np.maximum(r, 1e-9))
    return p
def features(D, O, W=None):
    """the ten numbers for many forecasts at once, O = (which, disc, 3)"""
    X, re = design(D); a = [lines_(X, O[:, :, j], W) for j in range(3)]; return np.concatenate([a[0][:, :3], lines_(np.c_[X, re], O[:, :, 0], W)[:, -1:], a[1][:, :3], a[2][:, :3]], 1)
def nodes(D, a0, foot, shift=False, shapes=Z.SHAPES, W=None):
    """the ten numbers at every place (shape, k, s)"""
    fr = frame(D); sh = D["shc" if foot == "canonical" else "sha"] if shift else np.zeros(len(D["r"])); H = [D] + [Z.heavier(D, t, k) for t in shapes for k in KN[t][1:]]; f = features(D, np.array([forecast(h, a0 * 10 ** s, sh, fr) for h in H for s in SN]), W).reshape(len(H), len(SN), -1); R = {}; c = 1
    for t in shapes: n = len(KN[t]) - 1; R[t] = np.concatenate([f[:1], f[c:c + n]]); c += n
    return R
def lagr(x, X): return np.stack([np.prod([(x - b) / (a - b) for b in X if b != a], 0) for a in X], -1)
KG, SG = np.linspace(0, 1, 31), np.linspace(-.9, .2, 23); S0 = int(np.argmin(abs(SG))); J0 = SN.index(0.)
LK, LS = {t: lagr(KG * KN[t][-1], KN[t]) for t in KN}, lagr(SG, SN)
def fine(N, t): return np.tensordot(LK[t], np.tensordot(LS, N, (1, 1)), (1, 1))      # on 31 x 23 places
def fit(N, z, Ci):
    """misfit over (k, s) for every shape, and the gas trend left at the edge; z = what a true law leaves over by itself in made-up skies"""
    o = {}
    for t in N: d = fine(N[t], t) - z; o[t] = ((d @ Ci) * d).sum(-1), d[..., 1]
    return o
def answer(N, z, Ci, tol, g):
    """law as it stands (s = 0) and law's strength free: best place, its gain over no outer stars, and the misfit of the best place WITH outer stars that takes the gas trend at the edge away"""
    f = fit(N, z, Ci); r = {}; d = N["RISE"][0, J0] - z; A = float(d @ Ci @ g / (g @ Ci @ g)); u_ = d - A * g; r["gas"] = dict(chi=float(u_ @ Ci @ u_), size=A)      # rival: the law as it stands with a loss that goes with gas share, one free size (1 = -0.055)
    for lab, cut in (("fixed", lambda q: q[:, S0:S0 + 1]), ("free", lambda q: q)):
        c = {t: cut(v[0]) for t, v in f.items()}; sg = SG[S0:S0 + 1] if lab == "fixed" else SG; none = min(float(v[0].min()) for v in c.values()); t = min(c, key=lambda t: c[t].min()); i, j = np.unravel_index(np.argmin(c[t]), c[t].shape); mend = {}
        for u, (q, b) in f.items(): m = np.where((cut(b) >= -tol) & (np.arange(len(KG)) > 0)[:, None], cut(q), 1e9); a = np.unravel_index(np.argmin(m), m.shape); mend[u] = (float(m.min()), float(KG[a[0]] * KN[u][-1]), float(sg[a[1]]))
        v = min(mend, key=lambda u: mend[u][0]); r[lab] = dict(shape=t, k=float(KG[i] * KN[t][-1]), s=float(sg[j]), chi=float(c[t].min()), none=none, gain=none - float(c[t].min()), left=float(cut(f[t][1])[i, j]), mend=mend[v][0], mshape=v, mk=mend[v][1], ms=mend[v][2], each=mend, best={u: (float(q.min()), float(KG[np.unravel_index(np.argmin(q), q.shape)[0]] * KN[u][-1])) for u, q in c.items()})
    return r
TRUE = dict(OUT_RISE=("RISE", .3, 0.), OUT_STEP2=("STEP2", .55, 0.), OUT_STEP3=("STEP3", 1., 0.), WEAK_RISE=("RISE", .25, -.35), WEAK_STEP3=("STEP3", .9, -.35)); CAUSES = ("LAW", "GAS", "FULL", "CURVE", "WEAK", "MOSTER", "BEHROOZI") + tuple(TRUE)
SHARED = dict(ds=.08, dg=.04, dd=.03, ks=.05)       # errors all discs share, dex: star mass, gas mass, distance; and star mass in step with gas share, per factor ten
def fake(D, t, rng, a0, foot):
    N, i = len(D["ms"]), D["id"]; r = D["r"]; b = S.law(np.maximum(D["st"] + D["gs"], 1.), r, a0); m, x = Z.mx(D)
    if t in ("LAW", "FULL", "CURVE", "MOSTER", "BEHROOZI"): F = S.fake(D, t, rng, a0, foot)
    else:
        if t == "GAS": s = -.055 * (x - np.percentile(x, 5))[i] * np.minimum(r / D["last"][i], 1) ** 2
        else: q, k, w = TRUE.get(t, ("RISE", 0., -.3)); H = Z.heavier(D, q, k); s = S.law(np.maximum(H["st"] + H["gs"], 1.), r, a0 * 10 ** w) - b
        F = S.fake(dict(D, shc=s, sha=s), "FULL", rng, a0, foot); F["shc"], F["sha"] = D["shc"], D["sha"]
    e = {k: v * rng.normal() for k, v in SHARED.items()}; q = e["ds"] + e["ks"] * (x - np.median(x)); d = e["dd"]
    return dict(F, st=F["st"] * 10 ** (q[i] + d), gs=F["gs"] * 10 ** (e["dg"] + d), ms=F["ms"] + q + 2 * d, mg=F["mg"] + e["dg"] + 2 * d, r=F["r"] * 10 ** d, Rd=F["Rd"] * 10 ** d, last=F["last"] * 10 ** d, re=np.hypot(np.minimum(D["eV"] / np.maximum(F["V"], 1) / math.log(10), .1), .03))
def groups(D): q = S.sets(D); return {k: q[k] for k in ("ALL", "SPARC", "Apertif and WALLABY", "OLD", "NEW", "above 10^9.5", "tilt 45 to 75", "no bulge")}
PLANNED = ("ALL", "SPARC", "Apertif and WALLABY")
def plan(seed, M):
    D = get(); g = groups(D); rng = np.random.default_rng(seed); R = {}
    for ft, a0 in A0.items():
        for t in CAUSES:
            for _ in range(M):
                F = fake(D, t, rng, a0, ft)
                for q in PLANNED: R.setdefault(f"{ft}|{t}|{q}", []).append({u: v.tolist() for u, v in nodes(S.sub(F, g[q]), a0, ft).items()})
    json.dump(R, open(os.path.join(EXT, f"osw1_plan_{seed}.json"), "w"))
def skies():
    W = {}
    for f in sorted(glob.glob(os.path.join(EXT, "osw1_plan_*.json"))):
        for k, v in json.load(open(f)).items(): W.setdefault(k, []).extend([{u: np.array(a) for u, a in q.items()} for q in v])
    return W
def zero(W, ft, q, boot=None):
    """zero and error of the ten numbers from skies where the law holds; boot = the real discs' own scatter, used where it is larger"""
    a = np.array([v["RISE"][0, J0] for v in W[f"{ft}|LAW|{q}"]]); C = np.cov(a.T)
    if boot is not None: k = np.maximum(boot / a.std(0), 1.); C = C * np.outer(k, k)
    return a.mean(0), np.linalg.inv(C), np.sqrt(np.diag(C))
WORDS = ("DO IT", "DO NOT", "CANNOT TELL"); GAIN = 9.; YES = dict(fixed=("OUT_RISE", "OUT_STEP2", "OUT_STEP3"), free=("OUT_RISE", "OUT_STEP2", "OUT_STEP3", "WEAK_RISE", "WEAK_STEP3")); NO = ("GAS", "MOSTER", "BEHROOZI")
KEEP = {}
def lines(W, ft, q, boot=None):
    """M = misfit of the best place with outer stars where the gas trend is gone. high: 97.5 per cent of skies where outer stars make the trend lie below it (the worst shape). low: 2.5 per cent of skies where something else makes it lie below it (the kindest). boot: real scatter, used for the low line"""
    if (ft, q) not in KEEP: z, Ci, e = zero(W, ft, q); g = np.array([v["RISE"][0, J0] for v in W[f"{ft}|GAS|{q}"]]).mean(0) - z; KEEP[ft, q] = z, Ci, e, g, {t: [answer(v, z, Ci, e[1], g) for v in W[f"{ft}|{t}|{q}"]] for t in CAUSES}
    z, Ci, e, g, M = KEEP[ft, q]; zb, Cb, eb = (z, Ci, e) if boot is None else zero(W, ft, q, boot); B = M if boot is None else {t: [answer(v, zb, Cb, eb[1], g) for v in W[f"{ft}|{t}|{q}"]] for t in NO}; h = lambda t, lab, R: np.array([a[lab]["mend"] for a in R[t]])
    return {lab: (max(np.percentile(h(t, lab, M), 97.5) for t in YES[lab]), min(np.percentile(h(t, lab, B), 2.5) for t in NO)) for lab in YES}, M, (zb, Cb, eb, g)
def word(a, lab, L):
    hi, lo = L[lab]; v = a[lab]; return "DO NOT" if v["mend"] > hi and v["mend"] - min(v["chi"], v["none"], a["gas"]["chi"]) > GAIN else "DO IT" if v["gain"] >= GAIN and v["mend"] < min(lo, hi) else "CANNOT TELL"
END = "OSW1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def rules():
    W = skies(); P(f"{len(W['canonical|LAW|ALL'])} made-up skies for each cause and footing. Misfit on ten numbers. fixed = law's strength as on record; free = a0 free. M = misfit of the best place with outer stars where the gas trend at the edge is gone within one error")
    for ft in A0:
        for q in PLANNED:
            L, M, (z, Ci, e, g) = lines(W, ft, q); P(f"\n{ft}, {q}. A true law leaves over by itself: " + ", ".join(f"{a} {b:+.3f} +- {c:.3f}" for a, b, c in zip(NAMES, z, e))); P("   " + "; ".join(f"{lab}: DO NOT above M = {L[lab][0]:.0f}, DO IT below {min(L[lab]):.0f}" for lab in L))
            for t in CAUSES:
                raw = np.array([v["RISE"][0, J0] for v in W[f"{ft}|{t}|{q}"]]).mean(0) - z; P(f"  {t:10s} edge level {raw[0]:+.3f}, edge gas {raw[1]:+.3f}; law with a loss by gas share {np.median([a['gas']['chi'] for a in M[t]]):.0f}")
                for lab in YES: h = lambda k: np.array([a[lab][k] for a in M[t]]); P(f"       {lab:5s}: best misfit {np.median(h('chi')):5.0f}, without outer stars {np.median(h('none')):5.0f}, M {np.median(h('mend')):5.0f} ({np.percentile(h('mend'), 2.5):.0f} to {np.percentile(h('mend'), 97.5):.0f})" + (f", s {np.median(h('s')):+.2f}" if lab == "free" else "") + "; " + ", ".join(f"{w} {np.mean([word(a, lab, L) == w for a in M[t]]):.0%}" for w in WORDS))
    P(END); open(os.path.join(HERE, "osw1_rules.out"), "w").write("\n".join(OUT) + "\n")
WAYS = {"law's full field equation": dict(shift=True), "last ring out": dict(drop=True), "stars 0.15 dex heavier": dict(stars=.15), "stars 0.15 dex lighter": dict(stars=-.15), "gas 0.15 dex heavier": dict(gas=.15), "star discs from images": dict(img=True), "last ring from 3 disc lengths": dict(long=3.)}
def way(D, stars=0., gas=0., img=False, drop=False, long=0., shift=False):
    D = dict(D, st=D["st"] * 10 ** stars, gs=D["gs"] * 10 ** gas, ms=D["ms"] + stars, mg=D["mg"] + gas); D = S.sub(D, D["last"] >= long * D["Rd"])
    if img: D = S.sub(D, np.isfinite(D["Rdi"])); D = dict(D, st=D["sti"], Rd=D["Rdi"])
    if drop: c = np.bincount(D["id"], minlength=len(D["ms"])); e = np.cumsum(c) - 1; k = np.ones(len(D["r"]), bool); k[e[c > 3]] = False; D = {a: v[k] if a in S.RING else v for a, v in D.items()}; e = np.cumsum(np.bincount(D["id"], minlength=len(D["ms"]))) - 1; D["last"] = D["r"][e]
    return D, shift
def boot(D, a0, foot, shift, n=400, seed=9):
    """scatter of the ten numbers when the discs are drawn again, at k = 0 and the law's strength on record"""
    o = forecast(D, a0, D["shc" if foot == "canonical" else "sha"] if shift else np.zeros(len(D["r"])), frame(D)); N = len(o); rng = np.random.default_rng(seed); W = np.array([np.bincount(rng.integers(0, N, N), minlength=N) for _ in range(n)], float); return features(D, np.repeat(o[None], n, 0), W).std(0)
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "osw1.py", "osw1_size.py", "osw1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    W, D, J = skies(), get(), {}; G_ = groups(D); P("fixed = law's strength as on record; free = a0 free. M = misfit of the best place with outer stars where the gas trend at the edge is gone within one error")
    for ft, a0 in A0.items():
        J[ft] = {}; P(f"\n== {ft}")
        for name, G, sh in [(q, S.sub(D, k), False) for q, k in G_.items()] + [(n, *way(D, **kw)) for n, kw in WAYS.items()]:
            N = nodes(G, a0, ft, sh); L, _, (z, Ci, e, g) = lines(W, ft, name if name in PLANNED else "ALL", boot(G, a0, ft, sh)); a = answer(N, z, Ci, e[1], g); d = N["RISE"][0, J0] - z; w = {lab: word(a, lab, L) for lab in YES} if d[1] < -2 * e[1] else dict.fromkeys(YES, "NO TREND TO EXPLAIN"); J[ft][name] = dict(n=len(G["ms"]), words=w, lines={k: [float(v) for v in L[k]] for k in L}, numbers=dict(zip(NAMES, [[float(p), float(q)] for p, q in zip(d, e)])), **a)
            P(f"  {name:30s} {len(G['ms']):3d} discs: edge level {d[0]:+.3f} +- {e[0]:.3f}, edge gas {d[1]:+.3f} +- {e[1]:.3f}; law with a loss by gas share: misfit {a['gas']['chi']:.0f} (size {a['gas']['size']:.2f})")
            for lab in YES: v = a[lab]; P(f"       {lab:5s}: best misfit {v['chi']:.0f} ({v['shape']} k {v['k']:.2f}" + (f", s {v['s']:+.2f}" if lab == "free" else "") + f"), without outer stars {v['none']:.0f}; M = {v['mend']:.0f} ({v['mshape']} k {v['mk']:.2f}" + (f", s {v['ms']:+.2f}" if lab == "free" else "") + f"); DO NOT above {L[lab][0]:.0f}, DO IT below {min(L[lab]):.0f} -> {w[lab]}")
            if name == "ALL":
                P("       all ten, less what a true law leaves over: " + ", ".join(f"{a_} {p:+.3f} +- {q:.3f}" for a_, p, q in zip(NAMES, d, e)))
                for lab in YES: P(f"       {lab}, shape by shape: best (k, misfit) " + ", ".join(f"{u} {v[1]:.2f}, {v[0]:.0f}" for u, v in a[lab]["best"].items()) + "; trend gone (k, s, M) " + ", ".join(f"{u} " + ("cannot" if v[0] > 1e8 else f"{v[1]:.2f}, {v[2]:+.2f}, {v[0]:.0f}") for u, v in a[lab]["each"].items()))
    for lab, txt in (("fixed", "THE LAW AS IT STANDS"), ("free", "THE LAW'S STRENGTH FREE")):
        m = [J[f]["ALL"]["words"][lab] for f in A0]; w = m[0] if m[0] == m[1] else " / ".join(m); bad = [f"{f}: {k}" for f, u in zip(A0, m) for k, v in J[f].items() if v["words"][lab] not in (u, "CANNOT TELL", "NO TREND TO EXPLAIN")]; J[lab] = dict(word=w, fragile=bad); P(f"\nWORD, {txt}: OUTER STARS {w}" + (", FRAGILE (" + "; ".join(bad) + ")" if bad else ", no row changes it"))
    json.dump(J, open(os.path.join(HERE, "osw1.json"), "w"), indent=1); P(END); open(os.path.join(HERE, "osw1.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    if sys.argv[1] == "plan": plan(int(sys.argv[2]), int(sys.argv[3]))
    if sys.argv[1] == "rules": rules()
    if sys.argv[1] == "run": run()
