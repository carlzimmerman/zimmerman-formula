"""LTG1: does the law's missing pull at a disc's edge go with how YOUNG its stars are, as it must if the calm charge has not yet answered to mass that came late?
miss = level of its survey + mass + mass^2 + cx * (gas share) + cc * (whole-disc colour g - r). Late gas: young (blue) discs miss more, so cc is above 0, more at the edge than inside, and cx beside it goes away.
python3 -W ignore -B ltg1.py plan seed M | rules | run      plan and rules never set a measured speed beside the law
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import ltg1_size as Z, ltg1_limit as Q; S, L10, A0, EXT = Z.S, Z.L10, Z.A0, Z.EXT; import numpy as np; OUT = []
EC, DUST, SC = .03, .03, .17        # colour error, dust that goes with tilt (mag), scatter of the rate at one colour (dex)
REDK = .3                           # star masses wrong by colour, dex per mag
CAUSES = {"LAW": 0, "FULL": 0, "CURVE": 0, "GAS": 0, "RED": 0, "BLUE": 0, "ROUGH": 0, "MOSTER": 0, "BEHROOZI": 0, "GASLATE": 1, "STEP1": 1, "STEP2": 2, "STEP3": 2, "STEP4": 2}   # 0 no star age in it; 1 late gas that leaves too little trace in the stars, or makes too little of the trend; 2 late gas that makes the trend and shows in the stars
RU = Z.rule()[0]; LATE = dict(GASLATE=(2, 0.), STEP1=(1, .3), STEP2=(2, .3), STEP3=(3, .3), STEP4=(4, .15))      # T in Gyr; dex by which the rate over star mass is above the one with listed star masses (.3 = the rates' own, lighter star masses)
def P(s=""): print(s, flush=True); OUT.append(s)
def get():
    D = S.get(); C = np.load(os.path.join(EXT, "ltg1_curves.npz")); D.update({k: C[k] for k in ("gr", "d4", "outer", "inner")})
    return S.sub(D, S.sets(D)["ALL"] & np.isfinite(D["gr"]))
def mx(D): m = L10(10 ** D["ms"] + 10 ** D["mg"]); return m, D["mg"] - D["ms"] - S.A.mid(np.clip(m, 8.5, 11.5))
def misses(D, a0, foot, shift=False, drop=False):
    i, r = D["id"], D["r"]; y = L10(np.maximum(D["V"], 1.)) - S.law(np.maximum(D["st"] + D["gs"], 1.), r, a0) - (D["shc" if foot == "canonical" else "sha"] if shift else 0.)
    n = len(D["ms"]); c = np.searchsorted(i, np.arange(n + 1)); e = c[1:] - 1 - (drop & (np.diff(c) > 3)); R = r[e]; I = np.full(n, np.nan)
    for j in range(n):
        q = slice(c[j], e[j] + 1); k = (r[q] >= D["Rd"][j]) & (r[q] <= .5 * R[j])
        if k.any(): I[j] = np.median(y[q][k])
    return y[e], I, e
def read(D, a0, foot, col="gr", W=None, **kw):
    """cx alone, cx beside colour, cc; at the edge, inside, edge less inside, and at the edge beside a free curve in pull"""
    m, x = mx(D); E, I, e = misses(D, a0, foot, **kw); c = D[col]; p = L10(np.maximum(D["st"] + D["gs"], 1.)[e] / D["r"][e] / a0) + 1.2; o = {}
    for lab, y, ex in (("edge", E, None), ("inside", I, None), ("diff", E - I, None), ("beside pull", E, p)):
        k = np.isfinite(y + c) & (abs(y) < .6); X = S.design(m[k], x[k], c[k], D["src"][k], False); X = X if ex is None else np.c_[ex[k], ex[k] ** 2, X]; w = None if W is None else W[k]
        o[lab] = (S.robust(X, y[k], w)[0][-1], *S.robust(np.c_[X, c[k]], y[k], w)[0][-2:])
    return o
rate = lambda D: RU[0] + RU[1] * (D["gr"] - .5) + RU[2] * (D["ms"] - 10)
def fake(D, t, rng, a0, foot):
    """ROUGH: the law with a loss by gas share, and star masses 1.4 times as wrong"""
    if t != "ROUGH": return fake_(D, t, rng, a0, foot)
    keep = S.SM; S.SM = 1.4 * keep
    try: return fake_(D, "GAS", rng, a0, foot)
    finally: S.SM = keep
def fake_(D, t, rng, a0, foot):
    """speeds under one cause, then every listed error, as in DSP1; the true masses, colours and rates are the listed ones, all handed on wrong"""
    N = len(D["ms"]); i, r = D["id"], D["r"]; n = lambda: rng.normal(size=N); u = np.minimum(r / D["last"][i], 1); st, gs = np.maximum(D["st"], 1e-3), D["gs"]; m, x = mx(D); b = S.law(np.maximum(st + gs, 1.), r, a0)
    if t in ("LAW", "FULL", "CURVE", "MOSTER", "BEHROOZI"): F = S.fake(D, t, rng, a0, foot)
    else:
        if t in ("RED", "BLUE"): X = np.c_[np.ones(N), m - 10.3, (m - 10.3) ** 2]; g = D["gr"] - X @ np.linalg.lstsq(X, D["gr"], rcond=None)[0]; d = (REDK if t == "RED" else -REDK) * g; s = S.law(np.maximum(st * 10 ** d[i] + gs, 1.), r, a0) - b
        elif t == "GAS": s = -.055 * (x - np.percentile(x, 5))[i] * u ** 2
        else: T, f = LATE[t]; so, go = Q.step(rate(D) + f + SC * n(), T, 1., 10 ** (D["mg"] - D["ms"])); go = np.full(N, .12) if t == "GASLATE" else go; s = Z.dv(st, gs, r, a0, so[i], go[i])
        F = S.fake(dict(D, shc=s, sha=s), "FULL", rng, a0, foot); F["shc"], F["sha"] = D["shc"], D["sha"]
    dust = DUST * n() * np.clip(L10(1 / np.cos(np.radians(np.minimum(D["inc"], 78)))) / .3, 0, 2.3); F["gr"] = D["gr"] + EC * n() + dust; return F
def sets(D):
    q = S.sets(D); q.pop("distance error under 0.15 or fresh"); return q
def plan(seed, M):
    D = get(); q = sets(D); R = {}; rng = np.random.default_rng(seed)
    for ft, a0 in A0.items():
        for t in CAUSES:
            for _ in range(M):
                F = fake(D, t, rng, a0, ft)
                for s in ("ALL", "NEW", "OLD", "SPARC", "Apertif and WALLABY"):
                    for lab, v in read(S.sub(F, q[s]), a0, ft).items(): R.setdefault(f"{ft}|{t}|{s}|{lab}", []).append(v)
    json.dump(R, open(os.path.join(EXT, f"ltg1_plan_{seed}.json"), "w"))
def skies():
    W = {}
    for f in sorted(glob.glob(os.path.join(EXT, "ltg1_plan_*.json"))):
        for k, v in json.load(open(f)).items(): W.setdefault(k, []).extend(v)
    return W
def tab(W, ft, t, st, lab, j): return np.array(W[f"{ft}|{t}|{st}|{lab}"])[:, j]
KEYS = (("edge", 1), ("edge", 2), ("inside", 1), ("inside", 2))                                  # gas share beside colour and colour beside gas share, at the edge and inside
NUIS = (("LAW", 1.), ("RED", 1.), ("ROUGH", .5), ("MOSTER", .7))                                  # what must not count as late gas: the size of a trend without age, star masses wrong by colour, rougher star masses, ordinary halos
def weights(W, ft, st):
    """one number A from the four slopes: 0 = a gas-share trend with no star age in it, 1 = the full late gas of T = 2 billion years. Best weights against chance and against the four causes in NUIS"""
    v = {t: np.stack([tab(W, ft, t, st, l, j) for l, j in KEYS], 1) for t in CAUSES}; mu = {t: q.mean(0) for t, q in v.items()}; g = mu["GAS"]; C = np.mean([np.cov(v[t].T) for t in ("GAS", "LAW", "MOSTER", "STEP2")], 0) + sum(w * np.outer(mu[t] - g, mu[t] - g) for t, w in NUIS)
    I = np.linalg.inv(C); d = mu["STEP2"] - g; h = I @ d / (d @ I @ d); return h, g, {t: (q - g) @ h for t, q in v.items()}
def number(o, h, g): return float((np.array([o[l][j] for l, j in KEYS]) - g) @ h)
WORDS = ("LATE GAS SHOWS", "CANNOT TELL", "NO LATE GAS SEEN")
def lines(B, er=0.):
    """no-age line: 2.33 spreads above the kindest cause without star age; late line: the lowest 2.5 per cent of skies with late gas (T = 2, 3, 4)"""
    z = {t: (a.mean(), max(a.std(), er)) for t, a in B.items()}; return max(m + 2.33 * s for t, (m, s) in z.items() if CAUSES[t] == 0), min(m - 1.96 * s for t, (m, s) in z.items() if CAUSES[t] == 2)
def word(A, L): return WORDS[0] if A >= max(L) else WORDS[2] if A < min(L) else WORDS[1]
def right(B, L):
    g = lambda ts, w: min(np.mean([word(a, L) == w for a in B[t]]) for t in ts); return g(("STEP2", "STEP3", "STEP4"), WORDS[0]), g(("GAS", "RED", "ROUGH", "MOSTER", "BEHROOZI"), WORDS[2])
def rules():
    W = skies(); D = get(); P(f"{len(D['ms'])} discs with measured curves and a whole-disc colour; {len(W['canonical|LAW|ALL|edge'])} made-up skies for each cause and footing. Slopes in dex of speed: gas share per factor ten (cx), colour per mag (cc; above 0 = redder, older discs faster)")
    for ft in A0:
        for st in ("ALL", "NEW", "Apertif and WALLABY", "OLD", "SPARC"):
            h, g, B = weights(W, ft, st); L = lines(B); a, b = right(B, L); P(f"\n{ft}, {st}, {int(sets(D)[st].sum())} discs: A = 0 none, 1 the full late gas of 2 billion years. No-age line {L[0]:.2f}, late line {L[1]:.2f}; right word: late gas true {a:.0%}, not late {b:.0%}{'' if min(a, b) >= .75 else ' (too weak: no vote)'}")
            P("  weights on (edge: gas, colour; inside: gas, colour) " + " ".join(f"{q:+.2f}" for q in h) + "; zero at " + " ".join(f"{q:+.3f}" for q in g)); f = lambda lab, j: (lambda a: "%+.3f +- %.3f" % (a.mean(), a.std()))(tab(W, ft, t, st, lab, j))
            if st == "ALL": P("  %-9s | %-13s | %-50s | %-33s | %-33s | %s" % ("cause", "A", "EDGE: cx alone, cx beside colour, cc", "INSIDE: cx, cc", "EDGE LESS INSIDE: cx, cc", "edge beside a free curve in pull: cx, cc"))
            for t in CAUSES:
                if st == "ALL": P("  %-9s | %+.2f +- %.2f | %s, %s, %s | %s, %s | %s, %s | %s, %s" % (t, B[t].mean(), B[t].std(), f("edge", 0), f("edge", 1), f("edge", 2), f("inside", 1), f("inside", 2), f("diff", 1), f("diff", 2), f("beside pull", 1), f("beside pull", 2)))
            if st != "ALL": P("  A: " + ", ".join("%s %+.2f +- %.2f" % (t, B[t].mean(), B[t].std()) for t in CAUSES))
    P(END); open(os.path.join(HERE, "ltg1_rules.out"), "w").write("\n".join(OUT) + "\n")
WAYS = {"law's full field equation": dict(shift=True), "last ring out": dict(drop=True), "stars 0.15 dex heavier": dict(stars=.15), "stars 0.15 dex lighter": dict(stars=-.15), "gas 0.15 dex heavier": dict(gas=.15), "red stars heavier, 0.3 dex per mag": dict(red=.3), "red stars lighter, 0.3 dex per mag": dict(red=-.3), "last ring from 2 disc lengths": dict(long=2.)}
def way(D, stars=0., gas=0., red=0., long=0., **kw):
    s = stars + red * (D["gr"] - np.median(D["gr"])); G = dict(D, st=D["st"] * 10 ** s[D["id"]], gs=D["gs"] * 10 ** gas, ms=D["ms"] + s, mg=D["mg"] + gas); return S.sub(G, G["last"] >= long * G["Rd"]), kw
def boot(D, a0, foot, h, g, n=400, seed=9, **kw):
    """errors by drawing the discs again: of every slope, and of A"""
    rng = np.random.default_rng(seed); N = len(D["ms"]); o = [read(D, a0, foot, W=np.bincount(rng.integers(0, N, N), minlength=N).astype(float), **kw) for _ in range(n)]; return {k: np.std([q[k] for q in o], 0) for k in o[0]}, float(np.std([number(q, h, g) for q in o]))
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "ltg1.py", "ltg1_store.py", "ltg1_size.py", "ltg1_limit.py", "ltg1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    W, D, J = skies(), get(), {}; Q_ = sets(D); f3 = lambda c, e: " / ".join(f"{a:+.3f} +- {b:.3f}" for a, b in zip(c, e))
    for ft, a0 in A0.items():
        J[ft] = {}; P(f"== {ft}: A = 0 none, 1 the full late gas of 2 billion years; then gas share alone / gas share beside colour / colour beside gas share (dex of speed per factor ten; per mag)")
        jobs = [(q, S.sub(D, k), {}, q if f"{ft}|LAW|{q}|edge" in W else "ALL") for q, k in Q_.items()] + [(name, *way(D, **kw), "ALL") for name, kw in WAYS.items()]
        for name, G, kr, b in jobs:
            h, g, B = weights(W, ft, b); o = read(G, a0, ft, **kr); e, eA = boot(G, a0, ft, h, g, **kr); A = number(o, h, g); L = lines(B, eA); w = word(A, L); V = min(right(B, L)) >= .75; J[ft][name] = dict(A=A, eA=eA, n=len(G["ms"]), word=w, vote=bool(V), lines=[float(z) for z in L], **{k: [[float(z) for z in o[k]], [float(z) for z in e[k]]] for k in o})
            P(f"   {name:36s} {len(G['ms']):3d} discs  A = {A:+.2f} +- {eA:.2f} (no age above {L[0]:.2f}, late from {L[1]:.2f}) -> {w}{'' if V else ' (no vote)'}")
            for k in ("edge", "inside", "diff", "beside pull") if name == "ALL" else ("edge", "inside"): P(f"        {k:12s} {f3(o[k], e[k])}")
    a = [J[f]["ALL"] for f in A0]; main_ = [t["word"] for t in a]; w = "NO TREND TO EXPLAIN" if any(t["edge"][0][0] + 2 * t["edge"][1][0] > 0 for t in a) else main_[0] if main_[0] == main_[1] else " / ".join(main_)
    bad = [f"{f}: {k}" for f, m in zip(A0, main_) for k, v in J[f].items() if v["vote"] and v["word"] not in (m, "CANNOT TELL")]; P(f"WORD OF THE MEASURED CURVES: {w}{', FRAGILE (' + '; '.join(bad) + ')' if bad else ', no voting row changes it'}"); J["word"], J["fragile"] = w, bad; json.dump(J, open(os.path.join(HERE, "ltg1.json"), "w"), indent=1); P(END); open(os.path.join(HERE, "ltg1.out"), "w").write("\n".join(OUT) + "\n")
END = "LTG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
if __name__ == "__main__":
    if sys.argv[1] == "plan": plan(int(sys.argv[2]), int(sys.argv[3]))
    if sys.argv[1] == "rules": rules()
    if sys.argv[1] == "run": run()
