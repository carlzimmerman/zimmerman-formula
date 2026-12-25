"""EXS1, the discs: cold charge broken by exploding stars, B = beta x star mass, put beside ordinary matter in the law. Does it describe the edges of 354 discs, and how much of it do they allow?
Each disc weighs its own stars by its inner rings with the law and the broken charge on them; then the law has to forecast its last ring and a ring near 0.7 of the way out. In the right place nothing is left over: no level, no trend with gas share, mass or reach.
python3 -W ignore -B exs1.py plan seed M | rules | run      plan and rules never set a measured speed beside the law
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import exs1_size as E; O, Z, S, L10, A0, EXT, PLACES = E.O, E.Z, E.S, E.L10, E.A0, E.EXT, E.PLACES; import numpy as np; OUT = []
BN = dict(NEAR=(0, .3, .7, 1.5, 3, 6), R5=(0, .2, .5, 1, 2, 4, 8), R10=(0, .2, .5, 1, 2, 4, 8), PUSH=(0, .5, 1.5, 4, 10, 25, 60)); BG = {t: np.r_[0, np.geomspace(.02, BN[t][-1], 80)] for t in PLACES}; NAMES = O.NAMES; PLANNED = O.PLANNED
def P(s=""): print(s, flush=True); OUT.append(s)
def nodes(D, a0, ft, shift=False, W=None, **kw):
    """the ten numbers at every place and amount"""
    fr = O.frame(D); sh = D["shc" if ft == "canonical" else "sha"] if shift else np.zeros(len(D["r"])); F = [O.forecast(D, a0, sh, fr)] + [O.forecast(E.broken(D, t, b, a0, **kw), a0, sh, fr) for t in PLACES for b in BN[t][1:]]; f = O.features(D, np.array(F), W); R, c = {}, 1
    for t in PLACES: n = len(BN[t]) - 1; R[t] = np.concatenate([f[:1], f[c:c + n]]); c += n
    return R
def fine(N, t): u = lambda b: np.log1p(np.asarray(b, float) * 3); return np.stack([np.interp(u(BG[t]), u(BN[t]), v) for v in N[t].T], 1)
def answer(N, z, Ci, g):
    """misfit with no broken charge, with a plain loss by gas share (one free size, 1 = -0.055), with broken charge at each place (one free beta), and with both; most: the largest beta within 4 of the best beside a free loss by gas share, errors stretched so that the best fit is fair"""
    d = N["NEAR"][0] - z; G = g @ Ci @ g; A = float(d @ Ci @ g / G); u = d - A * g; r = dict(gas=dict(chi=float(u @ Ci @ u), size=A), none=float(d @ Ci @ d), each={})
    for t in PLACES:
        q = fine(N, t) - z; x = ((q @ Ci) * q).sum(1); i = int(x.argmin()); B = q @ Ci @ g / G; y = x - B * B * G; j = int(y.argmin()); ok = BG[t][y <= y[j] + 4 * max(y[j] / 8, 1)]; r["each"][t] = dict(chi=float(x[i]), beta=float(BG[t][i]), left=float(q[i, 1]), both=float(y[j]), bb=float(BG[t][j]), size=float(B[j]), most=float(ok.max()), least=float(ok.min()), best_left=float(q[:, 1].max()))
    t = min(PLACES, key=lambda t: r["each"][t]["chi"]); return dict(r, best=t, chi=r["each"][t]["chi"], beta=r["each"][t]["beta"], gain=r["none"] - r["each"][t]["chi"], over=r["each"][t]["chi"] - r["gas"]["chi"])
TRUE = {"NEAR 1": ("NEAR", 1.), "R5 1": ("R5", 1.), "R10 1": ("R10", 1.), "R10 4": ("R10", 4.), "PUSH 2": ("PUSH", 2.), "PUSH 10": ("PUSH", 10.)}; YES = tuple(TRUE); NO = ("GAS", "MOSTER", "BEHROOZI"); CAUSES = ("LAW", "GAS", "FULL", "CURVE", "WEAK", "MOSTER", "BEHROOZI") + YES
def fake(D, t, rng, a0, ft):
    """made-up skies, OSW1's recipe; for broken charge the amount also differs from disc to disc by 0.15 dex"""
    if t not in TRUE: return O.fake(D, t, rng, a0, ft)
    p, b = TRUE[t]; H = E.broken(D, p, (b * 10 ** rng.normal(0, .15, len(D["ms"])))[D["id"]], a0); w = O.Z.heavier; O.Z.heavier = lambda D_, q, k: H
    try: O.TRUE["_"] = ("RISE", 0., 0.); return O.fake(D, "_", rng, a0, ft)
    finally: O.Z.heavier = w; O.TRUE.pop("_")
def plan(seed, M):
    D = O.get(); g = O.groups(D); rng = np.random.default_rng(seed); R = {}
    for ft, a0 in A0.items():
        for t in CAUSES:
            for _ in range(M):
                F = fake(D, t, rng, a0, ft)
                for q in PLANNED: R.setdefault(f"{ft}|{t}|{q}", []).append({u: v.tolist() for u, v in nodes(S.sub(F, g[q]), a0, ft).items()})
    json.dump(R, open(os.path.join(EXT, f"exs1_plan_{seed}.json"), "w"))
def skies():
    W = {}
    for f in sorted(glob.glob(os.path.join(EXT, "exs1_plan_*.json"))):
        for k, v in json.load(open(f)).items(): W.setdefault(k, []).extend([{u: np.array(a) for u, a in q.items()} for q in v])
    return W
def zero(W, ft, q, boot=None):
    a = np.array([v["NEAR"][0] for v in W[f"{ft}|LAW|{q}"]]); K = np.cov(a.T)
    if boot is not None: k = np.maximum(boot / a.std(0), 1.); K = K * np.outer(k, k)
    return a.mean(0), np.linalg.inv(K), np.sqrt(np.diag(K))
KEEP = {}; GAIN = 9.; WORDS = ("DO IT", "DO NOT", "CANNOT TELL")
def lines(W, ft, q, boot=None):
    """hi: 97.5 per cent of skies with broken charge and nothing else have a best misfit below it (the worst of six). lo: 2.5 per cent of skies where something else makes the trend have a best misfit below it (the kindest of three)"""
    if (ft, q) not in KEEP: z, Ci, e = zero(W, ft, q); g = np.array([v["NEAR"][0] for v in W[f"{ft}|GAS|{q}"]]).mean(0) - z; KEEP[ft, q] = z, Ci, e, g, {t: [answer(v, z, Ci, g) for v in W[f"{ft}|{t}|{q}"]] for t in CAUSES}
    z, Ci, e, g, M = KEEP[ft, q]; zb, Cb, eb = (z, Ci, e) if boot is None else zero(W, ft, q, boot); B = M if boot is None else {t: [answer(v, zb, Cb, g) for v in W[f"{ft}|{t}|{q}"]] for t in NO}; h = lambda t, R, k: np.array([a[k] for a in R[t]])
    return (max(np.percentile(h(t, M, "chi"), 97.5) for t in YES), min(np.percentile(h(t, B, "chi"), 2.5) for t in NO)), M, (zb, Cb, eb, g)
def word(a, L): hi, lo = L; return "DO NOT" if a["chi"] > hi and a["over"] > 0 else "DO IT" if a["gain"] >= GAIN and a["chi"] < min(lo, hi) and a["over"] < 0 else "CANNOT TELL"
END = "EXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def rules():
    W = skies(); P(f"{len(W['canonical|LAW|ALL'])} made-up skies for each cause and footing. Misfit on ten numbers. C = best misfit with broken charge (four places, one free beta); G = with a plain loss by gas share (one free size)")
    for ft in A0:
        for q in PLANNED:
            L, M, (z, Ci, e, g) = lines(W, ft, q); P(f"\n{ft}, {q}: DO NOT if C > {L[0]:.0f} and C > G; DO IT if C < {min(L):.0f}, C < G and {GAIN:.0f} better than none. A true law leaves over by itself: " + ", ".join(f"{a} {b:+.3f} +- {c:.3f}" for a, b, c in zip(NAMES, z, e)))
            for t in CAUSES:
                raw = np.array([v["NEAR"][0] for v in W[f"{ft}|{t}|{q}"]]).mean(0) - z; h = lambda k: np.array([a[k] for a in M[t]]); seen = np.array([v["NEAR"][0][1] - z[1] < -2 * e[1] for v in W[f"{ft}|{t}|{q}"]]); w = [word(a, L) for a in M[t]]; g_ = np.array([a["gas"]["chi"] for a in M[t]]); own = TRUE.get(t, ("PUSH",))[0]; mo = np.array([a["each"][own]["most"] for a in M[t]])
                P(f"  {t:9s} edge level {raw[0]:+.3f}, gas {raw[1]:+.3f}, reach {raw[3]:+.3f}, 0.7 gas {raw[5]:+.3f}, stars {raw[7]:+.3f} | none {np.median(h('none')):.0f}, C {np.median(h('chi')):.0f} ({np.percentile(h('chi'), 2.5):.0f} to {np.percentile(h('chi'), 97.5):.0f}), G {np.median(g_):.0f}; most beta at {own} {np.median(mo):.2g} ({np.percentile(mo, 2.5):.2g} to {np.percentile(mo, 97.5):.2g}) | trend seen {seen.mean():.0%}; " + ", ".join(f"{u} {np.mean([v == u for v in w]):.0%}" for u in WORDS) + "; where the trend shows: " + ", ".join(f"{u} {np.mean([v == u for v, s in zip(w, seen) if s] or [0]):.0%}" for u in WORDS))
    P(END); open(os.path.join(HERE, "exs1_rules.out"), "w").write("\n".join(OUT) + "\n")
WAYS = {**O.WAYS, "a0 0.1 dex higher": dict(up=.1), "a0 0.1 dex lower": dict(up=-.1), "broken charge does not fall": dict(kw=dict(fall=False)), "broken charge goes with the listed star mass": dict(kw=dict(listed=True))}
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "exs1.py", "exs1_size.py", "exs1_far.py", "exs1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    W, D, J = skies(), O.get(), {}; P("beta = broken charge over star mass; C = best misfit with broken charge (one free beta), G = with a plain loss by gas share (one free size)")
    for ft, a0 in A0.items():
        J[ft] = {}; P(f"\n== {ft}")
        for name, G, kw in [(q, S.sub(D, k), {}) for q, k in O.groups(D).items()] + [(n, D, k) for n, k in WAYS.items()]:
            k = dict(kw); a_ = a0 * 10 ** k.pop("up", 0.); how = k.pop("kw", {}); G, sh = O.way(G, **k) if k else (G, False); N = nodes(G, a_, ft, sh, **how); L, _, (z, Ci, e, g) = lines(W, ft, name if name in PLANNED else "ALL", O.boot(G, a_, ft, sh)); a = answer(N, z, Ci, g); d = N["NEAR"][0] - z; w = word(a, L) if d[1] < -2 * e[1] else "NO TREND TO EXPLAIN"
            J[ft][name] = dict(n=len(G["ms"]), word=w, lines=[float(v) for v in L], numbers=dict(zip(NAMES, [[float(p), float(q)] for p, q in zip(d, e)])), **a); P(f"  {name:44s} {len(G['ms']):3d} discs: edge level {d[0]:+.3f} +- {e[0]:.3f}, gas {d[1]:+.3f} +- {e[1]:.3f} | none {a['none']:.0f}; broken charge C = {a['chi']:.0f} ({a['best']} beta {a['beta']:.2g}); loss by gas share G = {a['gas']['chi']:.0f} (size {a['gas']['size']:.2f}); lines {L[0]:.0f}, {min(L):.0f} -> {w}")
            if name == "ALL":
                P("       all ten, less what a true law leaves over: " + ", ".join(f"{u} {p:+.3f} +- {q:.3f}" for u, p, q in zip(NAMES, d, e)))
                for t, v in a["each"].items(): P(f"       {t}: best beta {v['beta']:.2g}, misfit {v['chi']:.0f}, gas trend left {v['left']:+.3f} (least trend at any beta {v['best_left']:+.3f}); beside a free loss by gas share beta {v['bb']:.2g} ({v['least']:.2g} to {v['most']:.2g}), size of the loss {v['size']:.2f}, misfit {v['both']:.0f}")
    m = [J[f]["ALL"]["word"] for f in A0]; w = m[0] if m[0] == m[1] else " / ".join(m); bad = [f"{f}: {k} {v['word']}" for f, u in zip(A0, m) for k, v in J[f].items() if v["word"] not in (u, "CANNOT TELL", "NO TREND TO EXPLAIN")]; J["word"] = dict(word=w, fragile=bad); P(f"\nWORD, THE EDGES: BROKEN CHARGE {w}" + (", FRAGILE (" + "; ".join(bad) + ")" if bad else ", no row changes it"))
    json.dump(J, open(os.path.join(HERE, "exs1.json"), "w"), indent=1); P(END); open(os.path.join(HERE, "exs1.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    if sys.argv[1] == "plan": plan(int(sys.argv[2]), int(sys.argv[3]))
    if sys.argv[1] == "rules": rules()
    if sys.argv[1] == "run": run()
