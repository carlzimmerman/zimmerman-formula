"""KTP1 sections 5 to 8. python3 -B ktp1_grade.py checks | method <foot> <mu or none> | grade. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The word follows WGH1: the milder of the published draw and the mean of the twelve others, weakest voting row."""
from ktp1_lib import *; O = X + "/out"; Z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); DD, PP = Z["D"], Z["p"]; MS = (None, 0, .5, .76, .95, 2, 3.5); AL, ER = .876, .127; DN = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); word = ML.word; r3 = slice(0, 3)
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
def S(r, f, m): return np.load(f"{O}/{r}_{f}_{'none' if m is None else m}.npz")
DRAW = None
def kicks(r, f, m): t = f"{O}/{r}_{f}_{'none' if m is None else m}"; return np.array([np.load(x)["s"].mean(0) for x in [t + ".npz"] + [f"{t}@{k}.npz" for k in range(1, 6)] if os.path.exists(x)])
def P(r, f, m):
    """P per ring, mean over kicks of the world over mean over kicks of its twin (amendment A2), and its standard error from the scatter between kicks"""
    a, b = kicks(r, f, m), kicks("main" if r in ("R1", "R2", "mut") else r, "canonical", None)
    if DRAW is not None: a, b = a[DRAW.integers(0, len(a), len(a))], b[DRAW.integers(0, len(b), len(b))]
    p = a.mean(0) / b.mean(0); s = lambda x: x.std(0, ddof=1) / math.sqrt(len(x)) / x.mean(0) if len(x) > 1 else np.full(4, .05); return p, p * np.hypot(s(a), s(b))
def fm(x): return " ".join(f"{v:.2f}" for v in x)
def rep(p, f, al=AL, er=ER, cut=slice(None), rows=("R1", "R2", "R3", "R4", "R5")):
    """score of each voting row for each of the 13 draws; p = function (row) -> P"""
    a, s = .5 * math.log(al), .5 * er / al; g = lambda d, k, q: score(DD[d, k, 0][cut], DD[d, k, 1][cut], np.log(q)[cut], a, s); main = p("main"); R = {r: p(r) for r in rows}; v = np.array([[g(d, k, main) for d in range(5)] + [g(0, k, R[r]) for r in rows] for k in range(13)]); w = v.min(1); n = list(DN) + list(rows); return dict(main=v[0, 0], pub=w[0], row=n[v[0].argmin()], mean=w[1:].mean(), sd=w[1:].std(), k5=int((w[1:] >= 5).sum()), use=min(w[0], w[1:].mean()), all=dict(zip(n, v[0])))
def checks():
    L = []; g = ML.simbase(); A = rows(g); n = S("exact", "canonical", None); q = sky(A, seed=1); B = n["x"]; dx = B[:, :3] - A[:, :3]; dx -= LBOX * np.round(dx / LBOX); dv = np.sqrt(((B[:, 3:6] - A[:, 3:6]) ** 2).sum(1)); dx = np.sqrt((dx ** 2).sum(1)) * A1
    k = np.unique(np.r_[q["a"], q["b"]]); rel = lambda T: (T[q["b"], :3] - T[q["a"], :3], T[q["b"], 3:6] - T[q["a"], 3:6]); r0, v0 = rel(A); r1, v1 = rel(B); w = lambda r: r - LBOX * np.round(r / LBOX); e = np.sqrt(((w(r1) - w(r0)) ** 2).sum(1)) * A1; u = np.sqrt(((v1 - v0) ** 2).sum(1)); ok = np.mean((e < 10) & (u < 10))
    L.append(f"(b) back and forward without slow fall: {ok * 100:.1f} per cent of {len(e)} mock pairs return within 10 kpc and 10 km/s (needed 95); all galaxies: 95 per cent within {np.percentile(dx, 95):.3g} kpc and {np.percentile(dv, 95):.3g} km/s -> {'PASS' if ok >= .95 else 'FAIL'}")
    for m in (0, 2): (a, ea), (b, eb) = P("main", "canonical", m), P("half", "canonical", m); t = np.maximum(.02, 2 * np.hypot(ea, eb)); L.append(f"(c) half the step, mu_K {m}: P {fm(b)} (+- {fm(eb)}) against {fm(a)} (+- {fm(ea)}): largest change {np.abs(a - b).max():.3f}, allowed per ring {fm(t)} -> {'PASS' if np.all(np.abs(a - b) <= t) else 'FAIL'}")
    a = P("main", "canonical", 1000)[0]; L.append(f"(d) mu_K 1000: P {' '.join(f'{x:.3f}' for x in a)} -> {'PASS' if np.abs(a - 1).max() < .02 else 'FAIL'}")
    s = n["s"].mean(0); L.append(f"(e) simulated widths {' '.join(f'{x:.0f}' for x in s)} km/s against MGP1's 182 186 176 171 (+-8 6 6 7) -> {'PASS' if np.all(np.abs(s - [182, 186, 176, 171]) < [8, 6, 6, 7]) else 'FAIL'}")
    for f in FT: a = P("mut", f, 0)[0]; L.append(f"MUTATE {f}, slow fall turned round, mu_K 0: P {fm(a)} -> {'PASS' if a[:2].min() > 1 else 'FAIL'}")
    for m in (0, 2): a = P("main", "canonical", m)[0]; b, eb = P("kick10", "canonical", m); L.append(f"(A1, 4) kick of 10 km/s, mu_K {m}: P {fm(b)} (+- {fm(eb)}) against {fm(a)}: largest change {np.abs(a - b).max():.3f} -> {'no vote' if np.abs(a - b).max() <= .05 else 'VOTES AS WELL'}")
    L.append("speeds without slow fall, km/s, ten seeds: exact return " + " ".join(f"{x:.0f}" for x in s) + "; twin with 1 km/s " + " ".join(f"{x:.0f}" for x in kicks("main", "canonical", None).mean(0)) + "; with 10 km/s " + " ".join(f"{x:.0f}" for x in kicks("kick10", "canonical", None).mean(0)))
    print("\n".join(L)); open(HERE + "/ktp1_checks.out", "w").write("\n".join(L) + "\n")
def pairs(r, f, m, h):
    """pair tables of one half of the box, two seeds of the mock sky from every kick (amendment A2)"""
    t = f"{O}/{r}_{f}_{'none' if m is None else m}"; T = {c: [] for c in ("R", "dv", "l1", "l2")}
    for x in [t + ".npz"] + [f"{t}@{k}.npz" for k in range(1, 6)]:
        if os.path.exists(x):
            z = np.load(x)
            for i in (1, 2): k = z[f"half{i}"] == h; [T[c].append(z[f"{c}{i}"][k]) for c in T]
    return dict({c: np.concatenate(T[c]) for c in T}, W=1000.)
def method(f, m, N=200):
    """section 6: made-up DESI samples from a world whose slow fall is known, scored with MGP1's published p. Kept per sample: published p, main and weakest forecast row, for each mu_K; then ln D, its error, the weight and its error"""
    D = dict(np.load(X + "/desi.npz")); D["W"] = 1000.; nr = np.bincount(np.digitize(D["R"], ML.RG[1:-1]), minlength=4); i = FT.index(f); out = []; ref = []; H = []
    for h in (False, True):
        T = pairs("main", "canonical", None, not h); s, _ = ML.widths(T, ML.weights(T, D)); one = {c: T[c][:len(T["R"]) // len(kicks("main", "canonical", None)) // 2] for c in ("R", "dv", "l1", "l2")}; one["W"] = 1000.; u, _ = ML.widths(one, ML.weights(one, D), nb=100, seed=7); ref.append((s[0], np.log(u[1:]).std(0)))
        T = pairs("main", f if m is not None else "canonical", m, h); w = ML.weights(T, D); H.append((T, w, np.digitize(T["R"], ML.RG[1:-1])))
    for k in range(N):
        rng = np.random.default_rng(5000 + k); T, w, g = H[k % 2]; s0, e0 = ref[k % 2]; j = np.concatenate([rng.choice(np.flatnonzero(g == r), nr[r], p=w[g == r] / w[g == r].sum()) for r in range(4)]); F = dict({c: T[c][j] for c in ("R", "dv", "l1", "l2")}, W=1000.); s, _ = ML.widths(F, nb=40, seed=k); x, e = np.log(s[0] / s0), np.hypot(np.log(s[1:]).std(0), e0); ah = max(rng.normal(1, .127), .3); a, q = .5 * math.log(ah), .5 * .127 / ah; row = []
        for t, mm in enumerate(MS): v = [score(x, e, np.log(PP[i, r, t, 0] / PP[i, r, 0, 0]), a, q) for r in range(4)]; row += [v[0], min(v)]
        out.append(np.r_[row, x, e, a, q])
    np.save(f"{O}/method_{f}_{'none' if m is None else m}.npy", np.array(out)); print("done", f, m)
def lane(a, f, m): p = np.log(P("main", f, m)[0]); return np.array([score(r[14:18], r[18:22], p, r[22], r[23]) for r in a])
def have(r, f, m): return os.path.exists(f"{O}/{r}_{f}_{m}.npz") and os.path.exists(f"{O}/{'main' if r in ('R1', 'R2') else r}_canonical_none.npz")
def grade():
    global DRAW; MUS = lambda f: [m for m in (0, WIN[f], 2, 3.5) if have('main', f, m)]      # amendment A3, point 7: 6.3 and R6 are not run
    L = []; J = {}; a, b = [P(r, "canonical", 0)[0] for r in ("main", "kick10")], [P(r, "canonical", 2)[0] for r in ("main", "kick10")]; K10 = max(np.abs(a[0] - a[1]).max(), np.abs(b[0] - b[1]).max()) > .05; L.append(f"main row with the 10 km/s kick {'votes as well' if K10 else 'has no vote'} (A1, 4)")
    for f in FT:
        i = FT.index(f); W = WIN[f]; L.append(f"== {f}: P per ring (50-100-200-350-500 kpc), with the errors of the main row")
        for m in MUS(f):
            old = f"; replay {fm(PP[i, 0, MS.index(m), 0] / PP[i, 0, 0, 0])}, replay back first {fm(PP[i, 3, MS.index(m), 0] / PP[i, 3, 0, 0])}" if m in MS else ""; p, e = P("main", f, m); L.append(f"mu_K {m}: main {fm(p)} (+- {fm(e)}; {len(kicks('main', f, m))} kicks); against the exact return {fm(kicks('main', f, m).mean(0) / kicks('exact', 'canonical', None)[0])}{old}"); L.append("      " + "; ".join(f"{r} {fm(P(r, f, m)[0])}" for r in ("R1", "R2", "R3", "R4", "R5", "R6", "kick10") if have(r, f, m)))
        for m in MUS(f):
            RW = [r for r in ("R1", "R2", "R3", "R4", "R5") + (("kick10",) if K10 else ()) if have(r, f, m)]; miss = [r for r in ("R1", "R2", "R3", "R4", "R5") if r not in RW]; p = lambda r: P(r, f, m)[0]; g = rep(p, f, rows=RW); t = rep(p, f, cut=r3, rows=RW); o, n = rep(p, f, .73, .15, rows=RW), rep(p, f, 1.20, .23, rows=RW)
            ex = lambda r: kicks("main", f, m).mean(0) / kicks("exact", "canonical", None)[0] if r == "main" else p(r); x = rep(ex, f, rows=RW); q = []; DRAW = np.random.default_rng(3)
            for _ in range(200): c = {r: P(r, f, m)[0] for r in ["main"] + RW}; q.append(rep(c.get, f, rows=RW)["use"])
            DRAW = None; lo, hi = np.percentile(q, [16, 84]); J[f"{f}|{m}"] = dict(g, three=t["use"], old=o["use"], fresh=n["use"], exact=x["use"], lo=lo, hi=hi, missing=miss)
            L.append(f"mu_K {m}: main {g['main']:.2f}; weakest row {g['pub']:.2f} ({g['row']}), other draws {g['mean']:.2f} +- {g['sd']:.2f}, 5 or more in {g['k5']} of 12 -> S {g['use']:.2f} {word(g['use'])}; spread from the kicks {lo:.2f} to {hi:.2f}; without the widest ring {t['use']:.2f}; old sky's weight {o['use']:.2f}, fresh {n['use']:.2f}; against the exact return main {x['main']:.2f}, S {x['use']:.2f}" + (f"; NOT RUN: {' '.join(miss)}" if miss else "")); L.append("      rows: " + ", ".join(f"{k} {v:.2f}" for k, v in g["all"].items()))
        if have("R6", f, 0): L.append("R6, no vote: " + ", ".join(f"mu_K {m} {score(DD[0, 0, 0], DD[0, 0, 1], np.log(P('R6', f, m)[0]), .5 * math.log(AL), .5 * ER / AL):.2f}" for m in MUS(f) if have("R6", f, m)))
        u = lambda m, k="use": J[f"{f}|{m}"][k]; un = []; mt = [m for m in (0, W, 2, 3.5)]
        for m in mt:
            if not os.path.exists(f"{O}/method_{f}_{m}.npy"): L.append(f"method, world with mu_K {m}: NOT RUN"); continue
            a = np.load(f"{O}/method_{f}_{m}.npy"); t = MS.index(m); fa = np.mean(a[:, 2 * t + 1] >= 5) * 100; un.append((m, fa)); L.append(f"method, world with mu_K {m}: the truth scores {np.median(a[:, 2 * t]):.2f} main, {np.median(a[:, 2 * t + 1]):.2f} weakest forecast row; read as ruled out in {fa:.1f} of 100, strained or worse in {np.mean(a[:, 2 * t + 1] >= 3) * 100:.0f}; no slow fall scores {np.median(a[:, 0]):.2f}, 3 or more in {np.mean(a[:, 0] >= 3) * 100:.0f}; with this lane's P the truth scores {np.median(lane(a, f, m)):.2f}, 5 or more in {np.mean(lane(a, f, m) >= 5) * 100:.0f}")
        a = np.load(f"{O}/method_{f}_none.npy"); L.append("method, world without slow fall: " + "; ".join(f"mu_K {m} main {np.median(a[:, 2 * t]):.2f}, 5 or more in {np.mean(a[:, 2 * t] >= 5) * 100:.0f} (weakest {np.mean(a[:, 2 * t + 1] >= 5) * 100:.0f}) of 100, with this lane's P {np.median(lane(a, f, m)):.2f}, {np.mean(lane(a, f, m) >= 5) * 100:.0f}" for m, t in ((m, MS.index(m)) for m in mt if have("main", f, m))))
        unsafe = any(x > 5 for m, x in un if m != 3.5); V = [0, W, 2]
        def wd(k):
            if u(0, k) < 5: return "FLOOR GONE"
            if all(u(m, k) >= 5 for m in V): return "NOT DECIDED, METHOD UNSAFE" if unsafe else "FLOOR STANDS"
            return f"FLOOR LOWERED TO {0 if u(W, k) < 5 else W}"
        w = wd("use"); fr = [n for n, k in (("scatter of the kicks", "lo"), ("scatter of the kicks", "hi"), ("exact return", "exact")) if wd(k) != w]; L.append(f"{f}: method {'UNSAFE' if unsafe else 'safe'}; WORD {w}" + (f" [FRAGILE: {', '.join(sorted(set(fr)))}]" if fr else "") + f"; from the old sky's weight {wd('old')}, from the fresh sky's {wd('fresh')}"); L.append(""); J[f] = w + (" [FRAGILE]" if fr else "")
    print("\n".join(L)); open(HERE + "/ktp1_grade.out", "w").write("\n".join(L) + "\n"); json.dump(J, open(HERE + "/ktp1_grade.json", "w"), indent=0, default=float)
if __name__ == "__main__":
    {"checks": checks, "grade": grade}.get(sys.argv[1], lambda: method(sys.argv[2], None if sys.argv[3] == "none" else float(sys.argv[3]) if "." in sys.argv[3] else int(sys.argv[3])))()
