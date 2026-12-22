"""KTP1 sections 5 to 8. python3 -B ktp1_grade.py checks | method <foot> <mu or none> | grade. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The word follows WGH1: the milder of the published draw and the mean of the twelve others, weakest voting row."""
from ktp1_lib import *; O = X + "/out"; Z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); DD, PP = Z["D"], Z["p"]; MS = (None, 0, .5, .76, .95, 2, 3.5); AL, ER = .876, .127; DN = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); word = ML.word; r3 = slice(0, 3)
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
def S(r, f, m): return np.load(f"{O}/{r}_{f}_{'none' if m is None else m}.npz")
def P(r, f, m):
    """P per ring, mean of ten seeds, and the standard error of that mean"""
    n = S("main" if r in ("R1", "R2", "mut") else r, "canonical", None)["s"]; q = S(r, f, m)["s"] / n; return q.mean(0), q.std(0, ddof=1) / math.sqrt(len(q))
def fm(x): return " ".join(f"{v:.2f}" for v in x)
def rep(p, f, al=AL, er=ER, cut=slice(None), rows=("R1", "R2", "R3", "R4", "R5")):
    """score of each voting row for each of the 13 draws; p = function (row) -> P"""
    a, s = .5 * math.log(al), .5 * er / al; g = lambda d, k, q: score(DD[d, k, 0][cut], DD[d, k, 1][cut], np.log(q)[cut], a, s); main = p("main"); R = {r: p(r) for r in rows}; v = np.array([[g(d, k, main) for d in range(5)] + [g(0, k, R[r]) for r in rows] for k in range(13)]); w = v.min(1); n = list(DN) + list(rows); return dict(main=v[0, 0], pub=w[0], row=n[v[0].argmin()], mean=w[1:].mean(), sd=w[1:].std(), k5=int((w[1:] >= 5).sum()), use=min(w[0], w[1:].mean()), all=dict(zip(n, v[0])))
def checks():
    L = []; g = ML.simbase(); A = rows(g); n = S("exact", "canonical", None); q = sky(A, seed=1); B = n["x"]; dx = B[:, :3] - A[:, :3]; dx -= LBOX * np.round(dx / LBOX); dv = np.sqrt(((B[:, 3:6] - A[:, 3:6]) ** 2).sum(1)); dx = np.sqrt((dx ** 2).sum(1)) * A1
    k = np.unique(np.r_[q["a"], q["b"]]); rel = lambda T: (T[q["b"], :3] - T[q["a"], :3], T[q["b"], 3:6] - T[q["a"], 3:6]); r0, v0 = rel(A); r1, v1 = rel(B); w = lambda r: r - LBOX * np.round(r / LBOX); e = np.sqrt(((w(r1) - w(r0)) ** 2).sum(1)) * A1; u = np.sqrt(((v1 - v0) ** 2).sum(1)); ok = np.mean((e < 10) & (u < 10))
    L.append(f"(b) back and forward without slow fall: {ok * 100:.1f} per cent of {len(e)} mock pairs return within 10 kpc and 10 km/s (needed 95); all galaxies: 95 per cent within {np.percentile(dx, 95):.3g} kpc and {np.percentile(dv, 95):.3g} km/s -> {'PASS' if ok >= .95 else 'FAIL'}")
    for m in (0, 2): a = P("main", "canonical", m)[0]; b = (S("half", "canonical", m)["s"] / S("half", "canonical", None)["s"]).mean(0); L.append(f"(c) half the step, mu_K {m}: P {fm(b)} against {fm(a)}: largest change {np.abs(a - b).max():.3f} (needed below 0.02) -> {'PASS' if np.abs(a - b).max() < .02 else 'FAIL'}")
    a = P("main", "canonical", 1000)[0]; L.append(f"(d) mu_K 1000: P {' '.join(f'{x:.3f}' for x in a)} -> {'PASS' if np.abs(a - 1).max() < .02 else 'FAIL'}")
    s = n["s"].mean(0); L.append(f"(e) simulated widths {' '.join(f'{x:.0f}' for x in s)} km/s against MGP1's 182 186 176 171 (+-8 6 6 7) -> {'PASS' if np.all(np.abs(s - [182, 186, 176, 171]) < [8, 6, 6, 7]) else 'FAIL'}")
    for f in FT: a = P("mut", f, 0)[0]; L.append(f"MUTATE {f}, slow fall turned round, mu_K 0: P {fm(a)} -> {'PASS' if a[:2].min() > 1 else 'FAIL'}")
    for m in (0, 2): a = P("main", "canonical", m)[0]; b = (S("kick10", "canonical", m)["s"] / S("kick10", "canonical", None)["s"]).mean(0); L.append(f"(A1, 4) kick of 10 km/s, mu_K {m}: P {fm(b)} against {fm(a)}: largest change {np.abs(a - b).max():.3f} -> {'no vote' if np.abs(a - b).max() <= .05 else 'VOTES AS WELL'}")
    L.append("speeds without slow fall, km/s, ten seeds: exact return " + " ".join(f"{x:.0f}" for x in s) + "; twin with 1 km/s " + " ".join(f"{x:.0f}" for x in S("main", "canonical", None)["s"].mean(0)) + "; with 10 km/s " + " ".join(f"{x:.0f}" for x in S("kick10", "canonical", None)["s"].mean(0)))
    print("\n".join(L)); open(HERE + "/ktp1_checks.out", "w").write("\n".join(L) + "\n")
def pairs(z, h):
    k = np.concatenate([z[f"half{i}"] == h for i in (1, 2)]); return dict({c: np.concatenate([z[f"{c}{i}"] for i in (1, 2)])[k] for c in ("R", "dv", "l1", "l2")}, W=1000.)
def method(f, m, N=200):
    """section 6: made-up DESI samples from a world whose slow fall is known, scored with MGP1's published p"""
    D = dict(np.load(X + "/desi.npz")); D["W"] = 1000.; nr = np.bincount(np.digitize(D["R"], ML.RG[1:-1]), minlength=4); W = S("main", f if m is not None else "canonical", m); Z0 = S("main", "canonical", None); i = FT.index(f); out = []; ref = []
    for h in (False, True): T = pairs(Z0, not h); s, _ = ML.widths(T, ML.weights(T, D), nb=200, seed=7); ref.append((s[0], np.log(s[1:]).std(0)))
    H = []
    for h in (False, True): T = pairs(W, h); w = ML.weights(T, D); H.append((T, w, np.digitize(T["R"], ML.RG[1:-1])))
    for k in range(N):
        rng = np.random.default_rng(5000 + k); T, w, g = H[k % 2]; s0, e0 = ref[k % 2]; j = np.concatenate([rng.choice(np.flatnonzero(g == r), nr[r], p=w[g == r] / w[g == r].sum()) for r in range(4)]); F = dict({c: T[c][j] for c in ("R", "dv", "l1", "l2")}, W=1000.); s, _ = ML.widths(F, nb=40, seed=k); x, e = np.log(s[0] / s0), np.hypot(np.log(s[1:]).std(0), e0); ah = max(rng.normal(1, .127), .3); a, q = .5 * math.log(ah), .5 * .127 / ah; row = []
        for t, mm in enumerate(MS): lp = [np.log(PP[i, r, t, 0] / PP[i, r, 0, 0]) for r in range(4)]; v = [score(x, e, y, a, q) for y in lp]; row += [v[0], min(v)]
        out.append(row + [score(x, e, np.log(P("main", f, mm)[0]), a, q) for mm in (0, WIN[f], 2, 3.5)])
    np.save(f"{O}/method_{f}_{'none' if m is None else m}.npy", np.array(out)); print("done", f, m)
def grade():
    L = []; J = {}
    for f in FT:
        L.append(f"== {f}: P per ring (50-100-200-350-500 kpc), mean of ten seeds, largest error of the mean {max(P('main', f, m)[1].max() for m in MUS(f)):.3f}")
        for m in MUS(f):
            i = FT.index(f); old = f"; replay {fm(PP[i, 0, MS.index(m), 0] / PP[i, 0, 0, 0])}, replay back first {fm(PP[i, 3, MS.index(m), 0] / PP[i, 3, 0, 0])}" if m in MS else ""; L.append(f"mu_K {m}: main {fm(P('main', f, m)[0])}{old}"); L.append("      " + "; ".join(f"{r} {fm(P(r, f, m)[0])}" for r in ("R1", "R2", "R3", "R4", "R5", "R6")))
        for m in MUS(f):
            p = lambda r: P(r, f, m)[0]; g = rep(p, f); t = rep(p, f, cut=r3); o, n = rep(p, f, .73, .15), rep(p, f, 1.20, .23); J[f"{f}|{m}"] = {k: v for k, v in g.items()}; J[f"{f}|{m}"].update(three=t["use"], old=o["use"], fresh=n["use"], R6=float(score(DD[0, 0, 0], DD[0, 0, 1], np.log(P("R6", f, m)[0]), .5 * math.log(AL), .5 * ER / AL)))
            ex = lambda r: (S("main", f, m)["s"] / S("exact", "canonical", None)["s"]).mean(0) if r == "main" else p(r); J[f"{f}|{m}"]["exact"] = rep(ex, f)["use"]; L.append(f"mu_K {m}: main {g['main']:.2f}; weakest row {g['pub']:.2f} ({g['row']}), other draws {g['mean']:.2f} +- {g['sd']:.2f}, 5 or more in {g['k5']} of 12 -> {word(g['use'])}; without the widest ring {t['use']:.2f}; R6 {J[f'{f}|{m}']['R6']:.2f}; old sky's weight {o['use']:.2f}, fresh {n['use']:.2f}; against the exact return P {fm(ex('main'))}, S {J[f'{f}|{m}']['exact']:.2f}"); L.append("      rows: " + ", ".join(f"{k} {v:.2f}" for k, v in g["all"].items()))
        u = lambda m, k="use": J[f"{f}|{m}"][k]; un = []
        for m in (0, WIN[f], 2, 3.5): a = np.load(f"{O}/method_{f}_{m}.npy"); t = MS.index(m); fa = np.mean(a[:, 2 * t + 1] >= 5) * 100; un.append((m, fa)); L.append(f"method, world with mu_K {m}: the truth scores {np.median(a[:, 2 * t]):.2f} main, {np.median(a[:, 2 * t + 1]):.2f} weakest forecast row; read as ruled out in {fa:.1f} of 100; strained or worse in {np.mean(a[:, 2 * t + 1] >= 3) * 100:.0f}; no slow fall scores {np.median(a[:, 0]):.2f}, 3 or more in {np.mean(a[:, 0] >= 3) * 100:.0f}; with this lane's P the truth scores {np.median(a[:, 14 + (0, WIN[f], 2, 3.5).index(m)]):.2f}")
        a = np.load(f"{O}/method_{f}_none.npy"); L.append("method, world without slow fall: " + "; ".join(f"mu_K {m} main {np.median(a[:, 2 * t]):.2f}, 5 or more in {np.mean(a[:, 2 * t] >= 5) * 100:.0f} (weakest {np.mean(a[:, 2 * t + 1] >= 5) * 100:.0f}) of 100, with this lane's P {np.median(a[:, 14 + q]):.2f}, {np.mean(a[:, 14 + q] >= 5) * 100:.0f}" for q, (m, t) in enumerate((m, MS.index(m)) for m in (0, WIN[f], 2, 3.5))))
        unsafe = any(x > 5 for m, x in un if m != 3.5); ok = [m for m in (0, WIN[f], 2) if u(m) >= 5]; w = "FLOOR GONE" if u(0) < 5 else "FLOOR STANDS" if len(ok) == 3 and not unsafe else "FLOOR STANDS IN VALUE, METHOD UNSAFE" if len(ok) == 3 else f"FLOOR LOWERED TO {0 if u(WIN[f]) < 5 else WIN[f]}"; L.append(f"{f}: method {'UNSAFE' if unsafe else 'safe'}; WORD {w}"); L.append("")
        J[f] = w
    print("\n".join(L)); open(HERE + "/ktp1_grade.out", "w").write("\n".join(L) + "\n"); json.dump(J, open(HERE + "/ktp1_grade.json", "w"), indent=0, default=float)
if __name__ == "__main__":
    {"checks": checks, "grade": grade}.get(sys.argv[1], lambda: method(sys.argv[2], None if sys.argv[3] == "none" else float(sys.argv[3]) if "." in sys.argv[3] else int(sys.argv[3])))()
