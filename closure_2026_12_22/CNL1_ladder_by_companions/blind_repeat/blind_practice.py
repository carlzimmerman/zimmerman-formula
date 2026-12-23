"""CNL1 blind, step 4: practice skies with the real numbers of pairs (fresh arm, both classes), read and graded exactly as the sky will be. Worlds: ordinary halos; the law planted, each footing. No speed of the sky is read, only the numbers of pairs.
python3 -W ignore -B blind_practice.py [skies per world] -> blind_practice.out/.json. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
from blind_lib import *; import blind_worlds as bw, blind_sky as bs; from blind_words import *
nsk = int(sys.argv[1]) if len(sys.argv) > 1 else 10; OUT = []
def Q(s): print(s, flush=True); OUT.append(s)
back, k = bs.CFG["back"], float(bs.CFG["k"]); tabs = {f: table(f) for f in FT}; Z = bs.sky(); rng = np.random.default_rng(77); GASP = dict(best={"2": bw.GAS0["best"], "1": bw.GAS0["best"]}, upper={"2": bw.GAS0["upper"], "1": bw.GAS0["upper"]})
i, R, v, rg = (Z["f_" + a] for a in ("i", "R", "v", "rg")); want = {cl: np.bincount(rg[(Z["cl"][i] == cl) & (R < 300) & (np.abs(v) < 1500) & ((rg > 0) | Z["far"][i])], minlength=NR) for cl in (2, 1)}; Q(f"pairs wanted per rung: {want}")
def star_formula(S):
    i, R, v = S["p_i"], S["p_R"], np.abs(S["p_v"]); m = 10 ** (S["p_lm"] - S["h_lm"][i]) * (S["p_meas"] & (S["p_lm"] > S["h_lim"][i]) & (R < 300)); n = len(S["N"]); return (np.bincount(i, m * (v < 1000), n) - np.bincount(i, m * ((v > 1500) & (v < 3000)), n) * 2 / 3) / .804
W = {w: {} for w in ("halos",) + FT}
for cl in (2, 1):
    S0 = bw.load(cl)
    for w in W:
        S = S0; M = None
        if w != "halos": vv, M, _, _ = bw.plant(S0, w, cl); S = bw.recount(S0, vv)
        P = bw.build(S, "fresh", back=back, k=k); st = star_formula(S); r = rung(S["N"]); ok = (r > 0) | S["h_far"]; W[w][cl] = (P, st, r, ok, 10 ** S["h_lm"], np.bincount(P.h[(P.R < 300)], minlength=P.nh)); a = [float(st[ok & (r == q)].mean()) for q in range(NR)]
        if M is not None: Q(f"class {cl}, law planted {w}: H by the page's formula {bs.fm(holds(a, WSTAR[w, cl], GASP['best'][str(cl)], GASP['upper'][str(cl)])[0])}; truly held, by pairs {bs.fm(bw.truth(P, M))}")
def sub(X, target):
    P, st, r, ok, mass, npr = X; sel = np.zeros(P.nh, bool)
    for q in range(NR): h = rng.permutation(np.flatnonzero(ok & (r == q))); c = np.cumsum(npr[h]); sel[h[:np.searchsorted(c, target[q]) + 1]] = True
    u = np.flatnonzero(sel); new = np.full(P.nh, -1); new[u] = np.arange(len(u)); a, b = sel[P.h], sel[P.bh]; Y = Pairs(len(u), new[P.h[a]], P.R[a], P.v[a], P.lm[a], P.rg[a], new[P.bh[b]], P.bR[b], P.bl[b], P.blm[b], P.brg[b], k=P.k, win=P.win); return Y, [float(st[sel & (r == q)].mean()) for q in range(NR)], [float(mass[sel & (r == q)].mean()) for q in range(NR)]
J = {}
for w in W:
    for t in range(nsk):
        res = {}
        for cl in (2, 1): P, s, m = sub(W[w][cl], want[cl]); r = measure(P, tabs if w == "halos" else {w: tabs[w]}, 60, seed=t); r.pop("D"); r.update(stars=s, mass=m, arm="fresh"); res[cl] = r
        for cl in res:
            for f in FT:
                if f not in res[cl]["need"]: res[cl]["need"][f] = [None] * NR
        fs = FT if w == "halos" else (w,); G_ = {}
        for f in fs:
            keep = bs.FT; o = grade_one = None
            tmp = {c: {**res[c], "need": {g: res[c]["need"][f] for g in FT}} for c in res}; o = bs.grade(tmp, GASP)[f]; J.setdefault(f"{w}|{f}", []).append([o["word1_2"], o["word2"], o["word3"], o["raw3"][1], o["cor3"][1], o["cor3"][2], o["grades_2"]]); Q(f"{w} read on {f}, sky {t}: {o['word1_2']} | {o['word2']} | {o['word3']} (slope raw {o['raw3'][1]:.2f}, ratio off {o['cor3'][1]:.2f} +- {o['cor3'][2]:.2f}) | need {bs.fm(bs.pick(res[2], f)[0])} | {' '.join(g[:5] for g in o['grades_2'])}")
from collections import Counter
for key, L in J.items(): Q(f"\n{key}: WORD 1 {dict(Counter(x[0] for x in L))} | WORD 2 {dict(Counter(x[1] for x in L))} | WORD 3 {dict(Counter(x[2] for x in L))}; slope raw {np.mean([x[3] for x in L]):.2f} +- {np.std([x[3] for x in L]):.2f}, ratio off {np.mean([x[4] for x in L]):.2f} +- {np.std([x[4] for x in L]):.2f}")
json.dump(J, open(os.path.join(HERE, "blind_practice.json"), "w"), indent=1); open(os.path.join(HERE, "blind_practice.out"), "w").write("\n".join(OUT) + "\n")
