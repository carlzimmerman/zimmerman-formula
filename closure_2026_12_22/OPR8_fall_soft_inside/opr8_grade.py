"""OPR8 step 5: the pairs graded with WGH1's score (criteria sections 4 and 6). python3 -B opr8_grade.py -> opr8_grade.out, .json. Same ratios D, same 13 draws, same rows as wgh1_score.py; footings never pooled."""
import os, sys, json, math, numpy as np; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR8_SCRATCH"]; X = os.path.join(HERE, "..", "..", "_external_data", "wgh1", "score.npz"); FT = ("canonical", "alt"); L = []; J = {}
def P(s): L.append(s); print(s)
z = np.load(X); D, p0 = z["D"], z["p"]; B = np.load(SC + "/blind/wgh1_scoreb.npz"); DB, pB = B["D"].copy(), B["p"]; DB[:, 0] = np.log(DB[:, 0]); al, er = .876, .127; a, s = .5 * math.log(al), .5 * er / al; R = ["main", "held 3", "lag 0.5 Gyr", "back first", "halos times alpha"]; DR = ["main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"]; word = lambda x: "RULED OUT" if x >= 5 else "STRAINED" if x >= 3 else "ALLOWED"; ld = lambda n: np.load(f"{SC}/pairs/{n}.npy"); has = lambda n: os.path.exists(f"{SC}/pairs/{n}.npy")
def score(x, e, lp): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
base = lambda f, r: ld("none_alpha") if r == R[4] else p0[FT.index(f), R.index(r), 0]
def data(lp, sl=slice(None)): return np.array([[score(D[r, k, 0][sl], D[r, k, 1][sl], lp[k][sl]) for r in range(5)] for k in range(13)])
mild = lambda v: min(v[0].min(), v[1:].min(1).mean())
def three(f, get, sl=slice(None)):
    lp = {r: np.log(get(r) / base(f, r)) for r in R}; v = np.c_[data(lp["main"], sl), np.array([[score(D[0, k, 0][sl], D[0, k, 1][sl], lp[r][k][sl]) for r in R[1:]] for k in range(13)])]; return v, np.exp(lp["main"][0]), (DR + R[1:])[int(v[0].argmin())]
i_ = {2: 5, 3.5: 6}; v = [score(D[0, k, 0], D[0, k, 1], np.zeros(4)) for k in range(13)]; P(f"no slow fall: main {v[0]:.2f}, mean of twelve {np.mean(v[1:]):.2f}"); J["none"] = [v[0], float(np.mean(v[1:]))]
o = json.load(open(HERE + "/../WGH1_weighed_pairs/wgh1_score_main.json"))
for f in FT:
    for m in (2, 3.5): v = np.array([[score(D[r, k, 0], D[r, k, 1], np.log(p0[FT.index(f), 0, i_[m], k] / p0[FT.index(f), 0, 0, k])) for r in range(5)] + [score(D[0, k, 0], D[0, k, 1], np.log(p0[FT.index(f), q, i_[m], k] / p0[FT.index(f), q, 0, k])) for q in (1, 2, 3)] for k in range(13)]); w = o[f"{f}|{m}"]; P(f"known answer, one stiffness {m} {f}: main {v[0,0]:.2f} (WGH1 {w['main']:.2f}); weakest published {v[0].min():.2f} (WGH1 {w['pub']:.2f}, its extra row left out)")
for j, (f, m, w) in enumerate((("canonical", 2, "5.73, 5.31"), ("canonical", 3.5, "4.99, 4.61"), ("alt", 2, "5.84, 5.40"), ("alt", 3.5, "5.06, 4.68"))): q = pB[(4, 5, 10, 11)[j]]; u = [score(DB[k, 0], DB[k, 1], np.log(q[0])) for k in range(len(DB))] + [score(DB[0, 0], DB[0, 1], np.log(q[k])) for k in (1, 2)]; P(f"known answer, blind program, one stiffness {m} {f}: main {u[0]:.2f}, weakest {min(u):.2f} (wgh1_scoreb_main.out: {w})")
for f in FT:
    for m in (6.3, 10, 16):
        if has(f"one_{f}_{m}"): v = data(np.log(ld(f"one_{f}_{m}") / base(f, "main"))); P(f"[{f}] one stiffness everywhere {m}, for comparison: main {v[0,0]:.2f}, weakest data row {mild(v):.2f}")
for f in FT:
    lp = np.log(ld(f"inf_{f}") / base(f, "main")); v = data(lp); P(f"\n[{f}] mu_out infinity: the term holds no halo, no push -> as no slow fall. Halos put in by rule 6, links only where they touch: p " + " ".join(f"{x:.2f}" for x in np.exp(lp[0])) + f"; main {v[0,0]:.2f}, weakest data row {mild(v):.2f} {word(mild(v))}"); J[f"{f}|inf"] = [v[0, 0], mild(v)]
    for t in (.8, .5, .95):
        for m in (2, 3.5, 6.3, 10, 16):
            n = f"{f}_{t:g}_{m}"
            if not has(f"soft_{n}_{R[4]}"): continue
            v, p, row = three(f, lambda r: ld(f"soft_{n}_{r}")); bl = {}
            if has(f"b_{n}_held 3"):
                pb = {r: np.log(ld(f"b_{n}_{r}")) for r in ("main", "back first", "held 3")}; bl = {str(k): score(DB[j, 0], DB[j, 1], pb["main"]) for j, k in enumerate(B["rows"])}; bl.update({r: score(DB[0, 0], DB[0, 1], pb[r]) for r in ("back first", "held 3")}); q = f"b_{n}_{R[4]}"; bl.update({R[4]: score(DB[0, 0], DB[0, 1], np.log(ld(q)))} if has(q) else {})
            pub, mean, bw = v[0].min(), v[1:].min(1).mean(), min(bl.values()) if bl else np.nan; S = np.nanmin([pub, mean, bw]); ex = []
            for k in ("none", "full", "held"): ex.append(mild(data(np.log(ld(f"{k}_{n}") / base(f, "main")))) if has(f"{k}_{n}") else np.nan)
            dm = mild(v[:, :5]); br = min(bl, key=bl.get) if bl else ''; S_ = [pub, mean, bw]; who = ('published draw, ' + row, 'mean of twelve', 'blind, ' + br)[int(np.nanargmin(S_))]; fr = [c for c in (3, 5) if word(min(ex[:2] + [S])) != word(max(ex[:2] + [S])) and min(ex[:2] + [S]) < c <= max(ex[:2] + [S])]; spr = [c for c in (3, 5) if min(S_) < c <= max(S_)]; ne = any(min(ex[:2]) < c <= max(ex[:2]) for c in (3, 5)) and abs(ex[0] - ex[1]) > 1; r3 = three(f, lambda r: ld(f"soft_{n}_{r}"), slice(1, 4))[0]; w = "NOT EVALUABLE" if ne else word(S); J[f"{f}|{t:g}|{m}"] = dict(score=float(S), word=w, main=float(v[0, 0]), blind=float(bw), blindmain=float(bl.get("main", np.nan)), p=p.tolist(), decided_by=who, pub=float(pub), twelve=float(mean), data_rows=float(dm), fragile_overlap=fr, programs_straddle=spr, none=ex[0], full=ex[1], held=ex[2])
            P(f"[{f}] theta {t:g} mu_out {m:4g}: p " + " ".join(f"{x:.2f}" for x in p) + f"; main {v[0,0]:.2f}; weakest: published {pub:.2f} ({row}), twelve {mean:.2f} +- {v[1:].min(1).std():.2f}, blind {bw:.2f} ({br}; main {bl.get('main', np.nan):.2f}) -> {S:.2f} {w}{' [FRAGILE: overlap, line ' + str(fr) + ']' if fr else ''}{' [programs on both sides of ' + str(spr) + ']' if spr else ''} | data rows alone {dm:.2f}; overlapping pairs no push {ex[0]:.2f}, full push {ex[1]:.2f}; only held charge pushes {ex[2]:.2f}; without the nearest ring {mild(r3):.2f}")
G = (2, 3.5, 6.3, 10); P("")
for f in FT:
    for t in (.5, .8, .95):
        k = [J.get(f"{f}|{t:g}|{m}") for m in G + (16,)]
        if all(k): P(f"WORDS [{f}] theta {t:g}: " + ", ".join(f"{m:g} {x['word']} {x['score']:.2f}" for m, x in zip(G + (16,), k)))
    k = {m: [(J[f"{f}|{t:g}|{m}"]["score"], t) for t in (.5, .8, .95) if f"{f}|{t:g}|{m}" in J] for m in G + (16,)}; P(f"MILDEST THETA [{f}], cell by cell: " + "; ".join(f"{m:g}: {min(x)[0]:.2f} at theta {min(x)[1]:g}, {J[f'{f}|{min(x)[1]:g}|{m}']['word']} (decided by {J[f'{f}|{min(x)[1]:g}|{m}']['decided_by']})" for m, x in k.items() if x))
for f in FT:
    if has(f"sab_{f}_0.8_3.5"):
        for m in (2, 3.5): v = data(np.log(ld(f"sab_{f}_0.8_{m}") / base(f, "main"))); u = data(np.log(ld(f"soft_{f}_0.8_{m}_main") / base(f, "main"))); P(f"SABOTAGE [{f}] theta 0.8 mu_out {m}: push turned round, weakest data row {mild(v):.2f} {word(mild(v))} against {mild(u):.2f} {word(mild(u))}")
json.dump(J, open(HERE + "/opr8_grade.json", "w"), indent=0, default=float); open(HERE + "/opr8_grade.out", "w").write("\n".join(L) + "\n")
