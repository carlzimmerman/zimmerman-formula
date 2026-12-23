"""OPR8B known answers of the pairs, before any graded number: one stiffness everywhere (WGH1's rows) and a clock stiff everywhere. python3 -B fall_known.py -> fall_known.out. Lines from PLAN.md section 3: 0.05 per ring, 0.35 in score, 0.005 for the plain fall. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, json, math; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR8B_SCRATCH"]; z = np.load(os.path.dirname(os.path.dirname(HERE)) + "/_external_data/wgh1/score.npz"); D = z["D"]; OUT = []; bad = 0
def P(s): print(s, flush=True); OUT.append(s)
def ck(ok, s): global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
def score(x, e, lp): v = np.r_[e ** 2 + .05 ** 2, (.5 * .127 / .876) ** 2]; y = np.r_[x - lp, .5 * math.log(.876)]; A = (y / v).sum() / (1 / v).sum(); return math.sqrt((((y - A) ** 2) / v).sum())
STORED = {("canonical", 0.): (6.22, 6.59, 6.40), ("canonical", 2.): (5.18, 5.53, 5.31), ("canonical", 3.5): (4.37, 4.54, 4.61), ("alt", 0.): (6.57, 6.92, 6.66), ("alt", 2.): (5.36, 5.59, 5.40), ("alt", 3.5): (4.48, 4.66, 4.68)}      # WGH1: weakest, published draw / mean of twelve / blind program
T3 = {f: json.load(open(f"{SC}/third_{s}.json")) for f, s in (("canonical", "can"), ("alt", "alt")) if os.path.exists(f"{SC}/third_{s}.json")}; D3 = np.load(SC + "/third_data.npz")["D"] if os.path.exists(SC + "/third_data.npz") else None
for i, f in enumerate(("canonical", "alt")):
    p = {k: np.array(v) for k, v in json.load(open(f"{SC}/p_{f}_0.json")).items()}; B = lambda r: p["none|back" if r == "back" else "none|alpha" if r == "alpha" else "none|main"]
    for t, m in ((1, 0.), (5, 2.), (6, 3.5)):
        w, ws = 0, 0
        for r, n in enumerate(("main", "held 3", "lag", "back")): a = (p[f"const|{m}|{n}"] / B(n)).mean(0); b = (z["p"][i, r, t] / z["p"][i, r, 0]).mean(0); w = max(w, np.abs(a - b).max()); P(f"   {f} stiffness {m:g} {n:7s}: p mine {a.round(3).tolist()} stored {b.round(3).tolist()}")
        ck(w < .05, f"{f} stiffness {m:g}: forecasts, largest difference {w:.3f} (line 0.05)")
        g = lambda n, k: np.log(p[f"const|{m}|{n}"][k] / B(n)[k]); S = np.array([[score(*D[q, k], g("main", k)) for q in range(5)] + [score(*D[0, k], g(n, k)) for n in ("held 3", "lag", "back", "alpha")] for k in range(13)]).min(1); v = [S[0], S[1:].mean()]
        if f in T3 and f"const|{m}|alpha" in T3[f]: q = {k: np.array(x) for k, x in T3[f].items()}; h = lambda n: np.log(q[f"const|{m}|{n}"] / q["none|" + (n if n in ("back", "alpha") else "main")]); v.append(min([score(np.log(x[0]), x[1], h("main")) for x in D3] + [score(np.log(D3[0][0]), D3[0][1], h(n)) for n in ("back", "held 3", "alpha")]))
        d = max(abs(x - y) for x, y in zip(v, STORED[f, m])); ck(d < .35, f"{f} stiffness {m:g}: weakest score, published draw / twelve / blind program: mine {' / '.join(f'{x:.2f}' for x in v)}, stored {STORED[f, m]}; largest difference {d:.2f} (line 0.35)")
        A, B2 = (np.array([[score(*D[q, 0], x) for q in range(5)] for x in L]).min(1) for L in (np.log(p[f"const|{m}|main"] / B("main")), np.log(z["p"][i, 0, t] / z["p"][i, 0, 0]))); P(f"        the published draw's data with all 13 sets of directions: mine {A.mean():.2f} +- {A.std():.2f}, stored {B2.mean():.2f} +- {B2.std():.2f} (the stored published set alone: {B2[0]:.2f})")
    a = np.abs(p["key|0.8|1000.0|main"] / p["none|main"] - 1).max(); ck(a < .005, f"{f} stiff everywhere (1000 per Mpc): the plain fall, largest difference {a:.5f} (line 0.005)")
P("ALL PASS" if not bad else f"{bad} FAIL"); open(HERE + "/fall_known.out", "w").write("\n".join(OUT) + "\n")
