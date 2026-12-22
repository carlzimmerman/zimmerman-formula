#!/usr/bin/env python3
"""LDR1 post hoc: need over held against central speed and star mass. Each host's speeds are measured against the law on its OWN held baryons (weighed stars at its central speed and mass, companions 0.05, gas 0.9 star masses). python3 -W ignore -B ldr1_flip.py <part> | join -> tmp/flip_*.json, ldr1_flip.out. Sets no word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr1_core import *; TMP = os.path.join(HL, "tmp")
def wfun(foot, nb=0, seed=5):
    """ln W as a function of (S, log M) for red galaxies, as in weighed(); rows = redraws"""
    d = table_w(); g = np.flatnonzero(d["ok"] & d["red"]); y = np.log(2 * baryons(d["Mt"][g], d["r"][g], A0[foot]) / 10 ** d["lm"][g]); X = lambda s, m: np.c_[np.ones(len(s)), s - 2.25, m - 11.1, (s - 2.25) ** 2, (m - 11.1) ** 2, (s - 2.25) * (m - 11.1)]; A = X(d["S"][g], d["lm"][g]); rng = np.random.default_rng(seed); B = []
    for b in range(nb + 1):
        i = np.arange(len(g)) if b == 0 else rng.integers(0, len(g), len(g)); f = np.linalg.lstsq(A[i], y[i], rcond=None)[0]; e = y[i] - A[i] @ f; cl = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e))); f = np.linalg.lstsq(A[i][cl], y[i][cl], rcond=None)[0]; B.append((f, (y[i][cl] - A[i][cl] @ f).std()))
    return lambda s, m, b=0: X(s, m) @ B[b][0] + B[b][1] ** 2 / 4
def held(S, foot, g=.9, c=.05): return np.exp(wfun(foot)(np.nan_to_num(S["S"], nan=2.2), S["lm"])) + c + g
SB = np.array([100., 150., 170., 190., 210., 230., 250., 320.]); MB = np.array([10.6, 10.9, 11.1, 11.3, 11.8])
def cells_(S): sg = 10 ** S["S"]; m = S["lm"]; o = {f"speed {int(a)}-{int(b)}": (sg >= a) & (sg < b) for a, b in zip(SB[:-1], SB[1:])}; [o.__setitem__(f"mass {p:.1f}-{q:.1f}, {n}", (m >= p) & (m < q) & k) for p, q in zip(MB[:-1], MB[1:]) for n, k in (("below 190", sg < 190), ("190 to 225", (sg >= 190) & (sg < 225)), ("above 225", sg >= 225))]; return o
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "join":
        O = []; P = lambda s: (print(s), O.append(s)); P("LDR1 post hoc: how many times its own held baryons a lone red galaxy needs under the law, 1 = the law on what it holds. log star mass 10.6 to 11.8. Errors 1 sigma, from redrawn hosts"); R = {f: json.load(open(os.path.join(TMP, f"flip_{f}.json"))) for f in FT}
        for k in R["canonical"]: x, y = R["canonical"][k], R["alt"][k]; P(f"  {k:28s} hosts {x['hosts']:5d} pairs {x['pairs']:5d}  central speed {x['S']:.0f}  log M {x['lm']:.2f}  need/held {x['q']:.2f} [{x['lo']:.2f}, {x['hi']:.2f}] | alt {y['q']:.2f} [{y['lo']:.2f}, {y['hi']:.2f}]   outer law speed over central speed {x['vr']:.2f}")
        open(os.path.join(HL, "ldr1_flip.out"), "w").write("\n".join(O) + "\n"); sys.exit()
    g = FT.index(a); c, p, h = data(); S = pick(c, p, h); lm0 = S["lm"].copy(); H = held(S, a); base = S["ok"] & S["red"] & (lm0 >= 10.6); cl = cells_(S); T = dict(S, lm=lm0 + np.log10(H)); o = {}
    for k, u in cl.items():
        r = need(T, base & u, nb=100, full=False); q = r["N"][:, g]; hs = r["H"]; v = Vh(T["lm"][hs].mean() + np.log10(q[0]), a); o[k] = dict(q=float(q[0]), lo=float(np.percentile(q[1:], 16)), hi=float(np.percentile(q[1:], 84)), hosts=r["hosts"], pairs=r["pairs"], S=float(10 ** S["S"][hs].mean()), lm=float(lm0[hs].mean()), vr=float(v / 10 ** S["S"][hs].mean()))
    json.dump(o, open(os.path.join(TMP, f"flip_{a}.json"), "w"))
