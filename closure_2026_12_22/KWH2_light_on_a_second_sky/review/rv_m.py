"""planted skies, own draws: how large is S for a true clock and for ordinary halos, both skies, two rows"""
from rv_lib import *; import time; t0 = time.time(); D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; N = int(os.environ.get("N", 100)); rng = np.random.default_rng(77)
B1, B2 = ([D.bin(b) for b in range(4)] for D in (D1, D2)); KS = [("canonical", m, .5) for m in (3.5, 5., 6.3, 7., 8., 10.)]; M1, M2 = mods(B1, KS + ["ORD"]), mods(B2, KS + ["ORD"]); LC = [[np.linalg.cholesky(x["C"]) for x in B] for B in (B1, B2)]
for tr in ("ORD", KS[1], KS[3], KS[4]):
    F = fit([(B1, M1, V, None), (B2, M2, V, None)], tr, full=True); mu = [[M[tr][b][F["ij"][b]] + F["A"] * CO[0][b] for b in range(4)] for M in (M1, M2)]; o = []
    for _ in range(N):
        y = [[m + l @ rng.standard_normal(12) for m, l in zip(a, L)] for a, L in zip(mu, LC)]; o.append([[(lambda c: [c[k] - c["ORD"] for k in KS])({k: fit([(B1, M1, r, y[0]), (B2, M2, r, y[1])], k) for k in KS + ["ORD"]}) for r in (V, V4)]])
    o = np.array(o)[:, 0]; s = np.sqrt(np.maximum(o, 0)); q = lambda a: "%.1f (%.1f to %.1f)" % tuple(np.quantile(a, (.5, .16, .84)))
    print(f"planted {tr}, {N} skies, canonical, theta 0.5, S over ordinary halos at 3.5 5 6.3 7 8 10: main " + "; ".join(q(s[:, 0, i]) for i in range(6)) + " | no rings beyond 400: " + "; ".join(q(s[:, 1, i]) for i in range(6)))
    print(f"   least over the six: main {q(s[:, 0].min(1))}, at least 6.35 in {(s[:, 0].min(1) >= 6.35).sum()}; weak row {q(s[:, 1].min(1))}, at least 3.56 in {(s[:, 1].min(1) >= 3.56).sum()}; S at 6.3 main at least 6.65 in {(s[:, 0, 2] >= 6.65).sum()}, weak at least 4.40 in {(s[:, 1, 2] >= 4.40).sum()}; {time.time()-t0:.0f} s", flush=True)
