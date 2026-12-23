"""the page's power check (e) with many noises instead of one: KiDS's ordinary halos planted on DECADE alone, theta 0.5, 6.3 per Mpc"""
from rv_lib import *; D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; rng = np.random.default_rng(5); B1, B2 = ([D.bin(b) for b in range(4)] for D in (D1, D2)); KS = [(f, m, .5) for f in ("canonical", "alt") for m in (3.5, 5., 6.3, 7., 8., 10.)]
M1, M2 = mods(B1, ["ORD"]), mods(B2, KS + ["ORD"]); F = fit([(B1, M1, V, None)], "ORD", full=True); mu = [M2["ORD"][b][F["ij"][b]] + F["A"] * CO[0][b] for b in range(4)]; L = [np.linalg.cholesky(x["C"]) for x in B2]; o = []
for _ in range(200):
    y = [m + l @ rng.standard_normal(12) for m, l in zip(mu, L)]; r_ = []
    for r in (V, V4):
        for f in ("canonical", "alt"): r_.append(S([(B2, M2, r, y)], [k for k in KS if k[0] == f])[1][f, 6.3, .5])
    o.append(r_)
o = np.array(o)
for i, n in enumerate(("main canonical", "main alt", "no rings beyond 400 canonical", "no rings beyond 400 alt")): print(f"{n}: S middle {np.median(o[:, i]):.2f}, 16 to 84 per cent {np.quantile(o[:, i], .16):.2f} to {np.quantile(o[:, i], .84):.2f}; 2 or more in {(o[:, i] >= 2).sum()} of 200")
