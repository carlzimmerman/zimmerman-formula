from rv_lib import *; import time; t0 = time.time()
D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; SETS = [(f, m, .5) for f in ("canonical", "alt") for m in (5., 6.3, 8.)]; ALL = [(f, m, t) for f in ("canonical", "alt") for m in (3.5, 5., 6.3, 7., 8., 10.) for t in (.5, .8, .95)]
B1, B2 = ([D.bin(b) for b in range(4)] for D in (D1, D2)); M1, M2 = mods(B1, ALL + ["ORD"]), mods(B2, ALL + ["ORD"]); print("patches used", [x["n"] for x in B1], [x["n"] for x in B2], f"{time.time()-t0:.0f} s")
uv = lambda c: np.c_[np.cos(np.radians(c["de"])) * np.cos(np.radians(c["ra"])), np.cos(np.radians(c["de"])) * np.sin(np.radians(c["ra"])), np.sin(np.radians(c["de"]))]
from scipy.spatial import cKDTree; d = np.degrees(cKDTree(uv(D1.c)).query(uv(D2.c))[0]); print("DECADE lenses: nearest KiDS lens, deg, min %.3f; nearer than 0.5 deg %d, 1 deg %d of %d; the same galaxy %d" % (d.min(), (d < .5).sum(), (d < 1).sum(), len(d), np.isin(D1.c["h"], D2.c["h"]).sum()))
for nm, r in (("main", V), ("no rings beyond 400", V4)):
    for lab, p in (("KiDS", [(B1, M1, r, None)]), ("DECADE", [(B2, M2, r, None)]), ("both", [(B1, M1, r, None), (B2, M2, r, None)])):
        for ft in ("canonical", "alt"):
            o, s = S(p, [k for k in ALL if k[0] == ft]); print(f"{nm}, {lab}, {ft}: ordinary {o:.2f}; theta 0.5 at 5 6.3 8: " + " ".join(f"{s[ft, m, .5]:.2f}" for m in (5., 6.3, 8.)) + f"; least of 18 {min(s.values()):.2f}", flush=True)
# ring by ring agreement
print("\ncompany CO[0]:"); print(np.round(CO[0], 2)); F = fit([(B1, M1, V, None), (B2, M2, V, None)], "ORD", full=True); print("ordinary, both", F, "halo", [float(YF[j]) for _, j in F["ij"]]); tot = 0
for b in range(4):
    x, y = B1[b], B2[b]; d = y["y"] - x["y"]; C = x["C"] + y["C"]; q = d[V] @ np.linalg.inv(C[np.ix_(V, V)]) @ d[V] * .94; tot += q; i, j = F["ij"][b]; print(f"bin {b}: DECADE less KiDS in errors " + " ".join(f"{a:+.1f}" for a in d / np.sqrt(np.diag(C))) + f"; chi2 {q:.1f} for 11")
    for g, u, M in (("KiDS", x, M1), ("DECADE", y, M2)):
        s = np.sqrt(np.diag(u["C"])); mo = M["ORD"][b][i, j] + F["A"] * CO[0][b]; print(f"   {g} rings 9-12 data " + " ".join(f"{a:.2f}+-{e:.2f}" for a, e in zip(u["y"][8:], s[8:])) + " | ordinary " + " ".join(f"{a:.2f}" for a in mo[8:]), end="")
        for m in (5., 7.): 
            G = fit([(B1, M1, V, None), (B2, M2, V, None)], ("canonical", m, .5), full=True); print(f" | clock {m:g} " + " ".join(f"{a:.2f}" for a in (M["canonical", m, .5][b][tuple(G['ij'][b])] + G['A'] * CO[0][b])[8:]), end="")
        print()
print(f"all bins chi2 {tot:.1f} for 44; {time.time()-t0:.0f} s")
