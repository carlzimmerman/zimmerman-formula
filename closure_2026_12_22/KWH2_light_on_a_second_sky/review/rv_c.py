from rv_lib import *; import time; from clf5_lib import cM, nf, gN; t0 = time.time()
D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; FTS = ("canonical", "alt"); MU = (3.5, 5., 6.3, 7., 8., 10.); T5 = [(f, m, .5) for f in FTS for m in MU]; print("ring edges", np.round(ED).tolist())
B1, B2 = ([D.bin(b) for b in range(4)] for D in (D1, D2)); M1, M2 = mods(B1, T5 + ["ORD"]), mods(B2, T5 + ["ORD"]); RW = (("main", V), ("no rings beyond 400", V4)); pp = lambda r: [(B1, M1, r, None), (B2, M2, r, None)]
show = lambda s, ft: " ".join(f"{s[ft, m, .5]:.2f}" for m in MU)
def line(lab, parts, **kw):
    for ft in FTS: o, s = S(parts, [k for k in T5 if k[0] == ft], **kw); print(f"{lab}, {ft}: ordinary {o:.1f}; S theta 0.5 at 3.5 5 6.3 7 8 10: " + show(s, ft), flush=True)
print("\n== flat extra signal E (Msun/pc^2) in the rings beyond 250 kpc, added to every model alike")
i0 = int(np.argmin(abs(ED - 250))); print("first ring with it starts at", ED[i0])
for E in (0., .5, 1., 2., 3.):
    e = np.zeros((4, 12)); e[:, i0:] = E
    for n, r in RW: line(f"E {E:g}, {n}", pp(r), extra=e)
print("\n== the extra signal the light itself asks for, one E for all bins, rings 1 to 12 (the twelfth, 630 to 1000 kpc, does not vote)")
R12 = list(range(12)); g = np.arange(-2, 4.01, .25)
for k in ["ORD"] + [("canonical", m, .5) for m in (5., 7., 8.)] + [("alt", 7., .5)]:
    for n, r in (("11 rings", V), ("12 rings", R12)):
        c = []
        for E in g: e = np.zeros((4, 12)); e[:, i0:] = E; c.append(fit(pp(r), k, extra=e))
        c = np.array(c); j = int(c.argmin()); print(f"{k}, {n}: E {g[j]:+.2f} (within 1: {g[c < c.min() + 1].min():+.2f} to {g[c < c.min() + 1].max():+.2f}), chi-square {c.min():.1f}; at E 0 {c[8]:.1f}", flush=True)
print("\n== ordinary halos cut off at their own edge (page: NFW without an end), clock halos as they are")
def cut():
    out = np.zeros((F5.NM, len(YF), NR))
    for a, l in enumerate(F5.LMg):
        for j, y in enumerate(YF):
            M = y * 10 ** l; c = float(cM(M)); rs = F5.RV12 * (M / 1e12) ** (1 / 3) / c; q = F5.PP / rs / c; v = np.asarray(F5.ball(q[None, :], np.array([c]))).ravel(); out[a, j] = F5.ringav((M / nf(c) * v / np.pi / F5.PP ** 2 / 1e6)[None])[0]
    return out
F5.EB = np.geomspace(1e-2, 60, 160); full = F5.base("ORD"); ct = cut(); print("cut over full, 10^11.3, 41 star masses, by ring", np.round((ct / full)[int(np.argmin(abs(F5.LMg - 11.3))), 44], 2)); F5._c["ORD", None, None] = ct; M1["ORD"], M2["ORD"] = mods(B1, ["ORD"])["ORD"], mods(B2, ["ORD"])["ORD"]; F5._c["ORD", None, None] = full
for n, r in RW: line(f"cut halos, {n}", pp(r))
M1["ORD"], M2["ORD"] = mods(B1, ["ORD"])["ORD"], mods(B2, ["ORD"])["ORD"]
print("\n== all four mass bins at once, 44 by 44 matrix of each sky, at the parameters of the block fit")
def fullW(B, r):
    com = sorted(set.intersection(*[set(x["ids"].tolist()) for x in B])); L = np.hstack([x["loo"][np.searchsorted(x["ids"], com)][:, r] for x in B]); n = len(com); d = L - L.mean(0); return np.linalg.inv((n - 1) / n * d.T @ d) * (n - L.shape[1] - 2) / (n - 1)
for n, r in RW:
    W = [fullW(B, r) for B in (B1, B2)]; c = {}
    for k in ["ORD"] + T5:
        F = fit(pp(r), k, full=True); q = ((F["A"] - 1) / .15) ** 2
        for B, M, w in ((B1, M1, W[0]), (B2, M2, W[1])): v = np.concatenate([(B[b]["y"] - M[k][b][F["ij"][b]] - F["A"] * CO[0][b])[r] for b in range(4)]); q += v @ w @ v
        c[k] = q
    print(f"{n}: ordinary {c['ORD']:.1f}; root of the difference " + "; ".join(f"{ft} " + " ".join(f"{math.copysign(abs(c[ft, m, .5] - c['ORD']) ** .5, c[ft, m, .5] - c['ORD']):.2f}" for m in MU) for ft in FTS), flush=True)
print("\n== parts of the lenses, both skies unless said")
from scipy.spatial import cKDTree; uv = lambda c: np.c_[np.cos(np.radians(c["de"])) * np.cos(np.radians(c["ra"])), np.cos(np.radians(c["de"])) * np.sin(np.radians(c["ra"])), np.sin(np.radians(c["de"]))]
dd = np.degrees(cKDTree(uv(D1.c)).query(uv(D2.c))[0])
def part(lab, s1, s2):
    p = []
    for D, s in ((D1, s1), (D2, s2)):
        if s is not None: B = [D.bin(b, sel=s) for b in range(4)]; p.append((B, mods(B, T5 + ["ORD"])))
    print(f"{lab}: lenses " + " | ".join(str([x["N"] for x in B]) + " outer ring " + " ".join(f"{x['y'][10]:.1f}+-{x['C'][10,10]**.5:.1f}" for x in B) for B, _ in p))
    for n, r in RW: line(f"   {n}", [(B, M, r, None) for B, M in p])
part("red", D1.c["red"], D2.c["red"]); part("blue", ~D1.c["red"], ~D2.c["red"]); part("DECADE north", None, D2.c["ra"] < 285); part("DECADE south", None, D2.c["ra"] >= 285); part("DECADE lenses more than 0.5 deg from KiDS's", np.ones(len(D1.c["z"]), bool), dd > .5)
part("z below 0.16", D1.c["z"] < .16, D2.c["z"] < .16); part("z above 0.16", D1.c["z"] >= .16, D2.c["z"] >= .16)
print(f"{time.time()-t0:.0f} s")
