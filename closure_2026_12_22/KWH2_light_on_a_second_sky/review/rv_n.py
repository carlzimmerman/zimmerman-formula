"""how lone are the lone ones: unmeasured DESI targets 300 to 1000 kpc away (the rule looks at them only inside 300 kpc), on both skies; S without the lenses that have a bright one"""
from rv_lib import *; import time; t0 = time.time(); os.environ.setdefault("MGP1_SCRATCH", EXT + "/ktp1/sc"); os.environ.setdefault("WGH1_TREE", EXT + "/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"); sys.path.insert(0, os.environ["WGH1_TREE"])
from mgp1_lib import R1; from scipy.spatial import cKDTree; c = R1.catalogue(); u, ap, ms, DA, z, lm = (c[k] for k in ("u", "ap", "meas", "DA", "z", "lm")); un = np.flatnonzero(~ms); T = cKDTree(u[un]); al = cKDTree(u); print(f"catalogue {len(z):,}, unmeasured {len(un):,} ({time.time()-t0:.0f} s)")
D1, D2 = Sky("clf5"), Sky("kwh2"); V = list(range(11)); V4 = V[:10]; keep = []
for D in (D1, D2):
    h = D.c["h"]; r = 1 / DA[h]; a = T.query_ball_point(u[h], r); n = np.zeros(len(h), int); m = np.zeros(len(h), int)
    for i, (k, v) in enumerate(zip(h, a)):
        v = un[np.array(v, int)]; m[i] = len(v)
        if len(v): d = np.arccos(np.clip(u[v] @ u[k], -1, 1)); n[i] = ((d > .3 * r[i]) & (ap[v] < ap[k] + 1)).sum()
    nn = al.query_ball_point(u[h], r, return_length=True); print(f"{D.name}: targets within 1 Mpc unmeasured {m.sum() / nn.sum():.3f}; lenses with an unmeasured target 0.3 to 1 Mpc away and less than 1 mag fainter {np.mean(n > 0):.3f}, by mass bin " + " ".join(f"{np.mean(n[D.c['b'] == b] > 0):.3f}" for b in range(4)) + f"; mean number {n.mean():.2f}", flush=True); keep.append(n == 0)
T5 = [(f, m, .5) for f in ("canonical", "alt") for m in (3.5, 5., 6.3, 7., 8., 10.)]
for lab, ks in (("without them", keep), ("only them", [~k for k in keep])):
    p = []
    for D, k in zip((D1, D2), ks): B = [D.bin(b, sel=k) for b in range(4)]; p.append((B, mods(B, T5 + ["ORD"]))); print(f"{lab}, {D.name}: lenses {[x['N'] for x in B]}; rings 250-400, 400-630, 630-1000 kpc: " + " | ".join(" ".join(f"{x['y'][i]:.1f}+-{x['C'][i, i] ** .5:.1f}" for i in (9, 10, 11)) for x in B))
    for n, r in (("main", V), ("no rings beyond 400", V4)):
        for f in ("canonical", "alt"): o, s = S([(B, M, r, None) for B, M in p], [k for k in T5 if k[0] == f]); print(f"   {lab}, {n}, {f}: ordinary {o:.1f}; " + " ".join(f"{s[f, m, .5]:.2f}" for m in (3.5, 5., 6.3, 7., 8., 10.)), flush=True)
print(f"{time.time()-t0:.0f} s")
