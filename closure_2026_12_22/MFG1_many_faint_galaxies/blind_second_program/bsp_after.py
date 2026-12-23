"""Beside the words: where the best start size and stray share sit, and planted errors on the real distances. Written after the distances were opened; carries no word.

bsp_after.py canonical|alt FILE.json     Needs BSP_CACHE.
"""
import json
import sys
import numpy as np
import bsp_model as B
import bsp_sample as Q
import bsp_grade as GD

foot, path = sys.argv[1:3]
raw = json.load(open(path))
x = np.array([float(raw[c["id"]]) for c in Q.CL])
b = GD.bins(x)
on = (b >= Q.IN).astype(float)
g = Q.load(foot)
P, st, _, _ = Q.tables(g)
M = GD.Model(P, st)
print(f"Information only: adopts nothing. {foot}. Written after the distances were opened; no words here.")
print("-2 ln L above the best of its world, by start size (best stray share for each), and by stray share (best start for each)")
for w, wd in enumerate(B.WORLDS):
    t = sum(M.lp[w][:, :, j, b[j]] * on[j] for j in range(len(b)))
    t = -2 * (t - t.max())
    i, k = np.unravel_index(t.argmin(), t.shape)
    side = lambda q, n: "LOWER EDGE" if q == 0 else ("UPPER EDGE" if q == n - 1 else "inside")
    print(f"  {wd} start " + " ".join(f"{s:g}:{v:.1f}" for s, v in zip(B.S_GRID, t.min(1))) + f"  best {B.S_GRID[i]:g} ({side(i, 6)})")
    print(f"    stray " + " ".join(f"{s:.2f}:{v:.1f}" for s, v in zip(GD.CG, t.min(0))) + f"  best {GD.CG[k]:.2f} ({side(k, len(GD.CG))})")
print("median distance and share inside 0.15 by cluster mass, as seen:")
for k, lab in enumerate(("below 1.5e5", "1.5e5 to 4e5", "above 4e5")):
    s = GD.MB == k
    print(f"  {lab}: {s.sum()} clusters, median {np.median(x[s]):.2f}, inside 0.15 {(x[s] < 0.15).sum()}")


def row(tag, m2):
    f = [m2.fit(w, b[None], on[None]) for w in range(3)]
    l = [float(q[0][0]) for q in f]
    return l, f"{tag}: D(LH) {l[1] - l[0]:+.1f} D(LS) {l[2] - l[0]:+.1f} D(HS) {l[2] - l[1]:+.1f}"


l0, t0 = row("right masses", M)
print(t0 + " | -2 ln L " + " ".join(f"{q:.1f}" for q in l0))
rng = np.random.default_rng(21)
D = []
for i in range(20):
    l, _ = row("", GD.Model(*Q.tables(g, mass=Q.MASS[rng.permutation(len(Q.MASS))])[:2]))
    D.append(l)
D = np.array(D)
print("PLANTED, masses shuffled between the clusters, 20 times: change of -2 ln L (positive = worse with wrong masses), mean and share of shuffles that are worse: "
      + "; ".join(f"{wd} {np.mean(D[:, w] - l0[w]):+.1f} ({np.mean(D[:, w] > l0[w]):.2f})" for w, wd in enumerate(B.WORLDS)))
print(f"    D(LH) {np.mean(D[:, 1] - D[:, 0]):+.1f}, D(LS) {np.mean(D[:, 2] - D[:, 0]):+.1f}, D(HS) {np.mean(D[:, 2] - D[:, 1]):+.1f} on average with shuffled masses")
c = g["cdf"]
lost = GD.Model(*Q.tables({"cdf": c - c[..., :1], "mid": g["mid"]})[:2])
print(row("if the innermost clusters were lost (a fault this program does not have)", lost)[1])
print("which galaxies carry the lead of S (fits as in the main row; positive = for S), five largest and five smallest:")
bf = [M.fit(w, b[None], on[None]) for w in range(3)]
for w in (0, 1):
    d = [2 * on[j] * (M.lp[2, int(bf[2][1][0]), int(bf[2][2][0]), j, b[j]] - M.lp[w, int(bf[w][1][0]), int(bf[w][2][0]), j, b[j]]) for j in range(len(b))]
    s = np.bincount(Q.IG, weights=d, minlength=len(Q.NAMES))
    o = np.argsort(-s)
    print(f"  S against {B.WORLDS[w]}: " + ", ".join(f"{Q.NAMES[i]} {s[i]:+.1f}" for i in np.r_[o[:5], o[-5:]]) + " | by cluster mass bin "
          + " ".join(f"{np.sum(np.array(d)[GD.MB == k]):+.1f}" for k in range(3)))
cov = np.array([Q.coverage(np.array([v * Q.GAL[c["gal"]]["Re"] / (Q.GAL[c["gal"]]["D"] * 1e3) * 206264.8]), Q.GAL[c["gal"]]["src2"])[0] for v, c in zip(x, Q.CL)])
print(f"clusters seen where the assumed centred field covers less than a tenth of the circle: {(cov < 0.1).sum()} of {len(cov)} ({', '.join(c['id'] for c, q in zip(Q.CL, cov) if q < 0.1)})")
