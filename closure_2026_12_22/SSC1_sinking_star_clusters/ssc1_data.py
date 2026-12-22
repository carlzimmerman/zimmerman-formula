#!/usr/bin/env python3
"""SSC1 data: the 33 clusters of figure 2 of Bar, Danieli & Blum 2022 (arXiv:2202.10179), V < 25 and within two effective radii. The figure is a vector drawing;
these are the centres of its 33 blue circles in page units, read on 2026-12-22 after the criteria (fa3455d6cb), the programs and K1 to K5 were committed.
Axes: x = 21.943 is L = 0 and 220.343 is 10e5 Lsun; y = 159.714 is 0 and 2.914 is 4 kpc (D = 26.5 Mpc). Check: the figure's own bin means (orange circles)."""
import json, os
import numpy as np
P = """50.987,70.28 59.68,111.785 54.297,91.076 81.594,119.782 86.06,125.969 43.784,55.431 49.336,107.499 63.492,78.976 101.549,125.804 139.766,150.935 57.467,134.952 207.207,152.981
58.397,127.307 42.335,102.757 92.749,136.151 48.041,80.117 80.897,93.173 73.583,99.242 43.872,57.634 108.501,64.458 37.803,28.478 35.565,76.626 40.199,25.64 34.015,94.067 51.922,13.326
40.973,122.107 31.691,126.983 39.662,94.441 40.166,135.698 34.825,114.309 35.302,105.78 35.804,26.142 37.467,34.083"""
P = np.array([list(map(float, q.split(","))) for q in P.split()]); L = (P[:, 0] - 21.943) / 19.84; R = (159.714 - P[:, 1]) / 39.2                       # 1e5 Lsun, kpc
EDGE = [0.45] + [(x - 21.943) / 19.84 for x in (41.26, 64.935, 117.624)] + [15.0]; OWN = [((x - 21.943) / 19.84, (159.714 - y) / 39.2, n) for x, y, n in ((36.956, 82.029, 12), (51.968, 85.928, 12), (89.276, 109.226, 7), (173.486, 151.958, 2))]
V = lambda l: 4.83 - 2.5 * np.log10(l * 1e5) + 5 * np.log10(26.5e5)
if __name__ == "__main__":
    B = []; print(len(L), "clusters; heaviest", np.round(2 * L.max(), 1), "e5 Msun; light", np.round(L.sum(), 1), "e5 Lsun")
    for a, b, (l, r, n) in zip(EDGE, EDGE[1:], OWN):
        k = (L > a) & (L <= b); assert k.sum() == n and abs(R[k].mean() - r) < 0.01, (k.sum(), R[k].mean(), r); print(f"  {a:.2f} to {b:.2f} e5 Lsun: {n} clusters, mean distance {R[k].mean():.3f} kpc (the figure's own mean {r:.3f})"); B.append([float(V(b)), float(V(a)), int(n), float(R[k].mean())])
    here = os.path.dirname(os.path.abspath(__file__)); json.dump(dict(source="33 clusters, Bar et al. 2022 figure 2, its own four bins, brightest first", bins=B[::-1], L_1e5=L.round(4).tolist(), R_kpc=R.round(4).tolist()), open(os.path.join(here, "ssc1_data.json"), "w"), indent=1)
