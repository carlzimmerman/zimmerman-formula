#!/usr/bin/env python3
"""WBM11, after the readings, no vote: does the rise with the ratio stay in the OLD strong pairs once hidden stars and noise are in the skies?  ln middle speed, real over made-up Newton pairs, by step of the ratio.   python3 -B wbm11_left.py"""
from wbm11_lib import *
S = np.load(os.path.join(OUT, "stars.npz")); E = np.array([.01, .02, .03, .045, .07, .12]); Z = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); P = {z: load(z, S) for z in "UR"}; sk = {("as stated, no hidden", z): Z[z + "|N"][:64].astype(float) for z in "UR"}
for c in ("nohidden", "main", "directions", "speeds", "more"):
    for z in "UR": sk[c, z] = np.load(os.path.join(OUT, "dress_%s_%s_N.npy" % (c, z))).astype(float)
print("steps of error over orbital speed, per cent:", (100 * E).tolist())
for z in "UR":
    p = P[z]; st = p["strong"]; i = np.digitize(p["ratio"], E); s = p["v"] / p["vc"]; n = [int((st & (i == j)).sum()) for j in range(1, len(E))]; print(NAME[z], "pairs", n)
    for c in ("as stated, no hidden", "nohidden", "main", "directions", "speeds", "more"):
        r, e, x = [], [], []
        for j in range(1, len(E)): k = st & (i == j); m = np.log(np.median(sk[c, z][:, k], axis=1)); r.append(np.log(np.median(s[k])) - m.mean()); e.append(m.std(ddof=1)); x.append(np.log(np.median(p["ratio"][k])))
        r, e, x = map(np.array, (r, e, x)); w = e ** -2.; xm = (w * x).sum() / w.sum(); b = (w * (x - xm) * r).sum() / (w * (x - xm) ** 2).sum(); print("  %-22s %s  slope %+.3f +- %.3f" % (c, r.round(3), b, (w * (x - xm) ** 2).sum() ** -.5))
    print("   errors", e.round(3))
