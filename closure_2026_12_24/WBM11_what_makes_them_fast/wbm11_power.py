#!/usr/bin/env python3
"""WBM11: can the test of directions tell? Made-up pairs only; no direction of a real motion is computed.   python3 -B wbm11_power.py LIST real|newton"""
import sys
from wbm11_lib import *
l = sys.argv[1]; S = np.load(os.path.join(EXT, "wbm5/sky_main.npz"))
if l == "keys": print({k: S[k].shape for k in S.files}); sys.exit()
POOL = sys.argv[2]
if POOL == "real": pool = real_pool()
else: P = load("cU"); q = P["ratio"] < .01; pool = S["cU|N"][:64].astype(float)[:, q].ravel()
p = load(l); p = cutout(p, p["strong"]); print(NAME[l], "scaled speeds:", POOL, len(pool), " pairs above 4 a0: %d; long over short axis, quarter points %s; ratio %s" % (len(p["M"]), np.quantile(p["long"] / p["short"], [.25, .5, .75]).round(2), np.quantile(p["ratio"], [.25, .5, .75]).round(3)))
t = Test(p, pool); print("   T at k =", KS, ":", t.m.round(2)); g = np.random.default_rng(7)
for nm, k, e in (("k 1, nothing else", 1., 0.), ("k 1.08", 1.08, 0.), ("k 1.25", 1.25, 0.), ("k 1.5", 1.5, 0.), ("k 2", 2., 0.), ("k 1 and an extra motion of the size of the error, all ways alike", 1., p["ratio"])):
    x = np.array([t.k2(t.T(*make(p, k, pool, g, e))) for _ in range(24)]); print("   planted %-66s k^2 = %.2f +- %.2f" % (nm, x.mean(), x.std(ddof=1)), flush=True)
