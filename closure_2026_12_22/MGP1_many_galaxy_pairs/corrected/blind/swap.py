import numpy as np, sys
d = dict(np.load("desi.npz")); c = np.load(sys.argv[1]).astype(d["LOGMSTAR"].dtype); f = d["Z_ASSIGNED_FLAG"]; k = np.abs(c - d["LOGMSTAR"]) > 1e-6
print("rows moved", k.sum(), "all flag -1:", bool((f[k] == -1).all())); d["LOGMSTAR"] = c; np.savez("desi.npz", **d)
