"""WPD2, looked at after the reading, no word: how much lower would the true masses have to be to save the law, and worst rows together."""
from wpd2 import *
v = np.load(REPO / "_external_data" / "wbm33" / "locked_motion.npz")["dv"]; i = np.arange(N)
for sz in ("main", "steep"):
    T = tables(sz, K2)
    for sc in (.97, .94, .91, .88, .85, .82):
        c = cells(v, i, K2, 1 / np.sqrt(sc)); C, law = ceiling(np.bincount(c[c >= 0], minlength=NC).astype(float), T); print("sizes %-5s true masses %2.0f %% lower: ceiling %.2f, misfit of the law %5.1f / %5.1f" % (sz, 100 - 100 * sc, C, law["can"], law["alt"]))
c = cells(v, i); T = tables(); med = {"near": D["d"] < np.median(D["d"]), "heavy": D["M"] > np.median(D["M"]), "under 40 kAU": D["s"] < 40}
for t, q in med.items():
    for nm, k in ((t, q), ("not " + t, ~q)): C, law = ceiling(np.bincount(c[k & (c >= 0)], minlength=NC).astype(float), T); print("%-17s %d pairs: ceiling %.2f, misfit %5.1f / %5.1f (tables made for all pairs)" % (nm, k.sum(), C, law["can"], law["alt"]))
