"""step 9 (no vote): is the pairs' answer a straight line in excess? Is the word the same with other ways of reading the orbits?"""
from s1_lib import *
import partA as A
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); D, _, _ = load_systems(); d = A.pick(D); e, MG, lnr, sig = A.orbit_xy(d, C); T = A.table(P, C)
b = A.b_pairs(T, "shape", full=True); js = np.unique(T[:, 4]); r = T[:, 0] - T[:, 2:4] @ b[1:3] - b[3 + T[:, 4].astype(int)]; mid = middle_reg(lnr, np.stack([np.ones(len(e)), e, MG - 6.5], 1)); ro = lnr - mid[2] * (MG - 6.5)
print("excess      pairs: middle of 2 ln s (levels, brightness, error out)      orbits: middle ln r (brightness out)")
for lo, hi in ((-.3, -.1), (-.1, -.05), (-.05, 0), (0, .05), (.05, .1), (.1, .15), (.15, .2), (.2, .31)):
    q, k = (T[:, 1] >= lo) & (T[:, 1] < hi), (e >= lo) & (e < hi); er = lambda x: 1.2533 * np.std(np.clip(x - np.median(x), -2, 1)) / len(x) ** .5; print("%5.2f %5.2f  %+.3f +- %.3f (%5d)        " % (lo, hi, np.median(r[q]) - np.median(r), er(r[q]), q.sum()), "%+.3f +- %.3f (%3d)" % (np.median(ro[k]), er(ro[k]), k.sum()) if k.sum() > 2 else "-  (%d)" % k.sum())
print("pairs' slope by range of excess (middle / shape):")
for lo, hi in ((-.31, 0), (0, .31), (-.1, .1), (-.15, .15), (-.2, .2)):
    U = T[(T[:, 1] > lo) & (T[:, 1] < hi)]; v = A.b_pairs(U), A.b_pairs(U, "shape"); s = [np.std(boot(lambda i: A.b_pairs(U[i], t), len(U), 40)) for t in ("middle", "shape")]; print("  %5.2f to %5.2f  n %5d  %.2f +- %.2f   %.2f +- %.2f" % (lo, hi, len(U), v[0], s[0], v[1], s[1]))
pairs = {"middle": (1.79, .20), "shape": (1.91, .14)}; X = np.stack([np.ones(len(e)), e, MG - 6.5], 1)
print("the word with other ways of reading the orbits, main cut, pairs read by the middle:")
for nm, f in (("weights by likelihood", lambda i: orbit_fit(e[i], MG[i], lnr[i], sig[i])[1]), ("middle", lambda i: middle_reg(lnr[i], X[i])[1]), ("plain mean", lambda i: np.linalg.lstsq(X[i], lnr[i], rcond=None)[0][1]), ("weights 1/stated^2", lambda i: np.linalg.lstsq(X[i] / sig[i, None], lnr[i] / sig[i], rcond=None)[0][1])):
    a, s = f(np.arange(len(e))), np.std(boot(f, len(e), 400)); z = (pairs["middle"][0] - a) / np.hypot(s, .20); print("  %-24s %.2f +- %.2f  above 0 by %.1f, pairs minus orbits %.1f -> %s" % (nm, a, s, a / s, z, "NOT MASS ALONE" if z >= 2.5 else "REDNESS IS MASS" if a / s >= 2.5 and abs(z) <= 2 else "CANNOT TELL"))
