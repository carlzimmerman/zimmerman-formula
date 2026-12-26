"""WBM20 step 3: how often a star of a wide pair has a companion, by orbit size and mass ratio, from the resolved ones; and how that runs with the pair's separation. Positions and brightness only.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_census import *


def qs(D, T, DG):
    d = D["d"][:, None]; MG = np.stack([D["G1"], D["G2"]], 1) - 5 * np.log10(d / 10); m = np.stack([D["M1"], D["M2"]], 1); mc = MASS(np.clip(MG + DG, None, 16.5)); return T * d / 1e3, np.minimum(m, mc) / np.maximum(m, mc), np.where(DG < 0, mc, m), MG


if __name__ == "__main__":
    D, C = load(); D, T, DG = once(D, C); a, q, mh, MG = qs(D, T, DG); d, s = D["d"], D["s"]; np.set_printoptions(linewidth=200, precision=4, suppress=True)
    print("mass ratio of companions (lighter over heavier) by projected distance, d < 120 pc, counts"); QB = np.array([0, .15, .3, .45, .6, .75, .9, 1.001])
    for lo, hi in ((.03, .06), (.06, .1), (.1, .2), (.2, .4), (.4, 1)): k = (d < 120)[:, None] & (a > lo) & (a < hi); print("  %.2f-%.2f kAU" % (lo, hi), np.histogram(q[k], QB)[0])
    print("companions per star at 0.1 to 0.4 kAU by host mass, d < 150 pc")
    M = np.stack([D["M1"], D["M2"]], 1)
    for lo, hi in ((.1, .35), (.35, .5), (.5, .7), (.7, .9), (.9, 1.2), (1.2, 2.5)): h = (d < 150)[:, None] & (M >= lo) & (M < hi); k = h & (a > .1) & (a < .4); print("  %.2f-%.2f  stars %5d  share %.4f +- %.4f" % (lo, hi, h.sum(), k.sum() / h.sum(), k.sum() ** .5 / h.sum()))
    # how the share runs with the pair's separation: Poisson fit share ~ s^c, with host mass and distance taken out
    from scipy.optimize import minimize
    print("share ~ (s / 2 kAU)^c, with host mass and distance let free:")
    for lo, hi, dm in ((.02, .05, 100), (.05, .1, 150), (.1, .2, 150), (.1, .2, 250), (.05, .2, 250), (.1, .3, 500), (.05, .3, 500)):
        k = d < dm; y = ((a[k] > lo) & (a[k] < hi)).ravel() * 1.; X = np.stack([np.ones(2 * k.sum()), np.repeat(np.log(s[k] / 2), 2), np.log(M[k]).ravel(), np.log(M[k]).ravel() ** 2, np.repeat(np.log(d[k] / 150), 2), np.repeat(np.log(d[k] / 150), 2) ** 2], 1); b = np.zeros(6); b[0] = np.log(y.mean())
        for _ in range(30): m = np.exp(X @ b); H = (X * m[:, None]).T @ X; b = b + np.linalg.solve(H, X.T @ (y - m))
        e = np.sqrt(np.diag(np.linalg.inv(H))); print("  %3.0f-%3.0f au, d < %d: c = %+.3f +- %.3f  (%d companions; with ln M %+.2f +- %.2f)" % (lo * 1e3, hi * 1e3, dm, b[1], e[1], y.sum(), b[2], e[2]))
