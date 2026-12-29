"""WPD2 addendum A1, before the reading: how far does 2 dlnL fall at the TRUE pull on skies made with a law? argv: run KIND SEED0 N | cut
The free fit is far richer than one number, so 2.71 is not its 95 per cent line. The line is taken from skies 0 to 39 a kind and checked on skies 100 to 139, never used for it."""
from wpd2 import *
TRUE = dict(can=1.33, alt=1.40)            # pull of the law in units of Newton's for these pairs (WPD1: 1.151^2, 1.181^2; form of the readings 1.155^2, 1.182^2)
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        T = tables(); law, hid = a[1].split("-"); o = []
        for j in range(int(a[3])): c, l, d, gs, ws = ceiling(sky(law, hid, int(a[2]) + j), T, True); o.append(np.r_[l["can"], l["alt"], d])
        np.save(OUT2 / ("prof_%s_%s.npy" % (a[1], a[2])), np.array(o))
    if a[0] == "cut":
        gs = MS[MS <= 1.701]; L = lambda k, s0s: np.concatenate([np.load(OUT2 / ("prof_%s_%d.npy" % (k, s))) for s in s0s]); at = lambda P, g: np.array([np.interp(g, gs, p[2:]) for p in P]); CUT = 0.
        print("skies 0 to 39: share with 2.71 already passed at the true pull, and the 95 per cent line")
        for f in ("can", "alt"):
            for h in ("none", "some", "many"): x = at(L(f + "-" + h, (0, 20)), TRUE[f]); CUT = max(CUT, np.quantile(x, .95)); print("  %-9s %.2f  %.1f" % (f + "-" + h, (x > 2.71).mean(), np.quantile(x, .95)))
        CUT = float(np.ceil(CUT)); print("line taken: 2dlnL = %.0f (the largest of the six, rounded up)" % CUT); print("fresh skies 100 to 139:")
        for f in ("can", "alt"):
            for h in ("none", "some", "many"): P = L(f + "-" + h, (100, 120)); x = at(P, TRUE[f]); m = P[:, 0 if f == "can" else 1]; print("  %-9s ceiling under the true pull in %d of 40; own law misfits by over 9 in %d of 40, largest %.1f" % (f + "-" + h, (x > CUT).sum(), (m > 9).sum(), m.max()))
        for h in ("none", "some", "many"):
            P = L("newton-" + h, (100, 120)); c = [np.interp(CUT, p[2:] + 1e-6 * np.arange(len(gs)), gs) for p in P]; print("  newton-%-5s ceiling 10/50/90 per cent %s; law misfits by over 9 in %d / %d of 40, median %.0f / %.0f" % (h, np.round(np.quantile(c, [.1, .5, .9]), 2), (P[:, 0] > 9).sum(), (P[:, 1] > 9).sum(), np.median(P[:, 0]), np.median(P[:, 1])))
