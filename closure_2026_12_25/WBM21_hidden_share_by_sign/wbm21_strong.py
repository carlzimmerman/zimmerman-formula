"""WBM21 step 1: strong pairs only (over 6 a0), beta held at 0 and at 1: does the hidden share by kind of star mend what failed in WBM20? Blind to the weak pairs.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm21_lib import *
foot = "can"; N = counts(); V = {k: R18.motions(k) for k in SETS}; Ds, J, T, B, NL = together(SETS, foot, "main"); y, u = [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, 1.17) for k, D in Ds.items()])]
r = np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]); G = np.concatenate([bright(D) for D in Ds.values()]); g = grades(Ds); pull = J["gN"] / W.A0[foot]; strong = (pull > 6) & ((ANG == 0) | ((J["s"] * 1000 >= ANG * J["d"]) & (r < 1.1)))
print("strong pairs", strong.sum())
for nm, cl in [(h, kinds(Ds, J, h)) for h in ("set", "signs", "signs+distance", "full", "full+brightness")]:
    for be in (0., 1.):
        p, e, inf, q, z = fit21(J, cl, y, u, B, T, NL, use=strong, beta=be, full=True); z = z / z.std(); f = lambda k: z[k].mean() * np.sqrt(k.sum()); er = J["err"][q]; lo, hi = np.quantile(er, [1 / 3, 2 / 3]); a, h = z[er < lo], z[er > hi]; g3 = (h.mean() - a.mean()) / np.sqrt(1 / len(a) + 1 / len(h))
        th = lambda v: " ".join("%+.1f" % f((v[q] >= c[i]) & (v[q] <= c[i + 1])) for c in [np.quantile(v[q], [0, 1 / 3, 2 / 3, 1])] for i in range(3)); X = [f((J["grp"][q] == t) & (pull[q] >= a_) & (pull[q] < b_)) for t in range(4) for a_, b_ in ((6, 20), (20, 100), (100, 1e9))]
        print("%-24s beta %d: G3 %+.1f errors | bins of pull chi2 %.1f of 12 | thirds: error %s, RUWE %s, brightness %s, distance %s, mass %s, separation %s | A" % (nm, be, g3, np.nansum(np.square(X)), th(J["err"]), th(r), th(G), th(J["d"]), th(J["M"]), th(J["s"])), p[3:7].round(3), "odds: sets", np.exp(p[7:11]).round(2), "kinds (logs)", p[11:-4].round(2), flush=True)
