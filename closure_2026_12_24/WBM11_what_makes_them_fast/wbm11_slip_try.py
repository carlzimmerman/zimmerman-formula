#!/usr/bin/env python3
"""WBM11: what hidden stars as Gaia lets them through would do to the speeds. Made-up pairs only.   python3 -B wbm11_slip_try.py LIST"""
import time
from wbm11_slip import *
l = sys.argv[1]; t0 = time.time(); S = np.load(os.path.join(OUT, "stars.npz")); p = load(l, S); p = cutout(p, p["strong"]); sl = track(); pool = clean_pool(); g = np.random.default_rng(5); c = np.concatenate([p["st"]["ruwe" + n] for n in "12"]); c = c[np.isfinite(c)]; cores = np.minimum(c, 1.05); pop = RC1.pop_of("C"); i = np.digitize(p["ratio"], STEP)
A = [make_slip(p, 1., pool, g, pop, sl, cores, False) for _ in range(6)]; H = [make_slip(p, 1., pool, g, pop, sl, cores) for _ in range(6)]; ln = lambda L: np.log(np.maximum(np.array([o["s"] for o in L]), 1e-3)); a, h = ln(A), ln(H); hs = np.array([o["has"] for o in H]); red = np.array([o["red"] for o in H]); ru = np.array([o["ruwe"] for o in H]); m = lambda x, k: np.nanmedian(x[:, k])
print(NAME[l], "pairs", len(p["M"]), "%.0f s" % (time.time() - t0), " not placed", int(np.isnan(h).sum()), " pairs with a hidden star let through %.2f" % (hs > 0).mean(), " RUWE > 1.1 in %.3f (real %.3f)" % ((ru > 1.1).mean(), np.nanmean(np.fmax(p["st"]["ruwe1"], p["st"]["ruwe2"]) > 1.1)))
print("   steps of the ratio, per cent", (STEP * 100).round(1)); ks = [j for j in range(1, 8) if (i == j).sum() > 150]
print("   ln middle speed with hidden stars minus without:", " ".join("%+.3f" % (m(h, i == j) - m(a, i == j)) for j in ks), "  share with one:", " ".join("%.2f" % (hs[:, i == j] > 0).mean() for j in ks))
d = np.arange(1, 10) / 10; print("   deciles, all pairs:", " ".join("%+.2f" % x for x in np.nanquantile(h, d) - np.nanquantile(a, d))); e = np.quantile(red, [.8]); print("   by colour: not redder than 0.05 %+.3f, redder %+.3f (share %.2f)" % (np.nanmedian(h[red < .05]) - np.nanmedian(a), np.nanmedian(h[red >= .05]) - np.nanmedian(a), (red >= .05).mean()))
