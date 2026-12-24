#!/usr/bin/env python3
"""WBM13, afterwards, no vote: how do the partners of the weak pairs differ from the other strong pairs, and does the speed over the skies `main` rise with (error of motion / orbital speed) when the double-looking pairs are out?
python3 -B wbm13_partners.py LIST CUT"""
import sys
from wbm13_known import *
from wbm13_model import L11, EXT
z, cu = sys.argv[1:3]; P = props(); K = keep(cu); SS = np.load(os.path.join(EXT, "wbm11/stars.npz")); q = L11.load(z, SS); f = "canonical"; p = cut(P[z], K[z]); s = sets(p, z, f); v = np.log(real(z)[K[z]]); m = np.log(np.maximum(sky("main", z, "N", 48)[:, K[z]], 1e-4)); st = q["st"]
X = {"ratio, per cent": 100 * q["ratio"], "error": np.exp(P[z]["lnerr"]), "distance": q["d"], "separation kAU": q["sep"], "separation arcsec": q["sep"] * 1e3 / q["d"], "mass": q["M"], "G faint": np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]), "MG bright": P[z]["MGb"], "MG faint": P[z]["MGf"], "RUWE worse": P[z]["ruwe"], "pull / a0": q["gN"] / A0[f]}; X = {k: a[K[z]] for k, a in X.items()}
print(z, cu, "middles: weak pairs | partners (weighted) | all strong"); print("   " + "; ".join("%s %.3g | %.3g | %.3g" % (k, np.median(a[s["all"]]), wmid(a[s["b"]][None], s["w3"])[0], np.median(a[s["b"]])) for k, a in X.items()))
b = s["b"]; w3 = s["w3"]; r = v[b] - 0
for nm, ed in (("ratio, per cent", (0, 1, 1.5, 2, 3, 4.5, 7, 12, 30)), ("distance", (0, 150, 250, 330, 410, 500, 560)), ("G faint", (0, 13, 14, 15, 16, 17, 18, 19.1)), ("MG bright", (0, 3.5, 4.5, 5.5, 6.5, 7.5, 9, 11.2)), ("separation arcsec", (0, 5, 7, 10, 15, 25, 300))):
    o = []
    for u, w in zip(ed, ed[1:]):
        i = (X[nm][b] >= u) & (X[nm][b] < w)
        if i.sum() > 80: a = np.median(m[:, b[i]], 1); o.append("%g-%g: %+.3f+-%.3f (%.0f%%|%.0f%%)" % (u, w, np.median(v[b[i]]) - a.mean(), a.std(ddof=1), 100 * i.mean(), 100 * w3[i].sum()))
    print("   by %-18s (share of strong | of partners' weight) " % nm + "  ".join(o))
