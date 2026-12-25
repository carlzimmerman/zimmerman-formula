#!/usr/bin/env python3
"""WBM14, before the rules: does the sign of a double (WBM13's colour model, fitted on the wide lists) hold for close pairs, whose colours Gaia may blend? NO SPEED IS READ.
By angle apart: share of pairs that look double, share of stars far off to the blue (blends make no true star bluer), spread of the difference of the two stars' redness.
Writes _external_data/wbm14/showing_close.npz (probabilities, redness, RUWE, brightness)."""
from wbm14_lib import *
from wbm13_model import Model, stars, track
tr = track(); q = Model(os.path.join(W13, "wbm13_model_1.npz")); D = {}
for z in ZA + ZC:
    o = stars(z, STARS, tr); n = len(o["M"]); k = np.arange(n); r = [np.concatenate(a) for a in zip(*[q.showing(o, i) for i in np.array_split(k, max(1, n // 4000))])]; D[z + "any"] = r[2]; D[z + "_red"] = np.fmax(o["x"][:, 0], o["x"][:, 1]); D[z + "_ruwe"] = np.maximum(o["p"]["st"]["ruwe1"], o["p"]["st"]["ruwe2"]); D[z + "_MGmin"] = o["M"].min(1); th = o["p"]["sep"] * 1e3 / o["p"]["d"]; D[z + "_th"] = th; bl = np.fmin(o["x"][:, 0], o["x"][:, 1]); x = o["x"][:, 0] - o["x"][:, 1]; e = (0, 2, 2.5, 3, 3.5, 4, 5, 7, 10, 20, 400)
    print("%-3s %6d pairs, no colour %d; look double %.3f" % (z, n, (~np.isfinite(o["x"]).all(1)).sum(), (r[2] > .2).mean())); [print("     %4g to %4g arcsec: %6d pairs, look double %.3f, a star 0.1 too blue %.3f, a star 0.1 too red %.3f, spread of the difference %.3f, middle MG faint %.1f" % (a, b, m.sum(), (r[2][m] > .2).mean(), np.nanmean(bl[m] < -.1), np.nanmean(D[z + "_red"][m] > .1), 1.4826 * np.nanmedian(abs(x[m] - np.nanmedian(x[m]))), np.median(o["M"].max(1)[m]))) for a, b in zip(e, e[1:]) for m in [(th >= a) & (th < b)] if m.sum() > 60]
np.savez(os.path.join(O14, "showing_close.npz"), **D); Z = np.load(os.path.join(O13, "showing.npz")); print("wide lists give WBM13's probabilities back, largest difference:", {z: float(np.max(abs(Z[z + "any"] - D[z + "any"]))) for z in ZA})
