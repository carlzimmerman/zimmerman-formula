#!/usr/bin/env python3
"""WBM12, before the rules are fixed: what can the measured masses tell?  Real systems' light, colours and errors; made-up masses with a planted slope on redness. No measured mass is read (y is overwritten at once).   python3 -B wbm12_power.py"""
from wbm12_lib import *
tr = track(); d = systems(tr); d.pop("m1"); d.pop("m2"); d["y"] = np.full(len(d["G"]), np.nan); k0 = np.isfinite(d["e"]); print("systems %d, with a light ratio %d; both stars MG 4.5 to 8.5: %d; one below 4.5: %d; any beyond 8.5: %d" % (len(d["G"]), k0.sum(), both(d).sum(), (d["M1"] < 4.5).sum(), (d["M2"] > 8.5).sum()))
for nm, k in (("MG 4.5-8.5", both(d)), ("MG 2-8.5", both(d, 2)), ("all", k0)): print("%-11s excess: middle %+.3f, spread %.3f; stated error of ln mass: middle %.3f" % (nm, np.median(d["e"][k]), np.std(np.clip(d["e"][k], -CLIP, CLIP)), np.median(d["sig"][k])))
g = np.random.default_rng(1)
for nm, k in (("MG 4.5-8.5", both(d)), ("MG 2-8.5", both(d, 2))):
    for b in (0., .7, 1.5):
        R = []
        for _ in range(40): d["y"] = -.09 + .04 * (d["MGm"] - 6) + b * np.clip(d["e"], -CLIP, CLIP) + g.standard_t(4, len(d["e"])) * np.hypot(d["sig"], .08); i = np.flatnonzero(k & np.isfinite(d["e"])); X = np.stack([np.ones(len(i)), d["MGm"][i] - 6, np.clip(d["e"][i], -CLIP, CLIP)], 1); R.append(robust(X, d["y"][i], d["sig"][i])[0])
        print("%-11s planted slope %.1f read as %.2f +- %.2f (brightness slope +0.04 read as %+.3f +- %.3f)" % (nm, b, np.mean(R, 0)[2], np.std(R, 0, ddof=1)[2], np.mean(R, 0)[1], np.std(R, 0, ddof=1)[1]))
