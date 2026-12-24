#!/usr/bin/env python3
"""WBM11 check: errors drawn from Gaia's own east-north numbers (sizes and correlation of both stars) and sent through the same angles must come back with the planted k; with the correlation's sign turned they must not.   python3 -B wbm11_axis.py"""
from wbm11_lib import *
S = np.load(os.path.join(OUT, "stars.npz")); pool = real_pool(); g = np.random.default_rng(2); p = load("cN", S); p = cutout(p, p["strong"]); t = Test(p, pool); st = p["st"]; n = len(p["M"])
for sign in (1, -1):
    o = []
    for _ in range(12):
        s, f = np.empty(n), np.empty(n); todo = np.arange(n)
        while len(todo):
            m = len(todo); v = g.choice(pool, m); a = g.random(m) * 2 * np.pi; x, y = v * np.cos(a), v * np.sin(a)
            for k in "12": z = g.normal(size=(2, m)); r = sign * st["pmra_pmdec_corr" + k][todo]; x = x + 1.5 * p["u"][todo] * st["pmra_error" + k][todo] * z[0]; y = y + 1.5 * p["u"][todo] * st["pmdec_error" + k][todo] * (r * z[0] + np.sqrt(1 - r * r) * z[1])
            h = np.hypot(x, y); w = np.arctan2(y, x) - p["axis"][todo]; q = np.sqrt((np.cos(w) * p["long"][todo]) ** 2 + (np.sin(w) * p["short"][todo]) ** 2); ok = h < p["lim"][todo] + 2 * q; s[todo[ok]], f[todo[ok]] = h[ok], w[ok]; todo = todo[~ok]
        o.append(t.k2(t.T(s, f)))
    print("planted k^2 2.25,", "as Gaia gives them:" if sign == 1 else "correlation turned round:", "%.2f +- %.2f" % (np.mean(o), np.std(o, ddof=1)))
