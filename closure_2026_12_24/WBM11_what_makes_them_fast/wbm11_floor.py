#!/usr/bin/env python3
"""WBM11, after the readings, no vote: do the PARALLAXES show a fixed error the stated ones leave out?  Half the width of the middle 68 per cent of (difference of the two parallaxes / its stated error), old and new pairs together (each list alone is cut on it), by the size of the stated error.
If the true error^2 = k^2 stated^2 + floor^2, the width rises where the stated error is small.   python3 -B wbm11_floor.py"""
from wbm11_lib import *
S = np.load(os.path.join(OUT, "stars.npz")); E = np.array([.008, .014, .018, .023, .03, .04, .055, .075, .11])
for nm, ls, lo in (("wide", ("U", "R", "N"), 0), ("close, more than 4 arcsec apart", ("cU", "cR", "cN"), 4), ("close, 2 to 4 arcsec apart", ("cU", "cR", "cN"), 2)):
    d, e, th = [], [], []
    for l in ls: q = lambda k: S["%s|%s" % (l, k)]; p = load(l, S); d.append(q("parallax1") - q("parallax2")); e.append(np.hypot(q("parallax_error1"), q("parallax_error2"))); th.append(p["sep"] * 1e3 / p["d"])
    d, e, th = (np.concatenate(x) for x in (d, e, th)); k = (th >= lo) & ((th < 4) | (lo != 2)); d, e = d[k], e[k]; i = np.digitize(e, E); w, m = [], []
    for j in range(1, len(E)): z = d[i == j] / e[i == j]; w.append(np.subtract(*np.quantile(z, [.84, .16])) / 2); m.append(np.median(e[i == j]))
    n = np.array([(i == j).sum() for j in range(1, len(E))]); w, m = np.array(w), np.array(m); A = np.stack([np.ones(len(m)), m ** -2.], 1); W = n / w ** 4 / 4 / 1.4; c = np.linalg.solve((A.T * W) @ A, (A.T * W) @ w ** 2); ce = np.sqrt(np.diag(np.linalg.inv((A.T * W) @ A))); print("%-34s stated error (mas) %s\n%36swidth %s   k^2 %.2f +- %.2f, floor^2 %.1e +- %.1e (floor %.3f mas for the pair)" % (nm, m.round(3), "", w.round(2), c[0], ce[0], c[1], ce[1], max(c[1], 0) ** .5))
