#!/usr/bin/env python3
"""CLD10: is the extra error on the KiDS rows (cross shear, difference of two halves of the random points) more than noise? Same clusters, weights and prediction as the rows.   python3 -I -B cld10_kidserr.py -> kidserr.json, kidserr.out"""
import os, sys, json, math, io, contextlib; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np, warnings; warnings.filterwarnings("ignore")
with contextlib.redirect_stdout(io.StringIO()): import cld10_read as RD
from scipy.stats import chi2; OUT = []; RES = {}
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
z = RD.z; D, X, RR, RRx = (z[k][:, 0] for k in ("D", "Dx", "DRR", "DRRx")); nr = np.asarray(z["nrand"], float); pr = RD.K6["base|m"] * RD.Kf; EX = z["Ex"][:, 0]; rng = np.random.default_rng(5); idx = rng.integers(0, 326, (4000, 326))
def amp(Y, s, bd, w): n = np.nan_to_num(w * Y[:, bd] * RD.B[bd]).sum(1) * s; d = (w * pr[:, bd]).sum(1) * s; q = n.sum() / d.sum(); b = n[idx].sum(1) / d[idx].sum(1); return q, float(np.std(b))
P("in units of the prediction, error = cluster bootstrap (shape noise in brackets); 'tangential' is the row itself minus one"); keep = {k: [] for k in ("x", "rr", "rrx")}
for n, (s, bd) in RD.KR.items():
    w = RD.W[:, bd]; t = amp(D, s, bd, w); x = amp(X, s, bd, w); r = amp(RR, s, bd, w); q = amp(RRx, s, bd, w); sh = math.sqrt((w * s[:, None] * RD.B[bd] ** 2).sum()) / (w * pr[:, bd] * s[:, None]).sum()
    [keep[k].append((v[0], v[1])) for k, v in (("x", x), ("rr", r), ("rrx", q))]; RES[n] = dict(row=t, cross=x, halves=r, halves_cross=q, shape=sh)
    P(f"   {n:13s} row {t[0]:.3f} +- {t[1]:.3f} ({sh:.3f}) | cross shear {x[0]:+.3f} +- {x[1]:.3f} ({x[0] / x[1]:+.1f}) | halves of the randoms {r[0]:+.3f} +- {r[1]:.3f} ({r[0] / r[1]:+.1f}) | raw recipe sqrt(own^2 + cross^2 + halves^2) = {math.sqrt(t[1] ** 2 + x[0] ** 2 + r[0] ** 2):.3f}")
for k, t in (("x", "cross shear"), ("rr", "halves of the randoms"), ("rrx", "halves, cross")): v = np.array(keep[k]); c = float((v[:, 0] ** 2 / v[:, 1] ** 2).sum()); P(f"   {t}: chi-square against zero {c:.1f} for 7, p {chi2.sf(c, 7):.2f}"); RES["chi2 " + k] = c
al = np.ones(326, bool); P("all 326, by radius bin (0.15 to 3 Mpc): row / cross / halves, each over its bootstrap error")
for j in range(8): b = slice(j, j + 1); w = RD.W[:, b]; a = [amp(Y, al, b, w) for Y in (D, X, RR)]; P(f"   bin {j} ({RD.np.sqrt(1):.0f}) {a[0][0]:.3f} +- {a[0][1]:.3f} | {a[1][0]:+.3f} +- {a[1][1]:.3f} ({a[1][0] / a[1][1]:+.1f}) | {a[2][0]:+.3f} +- {a[2][1]:.3f} ({a[2][0] / a[2][1]:+.1f})"); RES[f"bin{j}"] = [list(x) for x in a]
c0 = RD.kr(RD.K6["base|c"]); c1 = RD.kr(RD.K6["base|m"]); P("miscentring (catalogue offsets) moves the rows by " + " ".join(f"{math.log10(b / a):+.3f}" for a, b in zip(c0, c1)) + " dex; none of it is an error, half of it would be a fair one"); RES["miscentring"] = [math.log10(b / a) for a, b in zip(c0, c1)]
off = RD.K6["off"]; P(f"offsets: median {np.nanmedian(off) * 1e3:.0f} kpc, 84 % below {np.nanquantile(off, .84) * 1e3:.0f} kpc, missing for {int((~np.isfinite(off)).sum())}")
json.dump(RES, open(os.path.join(HERE, "kidserr.json"), "w"), indent=1); open(os.path.join(HERE, "kidserr.out"), "w").write("\n".join(OUT) + "\n")
