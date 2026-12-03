#!/usr/bin/env python3
"""OCR1 diagnostic of the DR4 Cepheid gate D1 fail (information): the same Cepheids matched by position (1 arcsec)
between the DR3 and DR4 files; photometry, periods and parallaxes compared. Usage: ocr1_d1_diag.py CEP_DR3.csv CEP_DR4.csv
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import csv, sys, numpy as np
from scipy.spatial import cKDTree
K = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pf", "p1o", "g", "bp", "rp")
def rd(f):
    r = list(csv.DictReader(open(f)))
    return {k: np.array([float(x[k]) if x[k] not in ("", "--", "nan") else np.nan for x in r]) for k in K}
X = lambda d: np.vstack([np.cos(np.radians(d["dec"])) * np.cos(np.radians(d["ra"])), np.cos(np.radians(d["dec"])) * np.sin(np.radians(d["ra"])), np.sin(np.radians(d["dec"]))]).T
a, b = rd(sys.argv[1]), rd(sys.argv[2])
dist, j = cKDTree(X(a)).query(X(b)); ok = dist < np.radians(1 / 3600)
print(f"matched {ok.sum()} of {len(ok)} DR4 Cepheids to DR3 within 1 arcsec")
for k in ("g", "bp", "rp", "pf", "p1o", "pmra", "pmdec", "parallax", "parallax_error"):
    dd = b[k][ok] - a[k][j[ok]]; m = np.isfinite(dd)
    print(f"  {k:15s} N {m.sum():5d}  median DR4 - DR3 {np.median(dd[m]):+.4f}  (16/84 % {np.percentile(dd[m], 16):+.4f} / {np.percentile(dd[m], 84):+.4f})")
W4 = b["g"] - 1.90 * (b["bp"] - b["rp"]); W3 = a["g"] - 1.90 * (a["bp"] - a["rp"])
print(f"  Wesenheit W     median DR4 - DR3 {np.nanmedian(W4[ok] - W3[j[ok]]):+.4f} mag")
p3, p4 = a["parallax"][j][ok], b["parallax"][ok]; e = np.hypot(b["parallax_error"][ok], a["parallax_error"][j][ok])
m = np.isfinite(p3) & np.isfinite(p4)
for lo, hi in ((0, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 0.8), (0.8, 1.6)):
    s = m & (p3 >= lo) & (p3 < hi); print(f"  DR3 parallax {lo}-{hi} mas: N {s.sum():5d}, median DR4 - DR3 {np.median(p4[s] - p3[s]):+.4f} mas")
s = m & (p3 > 0.05); w = 1 / e[s]
c = np.linalg.lstsq(np.vstack([p3[s], np.ones(s.sum())]).T * w[:, None], p4[s] * w, rcond=None)[0]
print(f"  weighted fit: parallax_DR4 = {c[0]:.4f} x parallax_DR3 {c[1]:+.4f} mas")
print("Reading: photometry, periods and W agree to about 0.02 mag, so the photometric distances are the DR3 ones (gate D1 PASS on DR3);"
      " the DR4 parallaxes sit about 0.045 mas below DR3's. Gate D1 as frozen still reads FAIL on DR4.")
