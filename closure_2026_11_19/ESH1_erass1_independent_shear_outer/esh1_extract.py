#!/usr/bin/env python3
"""ESH1 data extraction from the vector PDF figures of Okabe et al. 2025 (arXiv 2503.09952, eRASS1 x HSC-SSP S19A).
Reader: OCS1's tools/pdfvec.py (imported read only). Marker centres and error-bar ends are read from the PDF drawing operators;
axes are calibrated on the major tick marks with their printed labels.
  fig6.pdf: <Delta Sigma_+> [1e15 h70 M_sun / Mpc^2] vs r [h70^-1 Mpc], log-log; three z bins of the 63 association clusters
            (red diamonds z > 0.4, 17; blue squares 0.2 < z <= 0.4, 20; magenta triangles 0.1 < z <= 0.2, 26) and 12 poor-fit (green).
  fig5.pdf: r x <Delta Sigma_+> [1e15 M_sun / Mpc] vs r, linear y, log x; bottom panel = 63 association clusters (red filled diamonds).
  fig12.pdf: poor-fit stack with the paper's single-NFW best-fit curve (green line), c200 = 1.16 (known-answer material).
Units out: r in h70^-1 Mpc (physical, h = 0.7), Delta Sigma in M_sun / pc^2 (h70 units: 1e15 M_sun/Mpc^2 = 1e3 M_sun/pc^2).
    python3 -I esh1_extract.py <figs dir>
Writes esh1_extracted.json, extract.out."""
import os, sys, json, importlib.util, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pdfvec", os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear", "tools", "pdfvec.py"))
PV = importlib.util.module_from_spec(spec); spec.loader.exec_module(PV)
import fitz
FD = sys.argv[1]; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def near(a, b, t=0.02): return max(abs(x - y) for x, y in zip(a, b)) < t
def vbar_for(bars, x, y, tol=0.6):
    c = [b for b in bars if abs(b[0] - x) < tol and b[1] - 0.5 <= y <= b[2] + 0.5]
    if not c: return None
    return max(c, key=lambda b: b[2] - b[1])
def hbar_for(page, color, x, y, tol=0.6):
    o = []
    for d in page.get_drawings():
        c = d.get("color")
        if d["type"] != "s" or c is None or not near(c, color): continue
        for it in d["items"]:
            if it[0] != "l": continue
            a, b = it[1], it[2]
            if abs(a.y - b.y) < 1e-3 and abs(a.y - y) < tol and min(a.x, b.x) - 0.5 <= x <= max(a.x, b.x) + 0.5: o.append((min(a.x, b.x), max(a.x, b.x)))
    return max(o, key=lambda t: t[1] - t[0]) if o else None
RES = {}
# ---------------- fig6 (log-log)
f6 = os.path.join(FD, "fig6.pdf"); pg = fitz.open(f6)[0]
X6 = PV.LogAxis([108.0, 497.95, 684.0], [0.1, 1.0, 3.0]); Y6 = PV.LogAxis([612.0, 448.41, 284.83, 121.24], [1e-3, 1e-2, 1e-1, 1.0])
P(f"fig6 axis calibration residuals: x {X6.res:.2e} dex, y {Y6.res:.2e} dex")
SETS6 = {"H_z3": ((1.0, 0.0, 0.0), 4, "l"), "H_z2": ((0.0, 0.0, 1.0), 1, "re"), "H_z1": ((0.75, 0.0, 0.75), 3, "l"), "H_poor": ((0.0, 0.5, 0.0), 3, "l")}
for name, (col, ni, kind) in SETS6.items():
    mk = PV.markers(f6, 0, fill=col, nitems=ni, kind=kind)
    opn = [] if name != "H_poor" else PV.markers(f6, 0, fill=(1.0, 1.0, 1.0), nitems=3, kind="l")
    bars = PV.vbars(f6, 0, color=col)
    rows = []
    for (x, y, w, h), sign in [(m, +1) for m in mk] + [(m, -1) for m in opn]:
        if 360 <= x <= 390 and y < 186: continue          # legend markers (x 375, y 98-181)
        vb = vbar_for(bars, x, y); hb = hbar_for(pg, col, x, y)
        r = float(X6(x)); v = float(Y6(y)) * 1e3
        top = float(Y6(vb[1])) * 1e3 if vb else None; bot = float(Y6(min(vb[2], 612.0))) * 1e3 if vb else None
        clipped = bool(vb and vb[2] >= 611.9)
        sig = (top - v) if vb else None                 # upper bar (symmetric errors in linear space: check below)
        rows.append(dict(r=r, ds=sign * v, sig_up=sig, sig_dn=(v - bot) if vb else None, clipped_low=clipped,
                         r_lo=float(X6(hb[0])) if hb else None, r_hi=float(X6(hb[1])) if hb else None, open=sign < 0))
    rows.sort(key=lambda t: t["r"]); RES[name] = rows
    P(f"\n{name}: {len(rows)} points (fill {col})")
    for t in rows:
        sym = "" if t["sig_dn"] is None else f" (up {t['sig_up']:.2f} dn {t['sig_dn']:.2f}{' clipped' if t['clipped_low'] else ''})"
        P(f"  r {t['r']:.3f} [{t['r_lo'] and round(t['r_lo'], 3)}, {t['r_hi'] and round(t['r_hi'], 3)}]  DS {t['ds']:8.2f} M_sun/pc^2{sym}")
# ---------------- fig5 bottom panel (linear y)
f5 = os.path.join(FD, "fig5.pdf"); pg5 = fitz.open(f5)[0]
X5 = PV.LogAxis([144.0, 509.58, 684.0], [0.1, 1.0, 3.0]); Y5 = PV.LinAxis([612.0, 576.0, 540.0, 504.0, 468.0], [-0.1, -0.05, 0.0, 0.05, 0.1])
P(f"\nfig5 axis calibration residuals: x {X5.res:.2e} dex, y {Y5.res:.2e}")
mk = PV.markers(f5, 0, fill=(1.0, 0.0, 0.0), nitems=4, kind="l"); bars = PV.vbars(f5, 0, color=(1.0, 0.0, 0.0)); rows = []
for x, y, w, h in mk:
    if y > 560: continue                                   # legend marker (y 582, below the panel's zero line, x 477)
    vb = vbar_for(bars, x, y); hb = hbar_for(pg5, (1.0, 0.0, 0.0), x, y); r = float(X5(x)); rds = float(Y5(y))
    up = float(Y5(vb[1])) - rds; dn = rds - float(Y5(vb[2]))
    rows.append(dict(r=r, r_ds=rds, ds=rds / r * 1e3, sig_up=up / r * 1e3, sig_dn=dn / r * 1e3, r_lo=float(X5(hb[0])) if hb else None, r_hi=float(X5(hb[1])) if hb else None))
rows.sort(key=lambda t: t["r"]); RES["H_all63"] = rows
P(f"\nH_all63 (fig5 bottom, 63 association clusters): {len(rows)} points")
for t in rows: P(f"  r {t['r']:.3f} [{t['r_lo']:.3f}, {t['r_hi']:.3f}]  r*DS {t['r_ds']:.4f} -> DS {t['ds']:7.2f} +{t['sig_up']:.2f} -{t['sig_dn']:.2f} M_sun/pc^2")
# ---------------- fig12: the paper's single-NFW curve (green line)
f12 = os.path.join(FD, "fig12.pdf"); pg12 = fitz.open(f12)[0]; tk = PV.ticks(f12, 0)
RES["fig12_ticks"] = tk; RES["fig12_spans"] = PV.spans(f12, 0)
curves = []
for d in pg12.get_drawings():
    c = d.get("color")
    if d["type"] == "s" and c is not None and len(d["items"]) > 20:
        pts = [(it[1].x, it[1].y) for it in d["items"] if it[0] == "l"] + [(d["items"][-1][2].x, d["items"][-1][2].y)]
        curves.append(dict(color=[round(v, 3) for v in c], dashes=d.get("dashes"), n=len(pts), pts=pts))
RES["fig12_curves"] = curves
P(f"\nfig12: {len(curves)} long stroked curves: " + "; ".join(f"color {c['color']} dashes {c['dashes']} n {c['n']}" for c in curves))
json.dump(RES, open(os.path.join(HERE, "esh1_extracted.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "extract.out"), "w").write("\n".join(LOG) + "\n")
