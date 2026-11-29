"""U320 stage 2: read the observed circular speeds from the paper's Fig. 9 panel (a) (arXiv 2611.15528,
fiducial_all_fit_residual_na_less_Ha.pdf) from the figure's VECTOR paths: marker centres and error-bar endpoints, axis
calibrated on the major tick marks (x 0..10 kpc, y 0..60 km/s). Legend markers (inside the white legend frames) are excluded. Panels (b)
and (c) carry the same data; panel (b) is read too as a cross-check. Writes observed_curve.csv."""
import sys, csv, fitz, numpy as np
src, out = sys.argv[1], sys.argv[2]
p = fitz.open(src)[0]; dr = p.get_drawings()
COL = {(0.0, 0.0, 0.0): ("HI r00_t00", 13), (0.7, 0.13, 0.13): ("Halpha", 13), (0.0, 0.5, 0.5): ("HI r05_t60", 18), (1.0, 0.55, 0.0): ("HI r10_t90", 24)}
LEGS = [[655.3, 95.2, 839.0, 301.6], [655.3, 578.2, 839.0, 784.6], [655.3, 1061.2, 839.0, 1267.6]]   # legend boxes (white-filled frames)
def rc(c): return tuple(round(v, 2) for v in c) if c else None
def panel(y0, y1, ymain):
    ins = lambda d: d["rect"].y0 >= y0 and d["rect"].y1 <= y1
    # major ticks: x ticks are vertical 8-pt black segments at the panel's bottom axis; y ticks horizontal 8-pt at left axis
    xt = sorted({round(d["rect"].x0, 3) for d in dr if ins(d) and d.get("type") == "fs" and d["rect"].width == 0 and round(d["rect"].height) == 8})
    yt = sorted({round(d["rect"].y0, 3) for d in dr if ins(d) and d.get("type") == "fs" and d["rect"].height == 0 and round(d["rect"].width) == 8 and d["rect"].x0 < 100 and d["rect"].y0 <= ymain})
    xt = np.array(xt); yt = np.array(yt)[::-1]
    xs = np.polyfit(np.arange(len(xt)) * 2.0, xt, 1); ys = np.polyfit(np.arange(len(yt)) * 20.0, yt, 1)
    res = (np.max(np.abs(np.polyval(xs, np.arange(len(xt)) * 2.0) - xt)), np.max(np.abs(np.polyval(ys, np.arange(len(yt)) * 20.0) - yt)))
    X = lambda px: (px - xs[1]) / xs[0]; Y = lambda py: (py - ys[1]) / ys[0]
    rows = []
    for d in dr:
        if not ins(d) or d.get("type") != "fs" or d.get("fill") is None: continue
        k = rc(d["fill"]); r = d["rect"]
        if k not in COL or round(r.width) != COL[k][1]: continue
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if any(L[0] <= cx <= L[2] and L[1] <= cy <= L[3] for L in LEGS): continue
        bars = [b for b in dr if ins(b) and b.get("type") == "s" and rc(b.get("color")) == k and b["rect"].width == 0 and abs(b["rect"].x0 - cx) < 0.3 and b["rect"].y0 <= cy + 0.5 <= b["rect"].y1 + 1]
        if bars:
            b = bars[0]["rect"]; yc, eh = (b.y0 + b.y1) / 2, (b.y1 - b.y0) / 2
        else:
            yc, eh = cy, 0.0
        rows.append(dict(R_kpc=X(cx), V_kms=Y(yc), err_kms=eh / abs(ys[0]), tracer=COL[k][0], marker_vs_bar_kms=abs(Y(cy) - Y(yc)), nbar=len(bars)))
    rows.sort(key=lambda r: r["R_kpc"])
    return rows, xs, ys, res
A, xs, ys, res = panel(0, 340, 315)
B, _, _, resb = panel(480, 830, 795)
print(f"panel a: x {xs[0]:.4f} pt/kpc, y {ys[0]:.4f} pt per km/s, tick residuals {res[0]:.4f} / {res[1]:.4f} pt; {len(A)} points; panel b {len(B)} points")
print("max |panel a - panel b| (R, V):", max(abs(a['R_kpc'] - b['R_kpc']) for a, b in zip(A, B)), max(abs(a['V_kms'] - b['V_kms']) for a, b in zip(A, B)))
print("points without an error bar:", [round(r['R_kpc'], 2) for r in A if r['nbar'] == 0], "; max marker-vs-bar centre offset (km/s):", max(r['marker_vs_bar_kms'] for r in A if r['nbar']))
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["R_kpc", "V_kms", "err_kms", "tracer", "read_method"])
    for r in A: w.writerow([f"{r['R_kpc']:.4f}", f"{r['V_kms']:.3f}", f"{r['err_kms']:.3f}", r["tracer"], "vector path, Fig. 9a"])
