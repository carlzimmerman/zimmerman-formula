"""U320: read the composite Sigma_gas(R) profile (paper's Fig. 'combined_gas_massdens', arXiv 2611.15528) from the
figure's VECTOR paths (marker and error-bar coordinates in the PDF; no pixel reading). Axis calibration from the tick
marks: x ticks 0 kpc at 44.4 pt, 2 kpc at 117.1 pt ...; y ticks 0 at 284.4 pt, 5 Msun/pc^2 at 224.8 pt ...
Writes inputs/sigma_gas_fig.csv (R_kpc, Sigma_gas_Msun_pc2 [paper: HI x 1.36, deprojected], err, cube)."""
import sys, csv, fitz, numpy as np
src, out = sys.argv[1], sys.argv[2]
p = fitz.open(src)[0]; dr = p.get_drawings()
# axis calibration from tick lines (type 'fs', black, zero-width/height)
xt = sorted({round(d["rect"].x0, 3) for d in dr if d.get("type") == "fs" and d["rect"].width == 0 and d["rect"].y1 > 280 and d["rect"].height > 5})
yt = sorted({round(d["rect"].y0, 3) for d in dr if d.get("type") == "fs" and d["rect"].height == 0 and d["rect"].x0 < 45 and d["rect"].width > 5})
xt = np.array(xt); yt = np.array(yt)[::-1]       # bottom (0) to top (20)
xs = np.polyfit(np.arange(len(xt)) * 2.0, xt, 1); ys = np.polyfit(np.arange(len(yt)) * 5.0, yt, 1)
resx = np.max(np.abs(np.polyval(xs, np.arange(len(xt)) * 2.0) - xt)); resy = np.max(np.abs(np.polyval(ys, np.arange(len(yt)) * 5.0) - yt))
X = lambda px: (px - xs[1]) / xs[0]; Y = lambda py: (py - ys[1]) / ys[0]
def key(c): return {(0.0, 0.0, 0.0): "r00_t00", (0.0, 0.502, 0.502): "r05_t60", (1.0, 0.549, 0.0): "r10_t90"}.get(tuple(round(v, 3) for v in c))
marks = [d for d in dr if d.get("type") == "fs" and d.get("fill") is not None and d["rect"].width > 8 and d["rect"].width < 16 and d["rect"].x0 > 40 and not (d["rect"].x0 > 300 and d["rect"].y1 < 90)]
bars = [d for d in dr if d.get("type") == "s" and d["rect"].width == 0 and d["rect"].height > 0 and 44.5 < d["rect"].x0 < 490 and d["rect"].height < 200]
rows = []
for m in marks:
    cx, cy = (m["rect"].x0 + m["rect"].x1) / 2, (m["rect"].y0 + m["rect"].y1) / 2
    b = min(bars, key=lambda d: abs(d["rect"].x0 - cx))
    assert abs(b["rect"].x0 - cx) < 0.3, (cx, b["rect"])
    cyb = (b["rect"].y0 + b["rect"].y1) / 2
    rows.append((X(cx), Y(cyb), (b["rect"].height / 2) / abs(ys[0]), key(m["fill"]), Y(cy)))
rows.sort()
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["R_kpc", "Sigma_gas_Msun_pc2", "err", "cube", "marker_centre_Sigma"])
    for r in rows: w.writerow([f"{r[0]:.4f}", f"{r[1]:.4f}", f"{r[2]:.4f}", r[3], f"{r[4]:.4f}"])
print(f"x scale {xs[0]:.4f} pt/kpc (tick residual {resx:.3f} pt); y scale {ys[0]:.4f} pt per Msun/pc^2 (residual {resy:.3f} pt); {len(rows)} points")
print("max |bar centre - marker centre| (Msun/pc^2):", max(abs(r[1] - r[4]) for r in rows))
