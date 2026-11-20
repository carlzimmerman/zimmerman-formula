#!/usr/bin/env python3
"""CAG4 extraction (own reader, PyMuPDF drawing operators; no pixels).
Inputs (untrusted downloads, read as data only): _external_data/cag4/src (arXiv 2503.09952 source: figs/fig6.pdf, figs/fig12.pdf, the TeX table).
Outputs here: data_fig6_<bin>.csv (r [h70^-1 Mpc], DeltaSigma_+ [M_sun pc^-2, h70], err_lo, err_hi, sign), fig12_curves.json, clusters.csv, extract.json.
    python3 -I cag4_extract.py
Fig. 6 axes: x major ticks 0.1 (108.00), 1 (497.95), 3 (684.00) [log]; y major ticks 1e-3 (612.00) 1e-2 (448.41) 0.1 (284.83) 1 (121.24) [log],
y unit 10^15 h70 M_sun Mpc^-2 = 1000 h70 M_sun pc^-2."""
import os, re, json, math, numpy as np
import fitz
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(REPO, "_external_data", "cag4", "src")
OUT = {}
def logaxis(pairs):
    p, v = np.array(pairs, float).T; a, b = np.polyfit(p, np.log10(v), 1); res = float(np.max(np.abs(a * p + b - np.log10(v))))
    return (lambda q: 10 ** (a * np.asarray(q, float) + b)), res
def col(d, key):
    c = d.get(key); return None if c is None else tuple(round(v, 2) for v in c)
# ---------------------------------------------------------------- Fig. 6
def read_fig(path, xt, yt, colours, legend_box):
    page = fitz.open(path)[0]; X, xr = logaxis(xt); Y, yr = logaxis(yt); D = page.get_drawings()
    res = dict(xres=xr, yres=yr, sets={})
    for name, c in colours.items():
        mk, vb = [], []
        for d in D:
            if col(d, "color") != c: continue
            r = d["rect"]; cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            if legend_box[0] <= cx <= legend_box[2] and legend_box[1] <= cy <= legend_box[3]: continue
            it = d["items"]
            if d["type"] == "s" and len(it) == 1 and it[0][0] == "l" and abs(it[0][1].x - it[0][2].x) < 1e-3:
                vb.append((it[0][1].x, min(it[0][1].y, it[0][2].y), max(it[0][1].y, it[0][2].y)))
            elif d["type"] == "fs" and not (len(it) == 1 and it[0][0] == "l") and 5 < r.width < 12:
                mk.append((cx, cy, col(d, "fill") == (1.0, 1.0, 1.0)))
        rows = []
        for cx, cy, opn in sorted(mk):
            b = [q for q in vb if abs(q[0] - cx) < 0.05]
            if not b: raise SystemExit(f"no error bar for {name} marker at {cx:.2f}")
            _, yt_, yb_ = b[0]; clipped = yb_ >= 611.9
            v = float(Y(cy)) * 1e3; hi = float(Y(yt_)) * 1e3 - v; lo = v - (float(Y(yb_)) * 1e3 if not clipped else 0.0)
            rows.append(dict(r=float(X(cx)), ds=v * (-1 if opn else 1), err_hi=hi, err_lo=lo, open=opn, lower_clipped=bool(clipped)))
        res["sets"][name] = rows
    return res
f6 = os.path.join(SRC, "figs", "fig6.pdf")
XT6 = [(108.0, 0.1), (497.95, 1.0), (684.0, 3.0)]; YT6 = [(612.0, 1e-3), (448.41, 1e-2), (284.83, 0.1), (121.24, 1.0)]
COL = {"z_gt_0.4": (1.0, 0.0, 0.0), "z_0.2_0.4": (0.0, 0.0, 1.0), "z_0.1_0.2": (0.75, 0.0, 0.75), "poorfit": (0.0, 0.5, 0.0)}
R6 = read_fig(f6, XT6, YT6, COL, legend_box=(355, 80, 400, 200))
OUT["fig6"] = R6
for k, rows in R6["sets"].items():
    a = np.array([[q["r"], q["ds"], q["err_lo"], q["err_hi"], int(q["open"]), int(q["lower_clipped"])] for q in rows])
    np.savetxt(os.path.join(HERE, f"data_fig6_{k}.csv"), a, delimiter=",", fmt="%.6g",
               header="r_h70inv_Mpc_physical,DeltaSigma_h70_Msun_pc2 (negative = open marker),err_lo,err_hi,open,lower_bar_clipped")
# bin edges: horizontal bars of the blue set split 0.1-3 into 12 equal log bins (checked here)
page = fitz.open(f6)[0]; X6, _ = logaxis(XT6)
hb = sorted({round(it[1].x, 2) for d in page.get_drawings() if col(d, "color") == (0.0, 0.0, 1.0) and d["type"] == "s" for it in d["items"]
             if it[0] == "l" and abs(it[1].y - it[2].y) < 1e-3 and it[1].x < 690 and abs(it[1].x - it[2].x) > 40} |
            {round(it[2].x, 2) for d in page.get_drawings() if col(d, "color") == (0.0, 0.0, 1.0) and d["type"] == "s" for it in d["items"]
             if it[0] == "l" and abs(it[1].y - it[2].y) < 1e-3 and abs(it[1].x - it[2].x) > 40})
OUT["fig6_bin_edges"] = [float(X6(x)) for x in hb]
# ---------------------------------------------------------------- Fig. 12 curves (poor-fit stack; for the NFW code known-answer)
f12 = os.path.join(SRC, "figs", "fig12.pdf"); p12 = fitz.open(f12)[0]
tk = [d["items"][0] for d in p12.get_drawings() if d["type"] == "fs" and col(d, "color") == (0.0, 0.0, 0.0) and len(d["items"]) == 1 and d["items"][0][0] == "l"]
xmaj = sorted({round(i[1].x, 2) for i in tk if abs(i[1].x - i[2].x) < 1e-3 and abs(i[1].y - 612.0) < 0.1 and abs(abs(i[1].y - i[2].y) - 5) < 0.1})
ymaj = sorted({round(i[1].y, 2) for i in tk if abs(i[1].y - i[2].y) < 1e-3 and abs(i[1].x - 108.0) < 0.1 and abs(abs(i[1].x - i[2].x) - 5) < 0.1})
OUT["fig12_major_ticks"] = dict(x=xmaj, y=ymaj)
X12, xr12 = logaxis(list(zip(xmaj, [0.1, 1.0, 3.0]))); Y12, yr12 = logaxis(list(zip(sorted(ymaj, reverse=True), [1e-3, 1e-2, 0.1, 1.0])))
curves = {}
for d in p12.get_drawings():
    if d["type"] == "s" and len(d["items"]) > 5:
        pts = [(it[1].x, it[1].y) for it in d["items"]] + [(d["items"][-1][-1].x, d["items"][-1][-1].y)]
        pts = [(x, y) for x, y in pts if 108 <= x <= 684 and 72 <= y <= 612]
        key = {(0.0, 0.5, 0.0): "green_single_NFW", (1.0, 0.0, 0.0): "red_total", (0.75, 0.0, 0.75): "magenta_NFW_component", (0.0, 0.0, 1.0): "blue_surroundings"}[col(d, "color")]
        curves[key] = [(float(X12(x)), float(Y12(y)) * 1e3) for x, y in pts]
OUT["fig12"] = dict(xres=xr12, yres=yr12, curves=curves)
# ---------------------------------------------------------------- Table (cluster list) and eRASS1 match
T = open(os.path.join(SRC, "aa53708-25corr.tex")).read().split("\n")
i0 = next(i for i, l in enumerate(T) if "label{table:cog1}" in l); i1 = next(i for i, l in enumerate(T) if "tablefoottext{a}" in l)
body = "\n".join(T[i0:i1])
def num(s):
    m = re.search(r"\$\s*([0-9.]+)", s); return float(m.group(1)) if m else float("nan")
cl = []
for r in re.split(r"\n\s*(?=J\d{6}\.\d[+-]\d{6})", body):
    m = re.match(r"\s*(J\d{6}\.\d[+-]\d{6})(\S*)", r)
    if not m: continue
    c = [x.strip() for x in r.split("&")]
    flag = "misassociation" if "{*}" in m.group(2) else "poorfit" if "natural" in m.group(2) else "other"
    cl.append(dict(name=m.group(1), flag=flag, z=num(c[2]), lam=num(c[3]), M500WL=num(c[4]), M200WL=num(c[5]), c200WL=num(c[6])))
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
idx = {str(s).strip().replace("1eRASS ", ""): k for k, s in enumerate(E["NAME"])}
for c in cl:
    k = idx.get(c["name"])
    c["in_primary"] = k is not None
    if k is not None:
        c.update(z_cat=float(E["BEST_Z"][k]), MGAS500=float(E["MGAS500"][k]) * 1e11, MGAS500_L=float(E["MGAS500_L"][k]) * 1e11, MGAS500_H=float(E["MGAS500_H"][k]) * 1e11,
                 M500cat=float(E["M500"][k]) * 1e13, R500cat_kpc=float(E["R500"][k]))
    z = c["z"]; c["bin"] = "" if c["flag"] != "other" else ("z_gt_0.4" if z > 0.4 else "z_0.2_0.4" if z > 0.2 else "z_0.1_0.2" if z > 0.1 else "z_le_0.1")
keys = ["name", "flag", "bin", "z", "lam", "M500WL", "M200WL", "c200WL", "in_primary", "z_cat", "MGAS500", "MGAS500_L", "MGAS500_H", "M500cat", "R500cat_kpc"]
with open(os.path.join(HERE, "clusters.csv"), "w") as fh:
    fh.write(",".join(keys) + "\n")
    for c in cl: fh.write(",".join(str(c.get(k, "")) for k in keys) + "\n")
OUT["clusters"] = dict(n=len(cl), flags={f: sum(c["flag"] == f for c in cl) for f in ("other", "poorfit", "misassociation")},
                       bins={b: sum(c["bin"] == b for c in cl) for b in ("z_gt_0.4", "z_0.2_0.4", "z_0.1_0.2", "z_le_0.1")},
                       unmatched=[c["name"] for c in cl if not c["in_primary"]],
                       other_missing_mgas=[c["name"] for c in cl if c["flag"] == "other" and (not c["in_primary"] or not c.get("MGAS500", 0) > 0)],
                       max_dz=max(abs(c["z"] - c["z_cat"]) for c in cl if c["in_primary"]))
json.dump(OUT, open(os.path.join(HERE, "extract.json"), "w"), indent=1)
print("fig6 calibration residual (dex): x %.1e y %.1e" % (R6["xres"], R6["yres"]))
print("fig6 bin edges (h70^-1 Mpc):", np.round(OUT["fig6_bin_edges"], 4).tolist())
for k, rows in R6["sets"].items():
    print(k, "n", len(rows))
    for q in rows: print("   r %.3f  DS %8.2f  -%.2f +%.2f%s%s" % (q["r"], q["ds"], q["err_lo"], q["err_hi"], "  open(neg)" if q["open"] else "", "  lower clipped" if q["lower_clipped"] else ""))
print("fig12 calibration residual: x %.1e y %.1e; curves" % (xr12, yr12), {k: len(v) for k, v in curves.items()})
print("clusters:", json.dumps(OUT["clusters"]))
