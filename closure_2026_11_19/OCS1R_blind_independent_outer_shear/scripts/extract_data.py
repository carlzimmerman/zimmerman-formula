#!/usr/bin/env python3
"""OCS1R extraction: Delta Sigma points from the vector PDF figures in the arXiv sources (no tables are published).
Method: PyMuPDF get_drawings(); axes calibrated on the major tick marks (log axes, two or more ticks each, residual of the
linear fit in pt reported); data = filled circle markers (centre of the marker bbox); errors = vertical error-bar line
ends (same colour, same x). Error bars cut off at the page edge (lower end below the log axis) are flagged and the upper
end is used (symmetric linear errors assumed, as both papers plot symmetric errors).
Usage: python3 -I extract_data.py <ACT fig7.pdf> <Planck single_mass_bin_NFW_vs_DE.pdf> <outdir>"""
import sys, json, fitz, numpy as np
act_pdf, pl_pdf, out = sys.argv[1:4]
def calib(px, val):
    px = np.asarray(px, float); lv = np.log10(np.asarray(val, float)); A = np.vstack([px, np.ones_like(px)]).T
    (a, b), *_ = np.linalg.lstsq(A, lv, rcond=None); res = lv - (a * px + b); return a, b, float(np.max(np.abs(res)) / abs(a)) if len(px) > 2 else 0.0
def same(c1, c2): return c1 is not None and c2 is not None and max(abs(x - y) for x, y in zip(c1, c2)) < 1e-3
R = {}; KX = []
# ---------------- ACT x HSC-Y3, fig7: three redshift panels
D = fitz.open(act_pdf)[0].get_drawings()
COL = {"blue": (0.21568627655506134, 0.4941176474094391, 0.7215686440467834), "orange": (1.0, 0.49803921580314636, 0.0), "green": (0.3019607961177826, 0.686274528503418, 0.29019609093666077)}
PAN = [dict(name="z0.092-0.445", x0=112.68, x1=575.64), dict(name="z0.445-0.695", x0=673.74, x1=1136.7), dict(name="z0.695-1.180", x0=1234.81, x1=1697.77)]
GRAY = (0.15001145005226135,) * 3
for p in PAN:
    xt = sorted({round(d["rect"].x0, 2) for d in D if same(d.get("color"), GRAY) and abs((d.get("width") or 0) - 1.0) < 1e-6 and len(d["items"]) == 1 and abs(d["rect"].y0 - 371.35) < 0.01 and abs(d["rect"].y1 - 377.35) < 0.01 and p["x0"] - 1 <= d["rect"].x0 <= p["x1"] + 1})
    yt = sorted({round(d["rect"].y0, 2) for d in D if same(d.get("color"), GRAY) and abs((d.get("width") or 0) - 1.0) < 1e-6 and len(d["items"]) == 1 and abs(d["rect"].x1 - p["x0"]) < 0.01 and d["rect"].y0 < 371.35 and abs(d["rect"].y1 - d["rect"].y0) < 0.01})
    yr = sorted({round(d["rect"].y0, 2) for d in D if same(d.get("color"), GRAY) and abs((d.get("width") or 0) - 1.0) < 1e-6 and len(d["items"]) == 1 and abs(d["rect"].x1 - p["x0"]) < 0.01 and d["rect"].y0 > 422 and abs(d["rect"].y1 - d["rect"].y0) < 0.01})
    assert len(xt) == 4 and len(yt) == 5 and len(yr) == 3, (p["name"], xt, yt, yr)
    ax, bx, ex = calib(xt, [0.1, 1, 10, 100]); ay, by, ey = calib(yt[::-1], [0.1, 1, 10, 100, 1000])
    ry = np.polyfit(yr, [2.5, 0.0, -2.5], 1)
    leg = [d["rect"] for d in D if d.get("fill") == (1.0, 1.0, 1.0) and d.get("color") is not None and abs((d.get("width") or 0) - 0.3) < 1e-6 and p["x0"] < d["rect"].x0 < p["x1"]]
    inleg = lambda x, y: any(r.x0 <= x <= r.x1 and r.y0 <= y <= r.y1 for r in leg)
    ck = [k for k, c in COL.items() if any(same(d.get("fill"), c) and p["x0"] < d["rect"].x0 < p["x1"] for d in D)]; assert len(ck) == 1; c = COL[ck[0]]
    mk = [d["rect"] for d in D if same(d.get("fill"), c) and same(d.get("color"), (0.0, 0.0, 0.0)) and abs(d["rect"].width - 10) < 0.5 and abs(d["rect"].height - 10) < 0.5]
    top = sorted([((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2) for r in mk if (r.y0 + r.y1) / 2 < 371.35 and p["x0"] < r.x0 < p["x1"] and not inleg((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)])
    bot = sorted([((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2) for r in mk if (r.y0 + r.y1) / 2 > 422 and p["x0"] < r.x0 < p["x1"]])
    bars = [d["rect"] for d in D if same(d.get("color"), c) and abs((d.get("width") or 0) - 2.0) < 1e-6 and len(d["items"]) == 1 and abs(d["rect"].x0 - d["rect"].x1) < 0.01]
    line = [d for d in D if same(d.get("color"), c) and abs((d.get("width") or 0) - 4.0) < 1e-6 and len(d["items"]) > 5][0]
    mx = []; my = []
    for it in line["items"]:
        for q in it[1:]:
            if hasattr(q, "x"): mx.append(q.x); my.append(q.y)
    mx, my = np.array(mx), np.array(my); o = np.argsort(mx); mx, my = mx[o], my[o]
    pts = []
    for (x, y) in top:
        b = [r for r in bars if abs(r.x0 - x) < 0.05 and r.y0 < 371.35]; assert len(b) == 1, (x, y, len(b))
        b = b[0]; clipped = b.y1 > 371.35
        lr = ax * x + bx; ld = ay * y + by; up = 10 ** (ay * b.y0 + by); dn = None if clipped else 10 ** (ay * b.y1 + by)
        DS = 10 ** ld; pts.append(dict(R=10 ** lr, DS=DS, err_up=up - DS, err_dn=(DS - dn) if dn is not None else None, clipped=bool(clipped)))
        if not clipped: KX.append(abs(np.log10((up + dn) / 2) - ld))
    res = [dict(R=10 ** (ax * x + bx), resid=float(np.polyval(ry, y))) for (x, y) in bot]
    mod = dict(R=(10 ** (ax * mx + bx)).tolist(), DS=(10 ** (ay * my + by)).tolist())
    R["ACT|" + p["name"]] = dict(points=pts, resid_panel=res, model_bestfit=mod, calib=dict(x_resid_pt=ex, y_resid_pt=ey, pt_per_dex_x=1 / ax, pt_per_dex_y=-1 / ay), colour=ck[0])
# ---------------- Planck x HSC-Y3, single-mass-bin figure (random-subtracted stack, z_stack 0.25)
D = fitz.open(pl_pdf)[0].get_drawings(); BL = (0.0, 0.0, 0.0)
xt = sorted({round(d["rect"].x0, 2) for d in D if same(d.get("color"), BL) and abs((d.get("width") or 0) - 0.8) < 1e-6 and abs(d["rect"].y1 - 317.4) < 0.01 and abs(d["rect"].y0 - 311.4) < 0.01})
yt = sorted({round(d["rect"].y0, 2) for d in D if same(d.get("color"), BL) and abs((d.get("width") or 0) - 0.8) < 1e-6 and abs(d["rect"].x0 - 74.26) < 0.01 and abs(d["rect"].x1 - 80.26) < 0.01})
assert len(xt) == 2 and len(yt) == 3, (xt, yt)
ax, bx, ex = calib(xt, [1, 10]); ay, by, ey = calib(yt[::-1], [1, 10, 100])
# minor ticks as an independent calibration check (2..9 x 10^k)
xm = sorted({round(d["rect"].x0, 2) for d in D if same(d.get("color"), BL) and abs((d.get("width") or 0) - 0.6) < 1e-6 and abs(d["rect"].y1 - 317.4) < 0.01})
mk = sorted([((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2) for d in D if same(d.get("fill"), BL) and len(d["items"]) == 8 and d["items"][0][0] == "c"])
mk = [m for m in mk if not (m[0] < 110 and m[1] > 285)]                     # legend marker ('Stacked', lower left)
bars = [d["rect"] for d in D if same(d.get("color"), BL) and abs((d.get("width") or 0) - 1.4) < 1e-6 and abs(d["rect"].x0 - d["rect"].x1) < 0.01]
pts = []
for (x, y) in mk:
    b = [r for r in bars if abs(r.x0 - x) < 0.05]; assert len(b) == 1, (x, len(b)); b = b[0]
    DS = 10 ** (ay * y + by); up = 10 ** (ay * b.y0 + by); dn = 10 ** (ay * b.y1 + by)
    pts.append(dict(R=10 ** (ax * x + bx), DS=DS, err_up=up - DS, err_dn=DS - dn, clipped=False))
    KX.append(abs(np.log10((up + dn) / 2) - (ay * y + by)))
cur = {}
for nm, cc in (("NFW_free_Mc", (0.12156862765550613, 0.46666666865348816, 0.7058823704719543)), ("DarkEmu_freeM", (1.0, 0.49803921580314636, 0.054901961237192154))):
    dd = [d for d in D if same(d.get("color"), cc) and len(d["items"]) > 5][0]; xs = []; ys = []
    for it in dd["items"]:
        for q in it[1:]:
            if hasattr(q, "x"): xs.append(q.x); ys.append(q.y)
    xs, ys = np.array(xs), np.array(ys); o = np.argsort(xs); cur[nm] = dict(R=(10 ** (ax * xs[o] + bx)).tolist(), DS=(10 ** (ay * ys[o] + by)).tolist())
mres = [abs(10 ** (ax * x + bx) / v - 1) for x in xm for v in [10 ** round(np.log10(10 ** (ax * x + bx)) - np.log10(round(10 ** (ax * x + bx) / 10 ** np.floor(np.log10(10 ** (ax * x + bx)))))) * round(10 ** (ax * x + bx) / 10 ** np.floor(np.log10(10 ** (ax * x + bx))))]]
R["Planck|z0.25"] = dict(points=pts, models=cur, calib=dict(x_resid_pt=ex, y_resid_pt=ey, pt_per_dex_x=1 / ax, pt_per_dex_y=-1 / ay, minor_tick_max_frac_err=float(max(mres))))
R["K_EXT2_bar_midpoint_vs_marker_max_dex"] = float(max(KX)); print("K-EXT2 linear midpoint of error bar vs marker centre, max |d| dex:", max(KX))
json.dump(R, open(out + "/ocs1r_extracted.json", "w"), indent=1)
for k, v in R.items():
    if not isinstance(v, dict): continue
    print(k, "calib", {a: round(b, 4) for a, b in v["calib"].items()})
    for q in v["points"]: print(f"   R {q['R']:8.4f}  DS {q['DS']:9.4f}  +{q['err_up']:.4f} -{q['err_dn'] if q['err_dn'] is None else round(q['err_dn'], 4)} {'CLIPPED' if q['clipped'] else ''}")
    if "resid_panel" in v: print("   resid panel:", " ".join(f"{q['R']:.3f}:{q['resid']:+.2f}" for q in v["resid_panel"]))
