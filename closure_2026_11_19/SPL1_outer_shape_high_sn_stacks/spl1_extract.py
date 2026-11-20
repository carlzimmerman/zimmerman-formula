#!/usr/bin/env python3
"""SPL1 extraction (FROZEN_CRITERIA.md): reads plotted points straight from the papers' vector PDF figures (PyMuPDF drawing list,
no pixels). Log axes calibrated on tick marks paired with the printed tick values. Writes spl1_extracted.json, spl1_extract.out.
    python3 -I spl1_extract.py <dir with the arXiv sources>
No model is computed here."""
import os, sys, json, math, numpy as np, fitz
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.abspath(sys.argv[1]); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def near(c, ref, tol=0.02): return c is not None and len(c) == len(ref) and max(abs(a - b) for a, b in zip(c, ref)) <= tol
class LogAxis:
    def __init__(self, pix, val):
        pix = np.asarray(pix, float); lv = np.log10(np.asarray(val, float)); self.a, self.b = np.polyfit(pix, lv, 1)
        self.res = float(np.max(np.abs(self.a * pix + self.b - lv)))
    def __call__(self, p): return 10 ** (self.a * np.asarray(p, float) + self.b)
def lines(p, pred_draw):
    out = []
    for x in p.get_drawings():
        if not pred_draw(x): continue
        for it in x["items"]:
            if it[0] == "l": out.append((it[1].x, it[1].y, it[2].x, it[2].y))
    return out
def bar_err(ym, ytop, ybot, ax, ybottom_frame):
    """linear-symmetric bar: value at marker, err = half the linear span; if the lower end is clipped at the frame, use the upper half."""
    v, vt = float(ax(ym)), float(ax(ytop))
    clipped = ybot is None or ybot >= ybottom_frame - 0.3
    if clipped: return v, vt - v, True
    vb = float(ax(ybot)); return v, 0.5 * (vt - vb), False
RES = {}
# ------------------------------------------------------------------ KA: AMICO KiDS-1000 splashback, g_t (blue)
def ka():
    p = fitz.open(os.path.join(SRC, "x_2602.07114/Figures/measures_vs_models.pdf"))[0]; D = p.get_drawings()
    H = sorted({(round(x["rect"].x0, 1), round(x["rect"].y0, 1)) for x in D if x["type"] == "s" and near(x.get("color"), (0, 0, 0)) and abs(x["rect"].width - 279.0) < 1 and x["rect"].height < 0.5})
    xs = sorted({a for a, _ in H}); ys = sorted({b for _, b in H})
    cols = xs[:3]; rows = ys[:3]   # top edges of the three rows (frames share edges)
    P(f"KA frame x0 {cols}, y {ys}")
    tick_h = [(x["rect"].x0, x["rect"].y0) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].width - 3.5) < 0.2 and x["rect"].height < 0.1]
    tick_v = [(x["rect"].x0, x["rect"].y1, 1.0) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].height - 3.5) < 0.2 and x["rect"].width < 0.1]
    tick_m = [(x["rect"].x0, x["rect"].y1) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].height - 2.0) < 0.2 and x["rect"].width < 0.1]
    mk = [((x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2) for x in D if x["type"] == "fs" and near(x.get("fill"), (0, 0, 1)) and len(x["items"]) == 8 and x["items"][0][0] == "c" and x["rect"].width < 6]
    caps = [((x["rect"].x0 + x["rect"].x1) / 2, x["rect"].y0) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 1)) and len(x["items"]) == 1 and abs(x["rect"].width - 8.0) < 0.3 and x["rect"].height < 0.1]
    zr = ["[0.10,0.30)", "[0.30,0.45)", "[0.45,0.80]"]; lr = [["[20,40)", "[40,65)", "[65,210]"], ["[25,40)", "[40,65)", "[65,210]"], ["[30,45)", "[45,60)", "[60,210]"]]
    out = {}
    for i, y0 in enumerate(rows):
        y1 = ys[i + 1] if i + 1 < len(ys) else y0 + 181.2
        for j, x0 in enumerate(cols):
            x1 = x0 + 279.0; inp = lambda a, b: x0 - 0.5 <= a <= x1 + 0.5 and y0 - 0.5 <= b <= y1 + 0.5
            ty = sorted({round(b, 3) for a, b in tick_h if x0 - 0.5 <= a < x0 + 5 and y0 + 0.5 < b < y1 - 0.5})
            assert len(ty) == 4, ty
            yax = LogAxis(ty, [1.0, 0.1, 0.01, 0.001])
            tv = sorted({round(a, 3) for a, b, _ in tick_v if inp(a, b)}); tm = sorted({round(a, 3) for a, b in tick_m if inp(a, b)})
            assert len(tv) == 1 and len(tm) == 10, (tv, tm)
            xax = LogAxis([tv[0]] + tm, [1.0, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 2, 3, 4, 5])
            pts = sorted((a, b) for a, b in mk if x0 < a < x1 and y0 < b < y1)
            R, V, E, C = [], [], [], []
            for a, b in pts:
                cy = sorted(cb for ca, cb in caps if abs(ca - a) < 0.3 and y0 - 0.5 < cb < y1 + 0.5)
                top = cy[0] if cy and cy[0] < b else None; bot = cy[-1] if cy and cy[-1] > b else None
                v, e, cl = bar_err(b, top, bot, yax, y1)
                R.append(float(xax(a))); V.append(v); E.append(e); C.append(cl)
            key = f"z{zr[i]}|lam{lr[i][j]}"; out[key] = dict(R=R, y=V, err=E, clipped=C, x_res=xax.res, y_res=yax.res)
            P(f"KA {key}: {len(R)} points; axis residual x {xax.res:.1e} y {yax.res:.1e} dex; R {np.round(R, 3).tolist()}")
    return out
# ------------------------------------------------------------------ KB: AMICO KiDS-DR3 (Bellagamba+19), amplitude bins
def kb():
    p = fitz.open(os.path.join(SRC, "x_1810.02827/shear_prof_nov17_noh_01z03z045z06_corrz_clean_array.pdf"))[0]; D = p.get_drawings()
    blk = lines(p, lambda x: x["type"] == "s" and near(x.get("color"), (0, 0, 0)))
    ytk = sorted({round(b, 2) for a, b, c, d in blk if abs(b - d) < 1e-3 and abs(a - 36.0) < 0.1 and abs(c - 39.15) < 0.1})
    xtk = sorted({round(a, 2) for a, b, c, d in blk if abs(a - c) < 1e-3 and abs(b - 224.3) < 0.1 and d < 224.3})
    P(f"KB y ticks {ytk}; x ticks bottom {xtk}")
    rows = [(12.65, 83.2), (83.2, 153.75), (153.75, 224.3)]; W = 61.15; colx = [36.0 + W * k for k in range(5)]
    zr = ["[0.10,0.30)", "[0.30,0.45)", "[0.45,0.60)"]; ar = [["[0,1)", "[1,1.55)", "[1.55,2.05)", "[2.05,2.75)", "[2.75,6.5)"],
                                                            ["[0,1.15)", "[1.15,1.65)", "[1.65,2.3)", "[2.3,3)", "[3,6.5)"], ["[0,1.3)", "[1.3,1.8)", "[1.8,2.3)", "[2.3,6.5)"]]
    # x ticks of column 0 (0.2, 0.5, 1, 2) from the bottom row; other columns are shifted by W
    x0t = [a for a in xtk if a < 97]; assert len(x0t) == 4, x0t
    out = {}
    for i, (y0, y1) in enumerate(rows):
        yt = [b for b in ytk if y0 < b < y1]; assert len(yt) == 4, yt
        yax = LogAxis(sorted(yt), [1000, 100, 10, 1])
        for j in range(len(ar[i])):
            x0 = colx[j]; x1 = x0 + W; xax = LogAxis([a + W * j for a in x0t], [0.2, 0.5, 1, 2])
            mk = [(x["fill"], (x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2) for x in D if x["type"] == "f" and x.get("fill") and max(x["fill"]) > 0.01
                  and len(x["items"]) == 4 and abs(x["rect"].width - 2.2) < 0.2 and x0 < (x["rect"].x0 + x["rect"].x1) / 2 < x1 and y0 < (x["rect"].y0 + x["rect"].y1) / 2 < y1]
            col = mk[0][0]
            vb = [(a, min(b, d), max(b, d)) for a, b, c, d in lines(p, lambda x, col=col: x["type"] == "s" and near(x.get("color"), col) and len(x["items"]) < 60)
                  if abs(a - c) < 1e-3 and x0 < a < x1 and y0 - 1 < min(b, d) and abs(b - d) > 0.05]
            curve = [(a, b) for x in D if x["type"] == "s" and near(x.get("color"), col) and len(x["items"]) >= 60 for it in x["items"] if it[0] == "l"
                     for a, b in ((it[1].x, it[1].y),) if x0 <= a <= x1 and y0 <= b <= y1]
            R, V, E, C = [], [], [], []
            for _, a, b in sorted(mk, key=lambda t: t[1]):
                bars = [v for v in vb if abs(v[0] - a) < 0.3]
                top = min(v[1] for v in bars) if bars else None; bot = max(v[2] for v in bars) if bars else None
                vv, e, cl = bar_err(b, top, bot, yax, y1)
                R.append(float(xax(a))); V.append(vv); E.append(e); C.append(cl)
            cu = sorted(curve); key = f"z{zr[i]}|A{ar[i][j]}"
            out[key] = dict(R=R, y=V, err=E, clipped=C, x_res=xax.res, y_res=yax.res, curve_R=[float(xax(a)) for a, _ in cu], curve_y=[float(yax(b)) for _, b in cu])
            P(f"KB {key}: {len(R)} filled points; residual x {xax.res:.1e} y {yax.res:.1e}; R {np.round(R, 3).tolist()}; curve pts {len(cu)}")
    return out
# ------------------------------------------------------------------ DY: DES Y1 redMaPPer (McClintock+19)
def dy():
    p = fitz.open(os.path.join(SRC, "x_1805.00039/figures/y1_clust_grid.pdf"))[0]; D = p.get_drawings()
    fr = sorted({(round(x["rect"].x0, 1), round(x["rect"].y0, 1)) for x in D if x["type"] == "f" and near(x.get("fill"), (1, 1, 1)) and x["items"][0][0] == "re" and abs(x["rect"].width - 111.6) < 0.5})
    th = [(x["rect"].x0, x["rect"].x1, x["rect"].y0) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].width - 3.5) < 0.2 and x["rect"].height < 0.1]
    tv = [(x["rect"].x0, x["rect"].y0, x["rect"].y1) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].height - 3.5) < 0.2 and x["rect"].width < 0.1]
    mk = [((x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2) for x in D if x["type"] == "fs" and near(x.get("fill"), (0, 0, 0)) and len(x["items"]) == 8 and x["items"][0][0] == "c" and x["rect"].width < 4]
    caps = [((x["rect"].x0 + x["rect"].x1) / 2, x["rect"].y0) for x in D if x["type"] == "fs" and near(x.get("color"), (0, 0, 0)) and len(x["items"]) == 1 and abs(x["rect"].width - 6.0) < 0.3 and x["rect"].height < 0.1]
    red = [x for x in D if x["type"] == "s" and near(x.get("color"), (1, 0, 0))]
    zr = ["[0.2,0.35)", "[0.35,0.5)", "[0.5,0.65)"]; lr = ["[5,10)", "[10,14)", "[14,20)", "[20,30)", "[30,45)", "[45,60)", "[60,inf)"]
    xs = sorted({a for a, _ in fr}); ys = sorted({b for _, b in fr}); P(f"DY frames x {xs} y {ys}")
    out = {}
    for i, y0 in enumerate(ys):
        y1 = y0 + 110.88
        for j, x0 in enumerate(xs):
            x1 = x0 + 111.6
            ty = sorted({round(c, 2) for a, b, c in th if abs(b - x0) < 0.5 and y0 < c < y1})
            tx = sorted({round(a, 2) for a, b, c in tv if x0 < a < x1 and abs(b - y1) < 0.6})
            assert len(ty) == 4 and len(tx) == 3, (ty, tx)
            yax = LogAxis(ty, [1000, 100, 10, 1]); xax = LogAxis(tx, [0.1, 1, 10])
            pts = sorted((a, b) for a, b in mk if x0 < a < x1 and y0 < b < y1)
            R, V, E, C = [], [], [], []
            for a, b in pts:
                cy = sorted(cb for ca, cb in caps if abs(ca - a) < 0.3 and y0 - 0.5 < cb < y1 + 0.5)
                top = cy[0] if cy and cy[0] < b else None; bot = cy[-1] if cy and cy[-1] > b else None
                v, e, cl = bar_err(b, top, bot, yax, y1); R.append(float(xax(a))); V.append(v); E.append(e); C.append(cl)
            cu = sorted((it[1].x, it[1].y) for x in red for it in x["items"] if it[0] == "l" and x0 <= it[1].x <= x1 and y0 <= it[1].y <= y1 and x.get("dashes") in (None, "[] 0"))
            key = f"z{zr[i]}|lam{lr[j]}"
            out[key] = dict(R=R, y=V, err=E, clipped=C, x_res=xax.res, y_res=yax.res, curve_R=[float(xax(a)) for a, _ in cu], curve_y=[float(yax(b)) for _, b in cu])
            P(f"DY {key}: {len(R)} filled points; residual x {xax.res:.1e} y {yax.res:.1e}; R {np.round(R, 3).tolist()}; curve pts {len(cu)}")
    return out
RES["KA"] = ka(); RES["KB"] = kb(); RES["DY"] = dy()
json.dump(RES, open(os.path.join(HERE, "spl1_extracted.json"), "w"), indent=0)
open(os.path.join(HERE, "spl1_extract.out"), "w").write("\n".join(LOG) + "\n")
