"""KXR1 test 1 extraction (AMENDMENTS A2): reads the vector figures of Kleinebreil et al. 2025 (arXiv 2402.08456) from the arXiv
source in _external_data/kxr1/k24 (argv[1] = its unpacked folder). No pixels: error-bar line segments from the PDF drawing list
(value = bar midpoint, sigma = half length), axes calibrated on tick marks matched to their printed labels.
Writes k24_extracted.json here. Usage: python -I kxr1_k24_extract.py <unpacked source dir>"""
import os, sys, json, numpy as np, fitz
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = sys.argv[1]; OUT = {}
def lines(p, color, tol=0.005):
    o = []
    for x in p.get_drawings():
        c = x.get("color")
        if c is None or max(abs(a - b) for a, b in zip(c, color)) > tol or x["type"] != "s" or len(x["items"]) != 1 or x["items"][0][0] != "l": continue
        a, b = x["items"][0][1], x["items"][0][2]; o.append((a.x, a.y, b.x, b.y))
    return o
def tick_segs(p):
    o = []
    for x in p.get_drawings():
        if len(x["items"]) == 1 and x["items"][0][0] == "l":
            a, b = x["items"][0][1], x["items"][0][2]; L = abs(a.x - b.x) + abs(a.y - b.y)
            if L < 6: o.append((a.x, a.y, b.x, b.y, L))
    return o
def spans(p):
    o = []
    for b in p.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]: o.append((s["bbox"], s["text"].strip()))
    return o
def fit(pix, val):
    a, b = np.polyfit(pix, val, 1); return a, b, float(np.max(np.abs(a * np.asarray(pix) + b - np.asarray(val))))
# ================================================================ (a) stacked g_t, goodness_of_fit_KIDSalone.pdf
p = fitz.open(os.path.join(SRC, "Images", "goodness_of_fit_KIDSalone.pdf"))[0]; T = tick_segs(p); SP = spans(p)
vt = [t for t in T if abs(t[0] - t[2]) < 1e-3]; ht = [t for t in T if abs(t[1] - t[3]) < 1e-3]
# panel frames: columns split at the shared x edges, rows at the shared y edges (from the frame rectangles' tick rows)
COLX = [(48, 245), (245, 441), (441, 640)]; ROWY = [(0, 117), (117, 226), (226, 336)]
def col_of(x): return next(i for i, (a, b) in enumerate(COLX) if a <= x < b)
def row_of(y): return next(i for i, (a, b) in enumerate(ROWY) if a <= y < b)
# x calibration per column: labels at the bottom row (y > 330), log axis, matched to the nearest bottom vertical tick
XC = {}
for ci in range(3):
    labs = [(0.5 * (bb[0] + bb[2]), float(t)) for bb, t in SP if bb[1] > 330 and t.replace(".", "").isdigit() and COLX[ci][0] <= 0.5 * (bb[0] + bb[2]) < COLX[ci][1]]
    bt = [t for t in vt if max(t[1], t[3]) > 330 and COLX[ci][0] <= t[0] < COLX[ci][1]]
    px = [min(bt, key=lambda t: abs(t[0] - lx))[0] for lx, _ in labs]; dpx = [abs(min(bt, key=lambda t: abs(t[0] - lx))[0] - lx) for lx, _ in labs]
    a, b, r = fit(px, np.log10([v for _, v in labs])); XC[ci] = (a, b); OUT.setdefault("calib", {})[f"x col{ci}"] = dict(labels=[v for _, v in labs], tick_px=px, label_tick_offset_px=dpx, resid_dex=r)
YC = {}
for ri in range(3):
    labs = [(0.5 * (bb[1] + bb[3]), float(t)) for bb, t in SP if bb[0] < 45 and t.startswith("0.0") and ROWY[ri][0] <= 0.5 * (bb[1] + bb[3]) < ROWY[ri][1]]
    lt = [t for t in ht if min(t[0], t[2]) < 52 and ROWY[ri][0] <= t[1] < ROWY[ri][1]]
    py = [min(lt, key=lambda t: abs(t[1] - ly))[1] for ly, _ in labs]
    a, b, r = fit(py, [v for _, v in labs]); YC[ri] = (a, b); OUT["calib"][f"y row{ri}"] = dict(labels=[v for _, v in labs], tick_px=py, resid=r)
COL = {"tomo3": (0.001, 0.0, 0.014), "tomo4": (0.55, 0.161, 0.506), "tomo5": (0.995, 0.624, 0.427)}; ZB = ["0.1-0.3", "0.3-0.5", "0.5-0.8"]
GT = {}
for tb, c in COL.items():
    for x0, y0, x1, y1 in lines(p, c):
        if abs(x0 - x1) > 1e-3 or abs(y0 - y1) < 0.5: continue
        ci, ri = col_of(x0), row_of(0.5 * (y0 + y1)); a, b = XC[ci]; ay, by = YC[ri]
        th = 10 ** (a * x0 + b); g = ay * 0.5 * (y0 + y1) + by; s = abs(ay * (y1 - y0)) / 2
        GT.setdefault(f"{tb}|{ZB[ci]}", []).append((th, g, s))
for k in GT: GT[k] = sorted(GT[k])
OUT["gt"] = {k: [dict(theta_arcmin=t, gt=g, sig=s) for t, g, s in v] for k, v in GT.items()}
OUT["gt_counts"] = {k: len(v) for k, v in GT.items()}
# ================================================================ (b) survey differences, comp_KiDS_{HSC,DES}_means.pdf
for sv in ("HSC", "DES"):
    p = fitz.open(os.path.join(SRC, "Images", f"comp_KiDS_{sv}_means.pdf"))[0]; T = tick_segs(p); SP = spans(p)
    vt = [t for t in T if abs(t[0] - t[2]) < 1e-3]; ht = [t for t in T if abs(t[1] - t[3]) < 1e-3]
    ymax_axis = max(t[1] for t in vt) if vt else None
    xl = [(0.5 * (bb[0] + bb[2]), float(t)) for bb, t in SP if bb[1] > 245 and t.replace(".", "").replace("-", "").replace("−", "").isdigit()]
    yl = [(0.5 * (bb[1] + bb[3]), float(t.replace("−", "-"))) for bb, t in SP if bb[2] < 75 and t.replace(".", "").replace("-", "").replace("−", "").isdigit()]
    y0 = next(y for y, v in yl if v == 0.0); yl = [(y, -v if y > y0 + 1 else v) for y, v in yl]   # minus signs are drawn as paths: below 0.0 = negative
    bx = [t for t in vt if max(t[1], t[3]) > 240]; ly_ = [t for t in ht if min(t[0], t[2]) < 90]
    px = [min(bx, key=lambda t: abs(t[0] - x))[0] for x, _ in xl]; py = [min(ly_, key=lambda t: abs(t[1] - y))[1] for y, _ in yl]
    ax, bxx, rx = fit(px, [v for _, v in xl]); ay, byy, ry = fit(py, [v for _, v in yl])
    OUT["calib"][f"{sv} x"] = dict(labels=[v for _, v in xl], resid=rx); OUT["calib"][f"{sv} y"] = dict(labels=[v for _, v in yl], resid=ry)
    cols = {}
    for x in p.get_drawings():
        c = x.get("color")
        if c is None or x["type"] != "s": continue
        key = tuple(round(v, 3) for v in c)
        if key in ((0.0, 0.0, 0.0), (0.69, 0.69, 0.69), (0.8, 0.8, 0.8)) or (abs(key[0] - key[1]) < 0.01 and abs(key[1] - key[2]) < 0.01): continue
        for it in x["items"]:
            if it[0] == "l" and abs(it[1].x - it[2].x) < 1e-3 and abs(it[1].y - it[2].y) > 0.5 and 75 < it[1].x < 400 and max(it[1].y, it[2].y) < 260:
                cols.setdefault(key, []).append((it[1].x, it[1].y, it[2].y))
    pts = {}
    for key, v in cols.items():
        v = sorted(set((round(a, 3), round(min(b, c), 3), round(max(b, c), 3)) for a, b, c in v))
        pts[str(key)] = [dict(R_Mpc_h=float(ax * a + bxx), rel=float(ay * 0.5 * (b + c) + byy), sig=float(abs(ay) * (c - b) / 2)) for a, b, c in v]
    OUT[f"diff_{sv}"] = pts
json.dump(OUT, open(os.path.join(HERE, "k24_extracted.json"), "w"), indent=1, default=float)
print(json.dumps(OUT["calib"], default=float)); print(OUT["gt_counts"])
for sv in ("HSC", "DES"): print(sv, {k: len(v) for k, v in OUT[f"diff_{sv}"].items()})
