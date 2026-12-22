#!/usr/bin/env python3
"""CLD06 step 3: posteriors of the KiDS, DES and HSC count-rate relations read off the KiDS paper's vector figure: marginals from the diagonal panels, correlations from the filled contours.
    python3 -I cld06_post.py -> post.json, post.out.   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, re
import numpy as np, fitz
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); pg = fitz.open(os.path.join(REPO, "_external_data", "ocs1", "src_2402.08456", "Images", "SR_posterior_all.pdf"))[0]; D = pg.get_drawings(); L = []; RES = {}
def P(s=""): print(s, flush=True); L.append(s)
col = lambda c: None if c is None else tuple(round(float(x), 2) for x in c); X = [30.9, 112.0, 193.2, 274.3, 355.5, 436.6]; Y = [7.2, 86.3, 165.3, 244.4, 323.4, 402.5]; PAR = ["A", "B", "F", "G", "S"]
LIGHT = {"DES": (0.32, 0.67, 0.91), "HSC": (1.0, 0.7, 0.25), "KiDS": (0.37, 0.83, 0.37)}; DARK = {"DES": (0.12, 0.47, 0.71), "HSC": (1.0, 0.5, 0.05), "KiDS": (0.17, 0.63, 0.17)}
TAB = {"KiDS": dict(A=(1.77, .42), B=(1.68, .27), F=(1.57, 1.74), G=(-2.60, 1.45), S=None), "DES": dict(A=(.88, .20), B=(1.62, .14), F=(-.85, .93), G=(-.32, .69), S=(.61, .19)), "HSC": dict(A=(.77, .32), B=(1.65, .34), F=(1.20, 1.66), G=(-1.24, 1.60), S=(.72, .25))}
# tick marks along the bottom edge -> data values; spacing between major ticks from the labels
LAB = {"A": (.6, 1.2, 1.8, 2.4), "B": (1.2, 1.8, 2.4, 3.0), "F": (-4, -2, 0, 2, 4), "G": (-4, -2, 0, 2), "S": (.4, .8, 1.2, 1.6)}; AX = {}
bot = [d["items"][0] for d in D if d["type"] in ("fs", "s") and len(d["items"]) == 1 and d["items"][0][0] == "l"]
for j, p in enumerate(PAR):
    xs = sorted({round(q[1].x, 2) for q in bot if abs(q[1].x - q[2].x) < .01 and abs(q[1].y - q[2].y) < 6 and min(abs(q[1].y - Y[5]), abs(q[2].y - Y[5])) < .6 and X[j] + .5 < q[1].x < X[j + 1] - .5}); AX[p] = xs
def poly(d):
    pts = []
    for it in d["items"]:
        if it[0] == "l": pts += [(it[1].x, it[1].y), (it[2].x, it[2].y)]
        elif it[0] == "c": pts += [(it[1].x, it[1].y), (it[4].x, it[4].y)]
    o = [pts[0]]; [o.append(q) for q in pts[1:] if q != o[-1]]; return np.array(o)
def where(P_): c = P_.mean(0); j = int(np.searchsorted(X, c[0]) - 1); i = int(np.searchsorted(Y, c[1]) - 1); return i, j
P("tick marks found (page x) per parameter: " + "; ".join(f"{p} {AX[p]}" for p in PAR))
VAL = {}
for j, p in enumerate(PAR):
    f = np.polyfit(AX[p], LAB[p], 1); VAL[p] = f; assert np.abs(np.polyval(f, AX[p]) - LAB[p]).max() < .02 * (LAB[p][-1] - LAB[p][0])
RNG = {p: (float(np.polyval(VAL[p], X[j])), float(np.polyval(VAL[p], X[j + 1]))) for j, p in enumerate(PAR)}; P("panel ranges: " + "; ".join(f"{p} {a:.2f} to {b:.2f}" for p, (a, b) in RNG.items()))
xv = lambda p, x: np.polyval(VAL[p], x); yv = lambda p, y: RNG[p][0] + (Y[PAR.index(p) + 1] - y) / (Y[PAR.index(p) + 1] - Y[PAR.index(p)]) * (RNG[p][1] - RNG[p][0])
def mom(q):
    """centroid and second moments of the area inside a polygon"""
    x, y = q[:, 0], q[:, 1]; x2, y2 = np.roll(x, -1), np.roll(y, -1); c = x * y2 - x2 * y; A = c.sum() / 2; mx, my = ((x + x2) * c).sum() / 6 / A, ((y + y2) * c).sum() / 6 / A; xx = ((x * x + x * x2 + x2 * x2) * c).sum() / 12 / A - mx * mx; yy = ((y * y + y * y2 + y2 * y2) * c).sum() / 12 / A - my * my; xy = ((x * y2 + 2 * x * y + 2 * x2 * y2 + x2 * y) * c).sum() / 24 / A - mx * my; return mx, my, xx, yy, xy
MARG, COR = {n: {} for n in LIGHT}, {n: np.eye(5) for n in LIGHT}
for d in D:
    fc = col(d.get("fill"))
    if d["type"] not in ("f", "fs") or fc not in list(LIGHT.values()) + list(DARK.values()): continue
    q = poly(d); i, j = where(q); n = [m for m in LIGHT if fc in (LIGHT[m], DARK[m])][0]
    if i == j and fc == LIGHT[n]:                                        # histogram / smooth curve closed along the base line
        base = q[:, 1].max(); o = q[q[:, 1] < base + 1]; x = o[:, 0]; h = base - o[:, 1]; u = np.argsort(x, kind="stable"); x, h = x[u], h[u]; g = np.unique(x); H = np.array([h[x == a].max() for a in g]); v = xv(PAR[j], g); G = np.linspace(v[0], v[-1], 400); pdf = np.interp(G, v, H); pdf /= pdf.sum(); MARG[n][PAR[j]] = (G, pdf)
    if i != j and fc == DARK[n]: Q = np.c_[xv(PAR[j], q[:, 0]), yv(PAR[i], q[:, 1])]; m = mom(Q); COR[n][i, j] = COR[n][j, i] = m[4] / math.sqrt(m[2] * m[3])
P("\nmarginals read off the figure against the paper's table (mean +- standard deviation)")
for n in LIGHT:
    t = []
    for p in PAR: G, w = MARG[n][p]; m = float((G * w).sum()); s = math.sqrt(float((G ** 2 * w).sum() - m * m)); c = np.cumsum(w); RES.setdefault(n, {})[p] = dict(mean=m, sd=s, grid=[float(z) for z in np.interp(np.linspace(.0005, .9995, 400), c, G)]); t.append(f"{p} {m:+.2f} +- {s:.2f}" + (f" ({TAB[n][p][0]:+.2f} +- {TAB[n][p][1]:.2f})" if TAB[n][p] else f" (table: below 0.85; 97.5 % at {np.interp(.975, c, G):.2f})"))
    P(f"  {n:4s} " + "; ".join(t))
for n in LIGHT:
    w, v = np.linalg.eigh(COR[n]); C = v @ np.diag(np.maximum(w, 1e-3)) @ v.T; C /= np.sqrt(np.outer(np.diag(C), np.diag(C))); RES[n]["cor"] = C.tolist(); P(f"  {n:4s} correlations from the 68 % contours: " + ", ".join(f"{PAR[j]}{PAR[i]} {COR[n][i, j]:+.2f}" for i in range(5) for j in range(i)) + f"; smallest eigenvalue {w[0]:+.3f}")
json.dump(RES, open(os.path.join(HERE, "post.json"), "w")); open(os.path.join(HERE, "post.out"), "w").write("\n".join(L) + "\n")
