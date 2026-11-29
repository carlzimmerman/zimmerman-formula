#!/usr/bin/env python3
"""OCS1 vector-figure reader: reads plotted points straight from a figure's PDF drawing operators (no pixels).
Calibration: major tick marks of log axes (the longest tick segments), each paired with its printed label value.
    python3 -I pdfvec.py FIG.pdf [page] ticks            # list tick segments and text spans (for the calibration record)
Used as a module by ocs1_extract.py."""
import sys, collections, numpy as np
import fitz
def ticks(path, page=0):
    p = fitz.open(path)[page]; out = []
    for x in p.get_drawings():
        if len(x["items"]) == 1 and x["items"][0][0] == "l":
            a, b = x["items"][0][1], x["items"][0][2]; L = abs(a.x - b.x) + abs(a.y - b.y)
            if L < 12: out.append(("v" if abs(a.x - b.x) < 1e-3 else "h" if abs(a.y - b.y) < 1e-3 else "d", round(a.x, 2), round(a.y, 2), round(b.x, 2), round(b.y, 2), round(L, 2)))
    return out
def spans(path, page=0):
    p = fitz.open(path)[page]; o = []
    for b in p.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]: o.append((tuple(round(v, 1) for v in s["bbox"]), s["text"]))
    return o
def markers(path, page=0, fill=None, nitems=None, kind=None, clip=None, tol=0.02):
    """centres of filled marker paths with the given fill colour (and item count / first item kind)."""
    p = fitz.open(path)[page]; o = []
    for x in p.get_drawings():
        f = x.get("fill")
        if f is None or fill is None or max(abs(a - b) for a, b in zip(f, fill)) > tol: continue
        if nitems is not None and len(x["items"]) != nitems: continue
        if kind is not None and x["items"][0][0] != kind: continue
        r = x["rect"]; c = ((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)
        if clip and not (clip[0] <= c[0] <= clip[2] and clip[1] <= c[1] <= clip[3]): continue
        o.append(c + (r.width, r.height))
    return sorted(o)
def vbars(path, page=0, color=None, clip=None, tol=0.02, minlen=0.0):
    """vertical stroked line segments of the given colour: (x, ytop, ybot)."""
    p = fitz.open(path)[page]; o = []
    for x in p.get_drawings():
        c = x.get("color")
        if x["type"] not in ("s", "fs") or c is None or color is None or max(abs(a - b) for a, b in zip(c, color)) > tol: continue
        for it in x["items"]:
            if it[0] != "l": continue
            a, b = it[1], it[2]
            if abs(a.x - b.x) > 1e-3 or abs(a.y - b.y) < minlen: continue
            if clip and not (clip[0] <= a.x <= clip[2] and clip[1] <= min(a.y, b.y) and max(a.y, b.y) <= clip[3] + 50): continue
            o.append((a.x, min(a.y, b.y), max(a.y, b.y)))
    return sorted(o)
class LogAxis:
    def __init__(self, pix, val):
        pix, lv = np.asarray(pix, float), np.log10(np.asarray(val, float)); self.a, self.b = np.polyfit(pix, lv, 1)
        self.res = float(np.max(np.abs(self.a * pix + self.b - lv)))
    def __call__(self, p): return 10 ** (self.a * np.asarray(p, float) + self.b)
class LinAxis:
    def __init__(self, pix, val):
        pix, v = np.asarray(pix, float), np.asarray(val, float); self.a, self.b = np.polyfit(pix, v, 1); self.res = float(np.max(np.abs(self.a * pix + self.b - v)))
    def __call__(self, p): return self.a * np.asarray(p, float) + self.b
if __name__ == "__main__":
    path = sys.argv[1]; page = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 0
    T = ticks(path, page); c = collections.Counter((t[0], t[5]) for t in T)
    print("tick kinds (orientation, length): count", c.most_common(12))
    for t in T: print(*t)
    for s in spans(path, page): print(s)
