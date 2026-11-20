#!/usr/bin/env python3
"""SPL1: list a vector figure's text spans and drawing styles (no values read). python3 -I spl1_inspect.py FIG.pdf"""
import sys, collections, fitz
p = fitz.open(sys.argv[1])[0]
c = collections.Counter()
for x in p.get_drawings():
    k = (x["type"], tuple(round(v, 2) for v in (x.get("fill") or ())), tuple(round(v, 2) for v in (x.get("color") or ())), len(x["items"]), x["items"][0][0], round(x["rect"].width, 1), round(x["rect"].height, 1) if len(x["items"]) < 20 else -1)
    c[k] += 1
for k, n in c.most_common(int(sys.argv[2]) if len(sys.argv) > 2 else 40): print(n, k)
sp = [(tuple(round(v) for v in s["bbox"]), s["text"]) for b in p.get_text("dict")["blocks"] for l in b.get("lines", []) for s in l["spans"]]
print(len(sp), "spans"); [print(s) for s in sp[:int(sys.argv[3]) if len(sys.argv) > 3 else 80]]
