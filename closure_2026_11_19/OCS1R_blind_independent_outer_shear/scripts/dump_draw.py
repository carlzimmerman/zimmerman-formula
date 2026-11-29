import sys, fitz
doc = fitz.open(sys.argv[1]); page = doc[int(sys.argv[2]) if len(sys.argv) > 2 else 0]
for k, d in enumerate(page.get_drawings()):
    it = d["items"]; r = d["rect"]
    print(k, d.get("color"), d.get("fill"), round(d.get("width") or 0, 2), d.get("dashes"), len(it), [x[0] for x in it[:3]], "rect", [round(v, 2) for v in (r.x0, r.y0, r.x1, r.y1)])
