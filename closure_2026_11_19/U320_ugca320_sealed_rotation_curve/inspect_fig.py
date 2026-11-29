"""Inspect vector drawing of a paper figure (PDF): text labels and path summary."""
import sys, fitz
d = fitz.open(sys.argv[1]); p = d[0]
print("page", p.rect)
for b in p.get_text("dict")["blocks"]:
    for l in b.get("lines", []):
        for s in l["spans"]:
            print("TXT", [round(v,1) for v in s["bbox"]], repr(s["text"]))
dr = p.get_drawings()
print("ndrawings", len(dr))
for i, x in enumerate(dr[:int(sys.argv[2]) if len(sys.argv)>2 else 40]):
    print(i, x.get("type"), x.get("color"), x.get("fill"), [round(v,1) for v in x["rect"]], len(x["items"]))
