import sys, fitz, collections
doc = fitz.open(sys.argv[1])
for pno, page in enumerate(doc):
    print("PAGE", pno, page.rect)
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                t = s["text"].strip()
                if t: print("  TXT", round(s["bbox"][0],1), round(s["bbox"][1],1), round(s["bbox"][2],1), round(s["bbox"][3],1), repr(t), round(s["size"],1))
    d = page.get_drawings(); print("  NDRAW", len(d))
    c = collections.Counter((str(x.get("color")), str(x.get("fill")), len(x["items"]), x["items"][0][0]) for x in d)
    for k, v in c.most_common(40): print("  KIND", v, k)
