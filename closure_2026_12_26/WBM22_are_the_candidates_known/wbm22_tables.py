"""WBM22 step 3: whole tables that carry no Gaia numbers, read from VizieR to be matched here by place. Nothing about our stars is sent. argv: wds | msc | sb9 | soar"""
from wbm22_lib import *
P = {"wds": ("B/wds/wds", "WDS,Disc,Comp,Obs2,pa2,sep1,sep2,mag1,mag2,Notes,RAJ2000,DEJ2000", ["WDS=%02d*" % h for h in range(24)]),
     "msc": ("J/ApJS/235/6/catalog", "**", [""]), "mscsys": ("J/ApJS/235/6/systems", "**", [""]), "sb9": ("B/sb9/main", "**", [""]), "soar": ("J/AJ/165/180/table1", "**", [""])}[sys.argv[1]]
R = []
for c in P[2]:
    for t in range(4):
        r = rows(curl(URLS[t % 2], ["-source=" + P[0], "-out=" + P[1], "-out.max=99999"] + ([c] if c else []), 200))
        if r: R += r; break
    else: print("OPEN part", c or "all", flush=True)
json.dump(R, open(OUT / ("table_%s.json" % sys.argv[1]), "w")); print(sys.argv[1], "rows", len(R), "parts", len(P[2]))
