"""SKX1: Gaia DR4 publishes a parallax bias (about -0.06 mas, to be subtracted); our two companion lists did not use it. Which groups change if it is applied? Usage: python3 -I parallax_bias_our_lists.py <WMS1 folder>"""
import collections, csv, math, os, sys
D = sys.argv[1]; src = open(os.path.join(D, "wms1_masses.py")).read(); ns = {"__name__": "m", "__file__": os.path.abspath(os.path.join(D, "wms1_masses.py"))}; sys.argv = ["x"]; exec(src, ns)
S = ns["systems"](); W = {r["dr4_source_id"]: r for r in csv.DictReader(open(os.path.join(D, "wms1_systems.csv")))}; n = collections.Counter(); mv = []; fs = []
for s in S:
    if s["C"] not in W: continue
    w = W[s["C"]]; plx = 1000 / (s["sep"] / s["th"]); m = float(w["mass_better"])
    for b in (0., .061): f = plx / (plx + b); a = ns["word"](s["v"] * f, ns["limits"](m * f ** .4, s["sep"] * f)); g = a if b == 0 else g; h = a
    fs.append(f); n[(w["sample"], w["status"], g, h)] += 1
    if g != h: mv.append((w["sample"], w["status"], w["name"] or s["C"], g, h, round(plx, 2)))
print("median distance change %.1f per cent, largest %.1f" % (100 * (1 - sorted(fs)[len(fs) // 2]), 100 * (1 - min(fs))))
for k, v in sorted(n.items()): print(k, v)
print("moved:", *mv, sep="\n  ")
