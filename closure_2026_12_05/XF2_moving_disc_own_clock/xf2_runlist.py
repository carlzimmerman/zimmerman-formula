#!/usr/bin/env python3
"""XF2 run list (FROZEN_CRITERIA.md e301144cbb, DEPARTURES.md D1-D9): writes xf2_runlist.txt, one xf2_hydro.py argument
line per run, in launch order (controls C1 first, then grid A, the C2 twins, grid B, the comparison and twin runs).
POST HOC, information only. Adopts nothing."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__)); C = json.load(open(os.path.join(HERE, "xf2_cells.json")))
FOOTS = ("canonical", "alt"); L = []
near = C["nearest_025"]
KEEP = ("M1e+10_w250", "M1e+09_w150", "M1e+11_w430", "M1e+09_w90", "M1e+08_w90")   # D6 / D7 grid cut
for f in FOOTS:                                                              # C1 / KA2 / T1: at rest, per mass (D7: kept masses)
    for m, k in near.items():
        if k not in KEEP: continue
        L.append(f"--cell {k} --foot {f} --start H --res A --nowind")
for f in FOOTS:                                                              # grid A, both starts
    for k in [x for x in C["cells"][f] if x in KEEP]:
        for s in ("H", "U"):
            L.append(f"--cell {k} --foot {f} --start {s} --res A")
for f in FOOTS:                                                              # C2 unforced twins
    for k in [x for x in C["cells"][f] if x in KEEP]:
        L.append(f"--cell {k} --foot {f} --start U --res A --nograv")
for f in FOOTS:                                                              # grid B, both starts
    for k in [x for x in C["cells"][f] if x in KEEP]:
        for s in ("H",):                                                     # D5: U on grid B dropped
            L.append(f"--cell {k} --foot {f} --start {s} --res B")
for f in FOOTS:
    L.append(f"--cell T2 --special --foot {f} --start H --res A")            # T2
for k in C["special"]["canonical"]:                                          # D5 / D7: point-mass comparison at 1e10 and 1e11 (canonical)
    if False:                                                                # D9: dropped
        L.append(f"--cell {k} --special --foot canonical --start H --res A")
for k in ():                                                                 # D9: HM dropped
    L.append(f"--cell {k} --foot canonical --start HM --res A")
for k in ("M1e+10_w250", "M1e+11_w430"):
    L.append(f"--cell {k} --foot canonical --start H --res A --legsign -1")  # T3
open(os.path.join(HERE, "xf2_runlist.txt"), "w").write("\n".join(L) + "\n")
print(len(L), "runs")
