#!/usr/bin/env python3
"""LBL1, on paper, after the burst was seen: what becomes of the calm bits that RULES.md's count calls held by the galaxy at one snapshot, one billion years later. The bits keep their number from snapshot to snapshot.
python3 -B tail_fate.py      reads the snapshots of the graded runs and of the finer ones (l = 6), draw 1"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "..", "_external_data", "lbl1")
def snap(f, t): z = np.load(f"{D}/{f}_t{t}.npz"); ns = len(z["st"])-len(z["hg"]); return z["st"][ns:], z["held"][ns:] > 0, np.linalg.norm(z["x"][ns:], axis=1), z["x"][ns:], z["v"][ns:]
print("Two groups of the galaxy's calm bits at the first time: held by RULES.md's count, and not held (torn off). Each: number, then the shares that are, one billion years later,\n  calm and held | calm in the torn-off part | broken within 100 kpc | broken farther out | the cluster's")
for g, o, t0 in (("3e10", "round500", 2), ("1e11", "o1000_150", 2), ("1e11", "o1000_150", 3), ("1e11", "round500", 1), ("3e10", "o1000_150", 2)):
    for name, f in (("RULES.md", f"runs/P_{g}_{o}_d1_orig"), ("at the place, l = 2", f"runs/P_{g}_{o}_d1_place_t"), ("at the place, l = 6", f"runs_l6/L6_{g}_{o}_d1_place_t")):
        if not os.path.exists(f"{D}/{f}_t{t0+1}.npz"): continue
        a, b = snap(f, t0), snap(f, t0+1); out = f"  {g} {o:10s} {t0} to {t0+1} {name:20s}"
        for on in ((a[0] == 1) & a[1], (a[0] == 1) & ~a[1]):
            n = on.sum(); q = [((b[0] == 1) & b[1])[on], ((b[0] == 1) & ~b[1])[on], ((b[0] == 3) & (b[2] < 100))[on], ((b[0] == 3) & (b[2] >= 100))[on], (b[0] == 2)[on]]
            out += f" | {n:5d}: "+" ".join(f"{x.mean():.3f}" if n else "  -  " for x in q)
        print(out)
