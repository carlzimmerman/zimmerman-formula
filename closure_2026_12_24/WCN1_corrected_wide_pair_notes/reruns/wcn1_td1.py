#!/usr/bin/env python3
"""DR4TD1's second path with the cut on fast pairs, its own seeds. python3 -B wcn1_td1.py cut(0/1) R. One extra factor in memory, no file of the lane is edited."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
import wcn1_cut as W
sys.path.insert(0, W.TD1)
import td1_second as X
cut, R = int(sys.argv[1]), sys.argv[2]; X.HERE = os.path.join(W.BIG, f"td1_{cut}"); os.makedirs(X.HERE, exist_ok=True)
own0 = X.own_quantities
def own(sm):
    q = own0(sm); g1, g2 = np.asarray(sm["raw"]["g1"]), np.asarray(sm["raw"]["g2"]); assert (g1 <= g2 + 1e-6).mean() > .999
    q["p1"], q["th"] = sm["raw"]["p1"], sm["raw"]["th"]; return q
X.own_quantities = own; src = open(os.path.join(W.TD1, "td1_second.py")).read(); at = "        Mph = wbp.mass_of_MG(g1"; assert src.count(at) == 1
new = src[src.index("def realisation"):src.index("def cell_D")].replace(at, """        dm = np.hypot(mu[:, 0], mu[:, 1]); sg = np.sqrt(mu[:, 0]**2 * (Q["e1"][0]**2 + Q["e2"][0]**2) + mu[:, 1]**2 * (Q["e1"][1]**2 + Q["e2"][1]**2)) / dm
        vperp = np.where(dm < 0.44428 * Q["p1"]**1.5 * Q["th"]**-0.5 + 2 * sg, vperp, np.nan)
""" + at)
if cut: exec(new, X.__dict__)
sys.argv = ["x", "--R", R]; X.main()
