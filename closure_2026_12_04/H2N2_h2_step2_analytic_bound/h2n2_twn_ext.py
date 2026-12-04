#!/usr/bin/env python3
"""H2N2 DEPARTURES D2: TW-N over H2N1's own rung set nd 16 / 20 / 24 (l 0-4, lo / hi), via H2N1's run_case redirected
to this lane's ckpt. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import h2n2_numeric as N
H = N.H
out = {}
for foot in N.FOOTS:
    by = {}
    for nd in (16, 20, 24):
        w = []
        for l in range(5):
            for br in ("lo", "hi"):
                o = H.run_case(foot, "B3", nd, l, br, noscreen=True, p9=False)
                if "omega2_min" in o: w.append(float(o["omega2_min"]))
        by[nd] = min(w)
    ref = {"canonical": -0.14744782, "alt": -0.059234171}[foot]
    m = min(by.values())
    out[foot] = dict(min_by_nd=by, min_omega2=m, ref=ref, rel=abs(m / ref - 1), PASS=bool(abs(m / ref - 1) <= 1e-6))
    print(foot, out[foot], flush=True)
N.jsave(os.path.join(HERE, "h2n2_twn_ext.json"), out)
