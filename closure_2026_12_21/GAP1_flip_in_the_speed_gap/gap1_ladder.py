#!/usr/bin/env python3
"""GAP1 post hoc: the 20 Lovisari groups on the lenses' scale (baryons the law needs inside R2500 over the CENTRAL galaxy's stars, taken as half of all group stars). Sets no word. -> gap1_ladder.out. kappa = 1/2 FITTED."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from gap1_lib import *
from scipy.optimize import brentq
q = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "..", "..", "real_research", "data", "lovisari2015_groups.tsv")) if not l.startswith("#")]; R = [dict(zip(q[0][1:], map(float, r[1:]))) for r in q[1:]]; L = []
for ft in A0:
    o = []
    for d in R:
        st = 1.7e12 * (d["M500_1e13"] / 10) ** .6; c = .5 * st; r = d["R2500_kpc"]; M = d["M2500_1e13"] * 1e13; need = brentq(lambda b: b + m_halo(b, r, A0[ft]) - M, 1e9, M); o.append((d["M500_1e13"], need / c, (d["Mgas2500_1e12"] * 1e12 + .75 * st) / c, np.log10(c), (Gk * c * A0[ft] / KMS2) ** .25))
    o = np.array(sorted(o)); s = f"[{ft}] baryons the law needs / central stars: lightest ten groups {np.median(o[:10, 1]):.1f} (range {o[:10, 1].min():.1f} to {o[:10, 1].max():.1f}), all twenty {np.median(o[:, 1]):.1f}; baryons actually there {np.median(o[:10, 2]):.1f} / {np.median(o[:, 2]):.1f}; central star mass, lightest ten {np.median(o[:10, 3]):.2f} (law speed on stars {np.median(o[:10, 4]):.0f} km/s)"; print(s); L.append(s)
open(os.path.join(HERE, "gap1_ladder.out"), "w").write("\n".join(L) + "\nPost hoc: sets no word. The central's share of the group's stars (half) is an assumption.\n")
