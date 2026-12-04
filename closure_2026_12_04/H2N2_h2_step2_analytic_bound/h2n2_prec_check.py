#!/usr/bin/env python3
"""H2N2 N4 read at 70 digits (h2n2_grade compared the 50- and 60-digit strings after reading them at double precision):
max relative difference of lambda_w, lambda_2, lambda_A between the 50- and 60-digit runs, every case and rung; and the
edge-cell Rayleigh quotient (D7 on the grid) at nd 192 against c.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, json, glob
import mpmath as mp
mp.mp.dps = 70
HERE = os.path.dirname(os.path.abspath(__file__)); CK = os.path.join(HERE, "ckpt")
out = {}
for foot in ("canonical", "alt"):
    mx, at, diffcount = mp.mpf(0), None, 0
    for p in sorted(glob.glob(os.path.join(CK, f"h2n2_{foot}_B*_nd*_l*_*_dps50.json"))):
        if "timing" in p or "negtheta" in p or "noscreen" in p: continue
        q = p.replace("dps50", "dps60")
        if not os.path.exists(q): continue
        a, b = json.load(open(p)), json.load(open(q))
        if "lam_w" not in a: continue
        for k in ("lam_w", "lam_2", "lam_A"):
            r = abs(mp.mpf(a[k]) / mp.mpf(b[k]) - 1)
            if r > 0: diffcount += 1
            if r > mx: mx, at = r, os.path.basename(p) + " " + k
    bd = json.load(open(os.path.join(HERE, f"h2n2_bounds_{foot}.json")))
    edge = {}
    for bg in ("B3", "B4", "B5"):
        rows = []
        for p in glob.glob(os.path.join(CK, f"h2n2_{foot}_{bg}_nd192_l*_*_dps50.json")):
            a = json.load(open(p))
            rows.append((float(a["edge_rayleigh"]), float(a["edge_m_part"]), float(a["edge_g"]), float(a["lam_2"])))
        er = min(rows)
        edge[bg] = dict(min_edge_rayleigh=er[0], m_part=er[1], g_edge_cell=er[2], c=bd[bg]["c"], lam_2_same_case=er[3])
    out[foot] = dict(max_rel_50_vs_60=mp.nstr(mx, 5), at=at, n_nonzero=diffcount, edge_nd192=edge)
    print(foot, json.dumps(out[foot], indent=1))
json.dump(out, open(os.path.join(HERE, "h2n2_prec_check.json"), "w"), indent=1)
