#!/usr/bin/env python3
"""LBL1, no vote, after the outcome: of what is the mass inside 4/3 Re made, and what of it is lost? Stars and cold charge apart, from the snapshots at 1 and 5 billion years.
For each run: stars and cold charge inside 4/3 Re at 5 billion years against the same galaxy alone at 5 (RULES.md, draw 1), dex; and what each part takes from the whole, in per cent of the lone galaxy's mass there."""
import os
import numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1"); Q = {"1e11": 20/3, "3e10": 4.0}
def part(f, gal):
    z = np.load(os.path.join(D, f)); ns = len(z["st"])-len(z["hg"]); i = np.linalg.norm(z["x"], axis=1) < Q[gal]; m = z["m"]; return m[:ns][i[:ns]].sum(), m[ns:][i[ns:]].sum()
print("mass inside 4/3 Re at 5 billion years against the same galaxy alone; one snapshot, so the cold part is good to about 7 per cent (200 bits)")
for gal in ("1e11", "3e10"):
    a = part(f"runs/P_{gal}_alone_d1_orig_t5.npz", gal); print(f"{gal} alone: stars {a[0]:.3e}, cold charge {a[1]:.3e} Msun ({a[1]/sum(a):.2f} of it)")
    for orb in ("o1000_150", "round500"):
        for n, f in (("RULES.md", f"runs/P_{gal}_{orb}_d1_orig_t5.npz"), ("the place, l = 2", f"runs/P_{gal}_{orb}_d1_place_t_t5.npz"), ("the place, l = 6", f"runs_l6/L6_{gal}_{orb}_d1_place_t_t5.npz")):
            b = part(f, gal); print(f"  {orb:<10} {n:<17} all {np.log10(sum(b)/sum(a)):+.3f} dex | stars {np.log10(b[0]/a[0]):+.3f}, cold charge {np.log10(b[1]/a[1]):+.3f} | of the lone galaxy's mass there: stars {100*(b[0]-a[0])/sum(a):+5.1f} per cent, cold charge {100*(b[1]-a[1])/sum(a):+5.1f}")
