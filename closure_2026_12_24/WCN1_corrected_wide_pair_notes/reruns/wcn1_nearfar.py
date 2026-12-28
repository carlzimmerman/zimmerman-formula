#!/usr/bin/env python3
"""How much the repair of the motions changes the scaled speeds near (within 250 pc) and far (250 to 500 pc). Needed for WBD1's sentence on the near-far difference.
python3 -B wcn1_nearfar.py -> wcn1_nearfar.json.  After the fact, information only."""
import json, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); z = np.load(os.path.join(H, "..", "..", "..", "_external_data", "wbm_shared", "pairs.npz")); o = {}
def u(s, n):
    g = lambda k: z[f"{s}_{n}|{k}"]; return g("v_perp_kms") / (29.7847 * np.sqrt((g("M1_msun") + g("M2_msun")) / (g("sep_kAU") * 1e3))), g("sep_kAU")
for s, n in (("U", "near"), ("R", "far")):
    (a, x), (b, _) = u(s, "plain"), u(s, "main"); w = x > 8; o[n] = dict(pairs=len(a), median_change_percent=float(100 * (np.median(b) / np.median(a) - 1)), wider_than_8_kAU_percent=float(100 * (np.median(b[w]) / np.median(a[w]) - 1)))
json.dump(o, open(os.path.join(H, "wcn1_nearfar.json"), "w"), indent=1); print(json.dumps(o))
