#!/usr/bin/env python3
"""EFD1 KA-B0 (FROZEN_CRITERIA.md section 5): the A = 0 smoke part (prim z 2.2 seed 0, smoke/) against HYF1's parts_b file of the
same (z, seed, footing): R vs R, RB vs R, HB2 vs H2, HB3 vs H3, TWB vs TWB, flux power at every k_v > 0, relative <= 1e-12.
  python3 -s -E -B smoke_check.py [smoke dir] -> <dir>/smoke_check.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "smoke")
H = os.path.join(HERE, "..", "HYF1_hybrid_junction_forest", "parts_b"); res = {}; ok = True
for ft in ("canonical", "alt"):
    a = json.load(open(os.path.join(D, f"prim_z2.2_s0_{ft}.json"))); b = json.load(open(os.path.join(H, f"prim_z2.2_s0_{ft}.json")))
    fa, fb = a["flux"]["primary"], b["flux"]["primary"]; r = {}
    for mine, theirs in (("R", "R"), ("RB", "R"), ("HB2", "H2"), ("HB3", "H3"), ("TWB", "TWB")):
        pa, pb = np.array(fa[mine]["p"])[1:], np.array(fb[theirs]["p"])[1:]
        r[f"{mine}~{theirs}"] = float(np.max(np.abs(pa / pb - 1)))
    res[ft] = dict(max_rel=r, time_s=a["time_s"], rss_gb=a["rss_gb"], footprint_max_gb=a.get("footprint_max_gb"), amp=a.get("amp"), info=a["info"])
    ok &= all(v <= 1e-12 for v in r.values())
    print(ft, r, f"time {a['time_s']:.0f} s rss {a['rss_gb']:.2f} GB")
res["KA_B0_pass"] = bool(ok); print("KA-B0:", "PASS" if ok else "FAIL")
json.dump(res, open(os.path.join(D, "smoke_check.json"), "w"), indent=1)
