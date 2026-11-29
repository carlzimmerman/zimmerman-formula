#!/usr/bin/env python3
"""ESW1 smoke check (FROZEN_CRITERIA.md 2.2 KA-K3 and the KA-CTRL part check on one part): the smoke part (prim z 2.2 seed 0,
built with ESW1B_EXTRA_H3=1 into smoke/) against HYF1's parts_b (R, H3) and XJ1's first-pass parts_b (R, E1), relative
deviation of the flux power at every k_v > 0. H1 is not looked at here.  python3 -I -B smoke_check.py -> smoke/smoke_check.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.abspath(os.path.join(HERE, ".."))
HY = os.path.join(CL, "HYF1_hybrid_junction_forest", "parts_b"); XJ = os.path.join(CL, "..", "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", "parts_b")
out = {}
def rel(a, b): a, b = np.array(a)[1:], np.array(b)[1:]; return float(np.max(np.abs(a / b - 1)))
for ft in ("canonical", "alt"):
    me = json.load(open(os.path.join(HERE, "smoke", f"prim_z2.2_s0_{ft}.json")))["flux"]["primary"]
    hy = json.load(open(os.path.join(HY, f"prim_z2.2_s0_{ft}.json")))["flux"]["primary"]
    xj = json.load(open(os.path.join(XJ, f"prim_z2.2_s0_{ft}.json")))["flux"]["primary"]
    d = dict(R_vs_HYF1=rel(me["R"]["p"], hy["R"]["p"]), H3_vs_HYF1=rel(me["H3"]["p"], hy["H3"]["p"]), R_vs_XJ1=rel(me["R"]["p"], xj["R"]["p"]), Ec1_vs_XJ1_E1=rel(me["Ec1"]["p"], xj["E1"]["p"]))
    d["KA_K3_pass"] = bool(d["R_vs_HYF1"] <= 1e-9 and d["H3_vs_HYF1"] <= 1e-9); d["ctrl_part_pass"] = bool(d["R_vs_XJ1"] <= 1e-9 and d["Ec1_vs_XJ1_E1"] <= 1e-9)
    out[ft] = d; print(ft, d)
json.dump(out, open(os.path.join(HERE, "smoke", "smoke_check.json"), "w"), indent=1)
