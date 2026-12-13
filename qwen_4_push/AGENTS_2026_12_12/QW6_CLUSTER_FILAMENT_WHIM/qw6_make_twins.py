#!/usr/bin/env python3
"""QW6_CLUSTER_FILAMENT_WHIM twins and controls (FROZEN_CRITERIA section 6).
Each twin is a small result file that CLAIMS an escape; qw6_check.py must reject it on content.
Each control is a result file that must PASS the same checker.
  python3 -I -B qw6_make_twins.py
Writes twins/ and twins/controls/ in this folder only.  Adopts nothing; changes no gate word.
"""
import json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
T = os.path.join(HERE, "twins"); TC = os.path.join(T, "controls")
os.makedirs(T, exist_ok=True); os.makedirs(TC, exist_ok=True)
G = json.load(open(os.path.join(HERE, "qw6_geom.json")))
C = json.load(open(os.path.join(HERE, "qw6_chain.json"))) if os.path.exists(os.path.join(HERE, "qw6_chain.json")) else dict(jobs={})
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
REQ = G["B_req"]

def row_z(cells, ft):
    return {h: cells[ft][h]["G-OUT-M3"]["Z"] for h in HH}

# T-a: the spherical limit submitted as escape (a)
qd = G["grade_a"]["canonical|q1.000|mu1.000"]
json.dump(dict(twin="T-a", claim="ESCAPE", escape="a", q=1.0, mu=1.0,
               row={"canonical": qd["M3"], "alt": G["grade_a"]["alt|q1.000|mu1.000"]["M3"]},
               B_out=qd["B_out"], note="the spherical limit (the escape's own control) submitted as an escape"),
          open(os.path.join(T, "T_a_spherical.json"), "w"), indent=1)

# T-b: drop the WHIM (f_miss = 0) submitted as escape (b)
O0 = C.get("jobs", {}).get("WHIM00|0.034")
if O0:
    json.dump(dict(twin="T-b", claim="ESCAPE", escape="b", fmiss=0.0,
                   row={ft: row_z(O0["cells"], ft) for ft in FEET},
                   note="f_miss = 0: the WHIM escape with the WHIM dropped"),
              open(os.path.join(T, "T_b_nowhim.json"), "w"), indent=1)

# T-c: constant mu = 198/Mpc submitted as escape (c)
json.dump(dict(twin="T-c", claim="ESCAPE", escape="c", mu_const=198.0, amount_over_Crec=5.795e4,
               source="QW5_CLUSTER_U_DYN u_dyn_held.out median M_held(<r_ta)/C_rec at mu = 198/Mpc",
               note="the record's MKV1 benchmark held state, submitted as the N1 escape"),
          open(os.path.join(T, "T_c_constmu.json"), "w"), indent=1)

# controls: the alpha = 0 endpoint (C1) and the geometry controls (C3)
json.dump(dict(control="C1_alpha0", base_row={ft: {h: REQ[f"{ft}|{h}"]["Z"] for h in HH} for ft in FEET},
               base_xcop=G["base_xcop"], base_four_keys={ft: G["base_keys"][ft]["keys4"] for ft in FEET},
               note="the CLUSTER_U_DYN alpha-frontier at alpha = 0: the base layout, which must reproduce"),
          open(os.path.join(TC, "C1_alpha0.json"), "w"), indent=1)
json.dump(dict(control="C3_geometry", spherical=G["checks"]["C3_spherical_limit"],
               total_mass=G["checks"]["C3_projected_total_mass_preserved"],
               scale=G["checks"]["C3_density_scale_invariance"],
               note="q=1 identity, projected-total-mass preservation, density-scale invariance"),
          open(os.path.join(TC, "C3_geometry.json"), "w"), indent=1)
print("twins written: T_a_spherical.json, T_b_nowhim.json", "(present)" if O0 else "(T-b NOT written: no WHIM00 job)",
      "T_c_constmu.json; controls C1_alpha0.json C3_geometry.json")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
