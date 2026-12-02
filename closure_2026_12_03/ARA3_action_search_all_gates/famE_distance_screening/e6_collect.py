#!/usr/bin/env python3
"""famE / e6_collect.py -- collects the numbers behind RESULT.md into famE_numbers.json from the scripts' own JSON outputs
(e0_bde_static.json / e0_bde_A5.json, e1_bde_operator.json, e2_transfer_1d.json, e3_q2_2d.json, e4_wb_gamma.json,
e5_health_scaling.json) and prints the gate table. It computes nothing new; it fails if any script's checks failed.
kappa = 1/2 FITTED. Footings never pooled."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
J = {n: json.load(open(os.path.join(HERE, n + ".json"))) for n in
     ("e1_bde_operator", "e2_transfer_1d", "e3_q2_2d", "e4_wb_gamma", "e5_health_scaling", "e0_bde_A5")}
bad = [(n, c["label"]) for n, d in J.items() if isinstance(d, dict) for c in d.get("checks", []) if not c["pass"]]
if bad:
    print("checks failed in:", bad)
    sys.exit(1)
e2 = J["e2_transfer_1d"]
e3 = J["e3_q2_2d"]
e4 = J["e4_wb_gamma"]
out = {
    "note": "famE numbers, collected; kappa = 1/2 FITTED; footings never pooled; post hoc DR4 shape is information only",
    "E1_BDE11": {
        "static_limit": "BDE11 eq. (8) reproduced from the action (e0 A1-A4)",
        "deep_operator": {"A_perp_over_A_rr": J["e1_bde_operator"]["B2"]["A_perp_over_A_rr"],
                          "p_l1": J["e1_bde_operator"]["B2"]["p1"], "p_l2_complex": J["e1_bde_operator"]["B2"]["p2"],
                          "nonelliptic_inside_r_over_rV": J["e1_bde_operator"]["B2"]["nonelliptic_below_r_over_rV"]},
        "with_galactic_gradient": [{k: r_[k] for k in ("footing", "rV_AU", "outer_edge_of_nonelliptic_region_AU",
                                                      "nonelliptic_solid_angle_fraction_at_Saturn")}
                                   for r_ in J["e1_bde_operator"]["B3"] if r_["g_ext"].startswith("1.778")],
        "mass_exponent_p": 0.25},
    "E1c_cubic_Galileon": {"transfer_rows": e2["members"]["E1c cubic Galileon (flat), r_V ~ M^(1/3)"]["rows"],
                           "deep_p1": e2["members"]["E1c cubic Galileon (flat), r_V ~ M^(1/3)"]["deep_p1"],
                           "deep_p2": e2["members"]["E1c cubic Galileon (flat), r_V ~ M^(1/3)"]["deep_p2"],
                           "health": J["e5_health_scaling"]["galileon"], "mass_exponent_p": 1 / 3},
    "E2_kmouflage": {m: {"rows": e2["members"][m]["rows"], "deep_p2": e2["members"][m]["deep_p2"]}
                     for m in e2["members"] if m.startswith("E2")},
    "E3a_star_form": {m: {"smallest_rs_passing_G1_AU": e2["members"][m]["smallest_rs_passing_primary_AU"],
                          "rows": e2["members"][m]["rows"]} for m in e2["members"] if m.startswith("E3")},
    "E3b_variational": e2["E3_variational"],
    "lemma_p2_of_n": e2["lemma"],
    "q2_2d_runs": e3["runs"], "q2_2d_controls": e3["controls"],
    "G2": {"gamma": e4["gamma"], "words": e4["G2_words"], "validated": e4["V1_pass"], "F_TM": e4["F_TM"]},
    "posthoc_rb": e4["posthoc_rb"],
    "scaling": J["e5_health_scaling"]["scaling"], "galaxies": J["e5_health_scaling"]["galaxies"],
    "kmouflage_health": J["e5_health_scaling"]["kmouflage"], "E3b_health": J["e5_health_scaling"]["E3_variational_health"],
}
json.dump(out, open(os.path.join(HERE, "famE_numbers.json"), "w"), indent=1, default=float)
print("famE_numbers.json written; all script checks passed.")
print("G2 words:", e4["G2_words"])
