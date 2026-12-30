#!/usr/bin/env python3
"""Compact extract of every load-bearing number of this wave, read from the run JSONs.

    python3 -B -W ignore w1_summary.py

Writes w1_summary.json and prints the numbers quoted in RESULT.md.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EP = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
sys.path.insert(0, HERE); sys.path.insert(0, EP)
R = {}
R["pairs"] = json.load(open(os.path.join(HERE, "w1_pairs.json")))
R["amp"] = json.load(open(os.path.join(HERE, "w1_amplitude.json")))
for p in sorted(glob.glob(os.path.join(HERE, "w1_minimax_*.json"))):
    R[os.path.basename(p)[:-5]] = json.load(open(p))
CAT = np.load(os.path.join(HERE, "w1_catalogue.npz"))
def P(*a):
    print(" ".join(str(x) for x in a), flush=True)

pairs = R["pairs"]; amp = R["amp"]
P("=" * 100)
P("D05 — the pair term against the required p7 excess (line 73.68)")
P("=" * 100)
P("controls: C1 gate share %.3f | C2 decomp %.1e | C3 kernel rel %.1e | C5 p7 dev %.1e | C6 rows ok %s"
  % (float(CAT["c1_gate"]), pairs["controls"]["c2_max"], pairs["controls"]["c3_max_rel"],
     pairs["controls"]["c5_max_p7_dev"], pairs["controls"].get("c6_rows_ok", True)))
P("%-24s %7s %7s | %-7s %-7s %-7s | %6s %6s" % ("set", "chi2_0", "req.red", "phiN1", "phiN2", "phiN3", "p6", "p5"))
for k, row in pairs["sets"].items():
    P("%-24s %7.2f %7.3f | %+7.4f %+7.4f %+7.4f | %6.3f %6.3f"
      % (k, row["chi2_0"], row["rreq"], row["ringdv/N1"]["phi"], row["ringdv/N2"]["phi"],
         row["ringdv/N3"]["phi"], row["p56"]["ring0/N1"]["p6"], row["p56"]["ring0/N3"]["p5"]))
P("\nphi by geometry and reading (canonical/search):")
for g in ("ring0", "ringdv", "shell"):
    P("  %-7s " % g + " ".join("%s %+.4f" % (v, pairs["sets"]["canonical/search"][f"{g}/{v}"]["phi"])
                              for v in ("N1", "N2", "N3", "N4")))
P("\nadded dSigma at the outer ring (2.604 Mpc) per lens-mass block, canonical/search:")
for g in ("ring0", "ringdv", "shell"):
    P("  %-7s N1 %s  N3 %s" % (g, np.round(pairs["sets"]["canonical/search"][f"{g}/N1"]["dm_outer"], 4),
                              np.round(pairs["sets"]["canonical/search"][f"{g}/N3"]["dm_outer"], 4)))
P("max phi, declared masses, best reading: %.4f" % pairs["max_phi_self"])
P("p6 met: %s ; p5 met at face value: %s" % (pairs["p6_all_met"], pairs["p5_all_met"]))
P("smooth flat pedestal (not a pair term), canonical/search: A = "
  + " ".join("%.2f" % x for x in pairs["amplitudes"]["canonical/search"]["pedestal"]["A"])
  + " Msun/pc^2 -> chi2 %.1f (phi %.3f)"
  % (pairs["amplitudes"]["canonical/search"]["pedestal"]["chi2"],
     pairs["amplitudes"]["canonical/search"]["pedestal"]["phi"]))
P("\namplitude scan (w1_amplitude.py):")
for k, v in amp.items():
    if not isinstance(v, dict) or "ringdv/N3" not in v:
        continue
    P("  %-24s ringdv/N3 phi(1) %+.4f phi_max %+.4f at A=%.2f (p5,p6 met to A=%.2f -> phi %+.4f)"
      % (k, v["ringdv/N3"]["phi_at_1"], v["ringdv/N3"]["phi_max"], v["ringdv/N3"]["A_at_max"],
         v["ringdv/N3"]["A_max_p56"], v["ringdv/N3"]["phi_at_Amax"]))
    P("  %-24s ringdv/N1 phi(1) %+.4f phi_max %+.4f at A=%.2f (p5,p6 met to A=%.2f -> phi %+.4f)"
      % ("", v["ringdv/N1"]["phi_at_1"], v["ringdv/N1"]["phi_max"], v["ringdv/N1"]["A_at_max"],
         v["ringdv/N1"]["A_max_p56"], v["ringdv/N1"]["phi_at_Amax"]))
P("best phi at declared masses: %.4f ; best phi with p5,p6 met at any amplitude: %.4f ;"
  " any amplitude reaches 1/3 with p5,p6 met: %s"
  % (amp["best_face_value_phi_selfconsistent"], amp["best_admissible_phi"],
     amp["any_A_reaches_third_with_p5p6"]))
P("\n" + "=" * 100)
P("D06 — carry-forward minimax search (nine computed rows, full grader)")
P("=" * 100)
for k in ("w1_minimax_plain_canonical", "w1_minimax_plain_alt",
          "w1_minimax_env_canonical", "w1_minimax_env_alt"):
    if k not in R:
        continue
    d = R[k]
    P("%-28s n_eval %6d  W_min %.4f  feasible %d  all-but-p7 %d  frontier %d"
      % (k.replace("w1_minimax_", ""), d["n_eval"], d["W_min"], d["n_feasible"], d["n_all_but_p7"],
         d["frontier_size"]))
    P("    at W_min: " + " ".join("%s=%.3f" % (n, v) for n, v in
                                  zip(["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19"],
                                      d["minimax_vector"][:9])) + " | p1b=%.3f" % d["minimax_vector"][9])
    P("    min max(p7,p6) %.4f ; min max(p7,p4) %.4f ; min max(p7,p2) %.4f ; min max(p6,p8) %.4f"
      % (d["pairs"]["minmax_p7_p6"]["value"], d["pairs"]["minmax_p7_p4"]["value"],
         d["pairs"]["minmax_p7_p2"]["value"], d["pairs"]["minmax_p6_p8"]["value"]))
json.dump(R, open(os.path.join(HERE, "w1_summary.json"), "w"), indent=1, default=float)
P("\nwrote w1_summary.json")
