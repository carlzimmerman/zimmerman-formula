#!/usr/bin/env python3
"""RGK1 row 13, the frozen run's record (criteria 9d568f2392; AMENDMENT_A1): the frozen run of rgk1_one1.py was stopped
after the canonical footing's R_3 brackets because its KA-N had failed (A1). This prints what it computed, from its
checkpoint rgk1_one1_partial.json, and the frozen label rule's result: NO VERDICT where KA-N failed, NOT COMPLETED where
the run did not reach. Computes nothing new.  python3 -I -B rgk1_one1_frozen_record.py -> rgk1_one1.json / .out
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "rgk1_one1_partial.json"))); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
P("RGK1 row 13, frozen run (kernel tables 240 x 321), from its checkpoint.")
for k, r in R["cfg"].items():
    z = r["z"]; P(f"{k:24s} gate {r['status']} {r['failing']}: z all / late / early {z[0]:+.4f} / {z[1]:+.4f} / {z[2]:+.4f}, chi2 {r['chi2']:.4f}, type diff z {z[3]:+.4f}; "
                f"model R_s {' / '.join(f'{v:.4f}' for v in r['Rs_model'].values())}; KO1R {r['gate_KO1R']['status']}; k = 1 {r['k1']['status']} "
                f"(z {r['k1']['all']['z']:+.2f} / {r['k1']['late']['z']:+.2f} / {r['k1']['early']['z']:+.2f})"
                + (f"; KA {'PASS' if r['ka_ok'] else 'FAIL'}" if "ka_ok" in r else ""))
for ft, v in R["KA"].items():
    kn = v["KA_N"]; P(f"KA-N [{ft}]: {kn['n_outside']} of 300 outside the frozen line, max {kn['max_dev_over_max']:.1e} of max -> {'PASS' if kn['ok'] else 'FAIL'}")
lab = {}
for ft in ("canonical", "alt"):
    if f"{ft}|A_c" not in R["cfg"] or ft not in R["KA"]: lab[ft] = "NOT COMPLETED (the frozen run stopped before this footing; AMENDMENT_A1)"
    elif not R["KA"][ft]["KA_N"]["ok"]: lab[ft] = "NO VERDICT (KA-N failed)"
    else: lab[ft] = "see rgk1_one1.py's label rule"
    P(f"[{ft}] FROZEN READING of row 13: {lab[ft]}")
P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
json.dump(dict(lane="RGK1", row=13, run="frozen", cfg=R["cfg"], KA_N=R["KA"], frozen_label=lab), open(os.path.join(HERE, "rgk1_one1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rgk1_one1.out"), "w").write("\n".join(OUT) + "\n")
