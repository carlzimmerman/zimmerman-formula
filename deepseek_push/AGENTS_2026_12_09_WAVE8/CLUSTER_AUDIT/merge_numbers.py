#!/usr/bin/env python3
"""CLUSTER_AUDIT -- merge the two audit outputs into numbers.json (one file for the parent).

Reads numbers_g13a.json and numbers_g11a.json (written by audit_g13a.py and audit_g11a.py),
writes numbers.json with the two sections and the joint verdict.  No network; no gate word.
"""
import json, os, time

HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, "numbers_g13a.json")))
B = json.load(open(os.path.join(HERE, "numbers_g11a.json")))
OUT = dict(lane="CLUSTER_AUDIT", date="2026-12-09", brief="WAVE8_BRIEF.md lane 4",
           constants=dict(kappa="1/2 FITTED", share=5.41, footings="canonical / alt, never pooled"),
           g13a=A, g11a=B,
           verdict=dict(
               g13a=dict(word="FAILS (no gate word changed)",
                         debt="the 0.826 is the lane's own f*=0.20 / r^-3@2.2R500 input against the record's graded "
                              "f*=0.034 / r^-2.777@R500; with the record's inputs the lane's ZN1 reproduces DR6's ZN4 "
                              "side value to 0.9 %, so there is no 17 % ZN1->ZN4 normalisation debt",
                         size="the lane's r/0.826 = 1.347 is +12.7 % above the consistent f*=0.034 correction (r = 1.195) "
                              "and above the whole consistent-baryon range 1.0899-1.2071",
                         deciding="with the graded f* applied consistently, G-OUT-M3 on the deciding ZN4/KiDS-1000 "
                                  "cell reads +2.68 / +2.34 (line 2), and G-MID-T3 reads +3.62 / +3.88",
                         mid="G-MID-T3 stays over 2 in every variant; the lane's debt leaves +2.81 / +3.10"),
               g11a=dict(word="FAILS (no gate word changed)",
                         budget="bin 1 at 0.762 Mpc needs 3.782 x the region's charge = 20.46 per region baryon "
                                "against the cosmic 5.41; r_ta = 0.691 Mpc < 0.762 Mpc",
                         homogeneous="a global share of 20.46 raises H(1100) x1.662, z_eq x3.35 and shifts r_s by "
                                     "45.4 % = 1889 x the record's 100 theta* error; the record's own CMB fits pin X "
                                     "at 5.2137 / 5.4096 (3.6 %)",
                         local="not covered by G14 (1-halo redistribution NOT EVALUATED), so it can exceed 5.41 "
                               "without violating G14's stated bound; but it is not form B (q is locked to the baryon "
                               "current) and needs a compensated shell: 2.78 x the region's baryons, deficit sphere "
                               "R 2.70 Mpc at the cosmic mean",
                         profile="10.32 / 20.46 / 23.51 charge per region baryon at 0.561 / 0.762 / 1.036 Mpc")),
           checks=dict(g13a=A["checks"], g11a=B["checks"]),
           wall_s=dict(g13a=A["wall_s"], g11a=B["wall_s"], merge=0.0))
json.dump(OUT, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
print("numbers.json written:", os.path.join(HERE, "numbers.json"))
print(json.dumps(OUT["verdict"], indent=1))
