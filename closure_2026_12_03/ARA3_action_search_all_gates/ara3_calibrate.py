#!/usr/bin/env python3
"""ARA3 calibration of gate G1 (FROZEN_CRITERIA section 4), run before any family verdict is accepted.

The Gaia DR4 wide-binary fit carried NO registered label when this was written. The G1 gate code is ARA2's new AQUAL
solver (imported read-only) applied to kernels whose fate the record already states:
  nu_RAR (Arm A, ARA2's action)   must FAIL G1   (record f24: 7.70x / 8.83x Park at 2.32e-10)
  simple mu = x/(1+x) (form B's law, unscreened)  must FAIL G1   (record E2: 2.44-5.19x Hees in AQUAL)
  sharp mu_10 = x/(1+x^10)^(1/10)   must PASS G1   (record FC_AEST/STATUS.md line 100: 0.06x)
and the rows of the calibration list that are structural are quoted from the record, not recomputed:
  form B / v3s passes G1 (FINAL_THEORY line 36) and reads Newtonian at G2 (CQ2 line 7);
  mu_10 reads gamma_v 0.997-1.000 at G2 (FC_AEST/STATUS.md line 193);
  TeVeS dies at G4 (ARA1 table B, B2.GW); modified inertia dies at lensing (ARA1 table A, A13.LG).
Writes ara3_calibrate.json; exit 0 iff every computed calibration row gives its expected word.
"""
import json
import math
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "ARA2_bare_law_relativistic_action"))
sys.argv = [sys.argv[0]]
import q2_aqual_new as Q  # noqa: E402  (read-only import of the gate code)


def mu_n(n):
    return lambda x: np.asarray(x, float) / (1 + np.asarray(x, float) ** n) ** (1.0 / n)


KERNELS = {"nu_RAR (Arm A)": (Q.mu_of_x, "FAILS"), "simple mu (form B law, unscreened)": (Q.mu_simple, "FAILS"),
           "sharp mu_10": (mu_n(10), "PASSES")}
rows, ok = [], True
Gd = Q.Grid()
print("ARA3 calibration of G1 (gate code: ARA2 q2_aqual_new.py). The DR4 wide-binary fit carried no registered label.")
for name, (mf, want) in KERNELS.items():
    words = []
    for f, a0 in Q.A0.items():
        eta = 1.778e-10 / a0
        u, it, du, _, _ = Q.solve(Gd, mf, eta)
        qzz, sp = Q.quadrupole(Gd, u)
        Q2 = Q.q2_si(abs(qzz), a0)
        w = "PASSES" if Q2 <= Q.PARK_2S else "FAILS"
        words.append(w)
        rows.append({"kernel": name, "footing": f, "eta": eta, "qzz": qzz, "Q2": Q2, "over_park": Q2 / Q.PARK_2S,
                     "word": w, "expected": want, "iterations": it, "last_change": du})
        print(f"  {name:38s} {f:9s} |q_zz| {abs(qzz):.4f}  |Q2| {Q2:.3e}  {Q2/Q.PARK_2S:6.2f}x Park  -> {w}  (expected {want})")
    ok &= all(w == want for w in words)
quoted = [
    ("form B / v3s passes G1", "closure_2026_11_07/FINAL_THEORY_2026_11_07.md", 36, "PASS, margin >= 4.8e7"),
    ("form B / v3s Newtonian at G2", "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", 7, "screened and Newtonian"),
    ("mu_10 loses the boost at G2", "qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md", 193, "γ_v→0.997–1.000 at y_ext=1.8"),
    ("TeVeS dies at G4", "closure_2026_12_03/ARA1_arm_a_relativistic_inventory/evidence_B.json", None, "B2 GW FAILS"),
    ("modified inertia dies at lensing", "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md", 835, "21.2σ"),
]
import subprocess
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
qrows = []
for lab, path, line, token in quoted:
    if line is None:
        e = json.load(open(os.path.join(ROOT, path)))["cells"]
        good = any(c["row"] == "B2" and c["col"] == "GW" and c["word"] == "FAILS" for c in e)
    else:
        txt = subprocess.run(["git", "show", f"8231835034:{path}"], cwd=ROOT, capture_output=True, text=True).stdout.splitlines()
        good = token in txt[line - 1]
    qrows.append({"row": lab, "source": f"{path}:{line}" if line else path, "token": token, "found": good})
    print(f"  quoted: {lab:36s} {'found' if good else 'NOT FOUND'} at {path}{':' + str(line) if line else ''}")
    ok &= good
json.dump({"computed": rows, "quoted": qrows}, open(os.path.join(HERE, "ara3_calibrate.json"), "w"), indent=1)
print("RESULT:", "calibration PASS (every row gives its expected word)" if ok else "calibration FAIL")
sys.exit(0 if ok else 1)
