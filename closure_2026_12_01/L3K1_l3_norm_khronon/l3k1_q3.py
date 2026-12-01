#!/usr/bin/env python3
"""L3K1 Q3: a0(z) proportional to H(z) (C10, theta_cosmic = 3H/c) through HZN1's G2 harness: CSA1's MUSE weights and the
weighted ln-slope, copied from closure_2026_11_30/HZN1_horizon_mechanisms_triage/hzn1.py (lines 9-13, 23, 36-43).
Footing independent (a0 proportional to H; the constant drops out of the slope). Criteria: CRITERIA.md (934f0598a1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, json, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
H0KMS = 67.4; OL = 0.685; OM = 1.0 - OL
def E(z): return np.sqrt(OM * (1 + z) ** 3 + OL)
MZ = np.array([0.502, 0.824, 1.046, 1.274]); MA = np.array([1.99, 2.200, 2.572, 2.71]); ME = np.array([0.086, 0.105, 0.112, 0.136])
MT = np.array([0.0, 0.005, 0.005, 0.0]); MS = np.sqrt((ME / MA) ** 2 + (MT / MA) ** 2); MUSE, MSIG = 0.4262, 0.0806
MSA, MSASIG = -1.42, 0.74
def wslope(z, y, s):
    w = 1 / s ** 2; S, Sx, Sy, Sxx, Sxy = w.sum(), (w * z).sum(), (w * y).sum(), (w * z * z).sum(), (w * z * y).sum()
    return (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx)
OUT = []
def P(s): print(s); OUT.append(s)
H1 = json.load(open(os.path.join(REPO, "closure_2026_11_30", "HZN1_horizon_mechanisms_triage", "hzn1.json")))
ref = H1["G2"]["c H(z)"]["muse_pull"]
s = float(wslope(MZ, np.log(E(MZ)), MS)); p = (MUSE - s) / MSIG
ka3 = abs(p - ref) < 1e-9 and abs(round(p, 2) - (-2.11)) < 0.01
P(f"  [{'PASS' if ka3 else 'FAIL'}] KA3 c H(z) pull reproduces HZN1 ({ref:+.4f}) and -2.11: {p:+.4f}")
s0 = float(wslope(MZ, np.zeros_like(MZ), MS)); P(f"  twin (flat a0): slope {s0:+.4f}, pull {(MUSE - s0) / MSIG:+.3f} (HZN1 KA4 5.29)")
word = ("PASSES" if abs(p) <= 2 else "FAILS") + " [FRAGILE: MDZ1's brackets span both words]"
P(f"Q3 a0 proportional to H(z): slope {s:+.4f}, MUSE pull {p:+.3f}, MSA1 pull {(MSA - s) / MSASIG:+.2f} (reported) -> {word} (both footings)")
json.dump(dict(slope=s, muse_pull=p, msa_pull=(MSA - s) / MSASIG, word=word, KA3=ka3), open(os.path.join(HERE, "l3k1_q3.json"), "w"), indent=1)
open(os.path.join(HERE, "l3k1_q3.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
sys.exit(0 if ka3 else 1)
