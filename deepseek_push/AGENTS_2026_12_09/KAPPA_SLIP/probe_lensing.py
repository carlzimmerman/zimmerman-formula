#!/usr/bin/env python3
"""Probe 2: (a) reproduce MGMI1's L3 KL check (eta=0.01 -> dchi2 +8.84 canonical / +7.44 alt
on the rail mask); (b) the eps -> F -> dchi2 map for the slip model."""
import numpy as np, os

REPO = str(__import__("pathlib").Path(__file__).resolve().parents[3])
B = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
PC_PER_M = 3.086e16; G_PC = 4.52e-30; CONV = 4 * G_PC * PC_PER_M
d = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#")
gbar, gobs = d[:, 0], CONV * d[:, 1] / d[:, 4]
n = len(gbar)
dc = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
CR = (dc[:, 4] / dc[:, 6]).reshape(n, n) * CONV * CONV
rail = gbar >= 1e-13; full = gbar > 0
print("rail points:", rail.sum(), "full:", full.sum())

def nu(y):
    y = np.asarray(y, float)
    return 0.5 + np.sqrt(0.25 + 1.0/np.maximum(y, 1e-300))

def chi2(gp, mask):
    dv = (gobs - gp)[mask]
    return float(dv @ np.linalg.solve(CR[np.ix_(mask, mask)], dv))

for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    base_rail = chi2(nu(gbar/a0)*gbar, rail)
    g01 = nu(gbar/a0)**0.99 * gbar
    print(f"{foot}: rail chi2(F=1) {base_rail:.3f}; eta=0.01 {chi2(g01,rail):.3f}; dchi2 {chi2(g01,rail)-base_rail:+.3f}")

print("\neps -> F -> dchi2 (full 15-pt set, F relative to the best-fit amplitude)")
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    m = nu(gbar/a0)*gbar
    Ci = np.linalg.inv(CR[np.ix_(full, full)])
    yv = gobs[full]; mv = m[full]
    Fs = float(mv @ Ci @ yv)/float(mv @ Ci @ mv)
    def c2(F):
        r = yv - F*mv
        return float(r @ Ci @ r)
    cmin = c2(Fs)
    print(f"\n{foot}: F* = {Fs:.4f}, chi2min = {cmin:.2f}")
    print(" eps     F       kappa=gamma=2F-1   dchi2(vs F*)")
    for eps in (0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
        F = (2+eps)/(2*(1+eps))
        print(f" {eps:5.2f}  {F:.4f}   {2*F-1:8.4f}          {c2(F)-cmin:10.2f}")
