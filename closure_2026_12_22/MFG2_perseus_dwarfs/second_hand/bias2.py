#!/usr/bin/env python3
"""MFG2 second hand: what the paper's fit and the choice of galaxies do to R_GC/R_e (stiff world, where nearly nothing sinks): fitted over true radius, and the chance to get one; and what each world leaves of the starts. Information only."""
from predict2 import *
np.set_printoptions(precision=2, suppress=True, linewidth=160); S = sample(); lm = np.array([g["logM"] for g in S]); C_ = 0.5 * (ED[1:] + ED[:-1])
for foot in ("canonical", "alt"):
    z = np.load(os.path.join(H, "cache", f"tab_{foot}_base.npz")); med = lambda h: np.exp(np.interp(0.5 * h.sum(), h.cumsum(), ED[1:]))
    print("==", foot, "starts in R_e:", SS)
    for nm, k in (("below 1e8", lm < 8), ("above 1e8", lm >= 8)):
        if foot == "canonical": print("  %s: fitted / true half-number radius" % nm, np.array([np.median([med(z["hist"][3, i, j, 1, 0]) / z["true"][3, i, j, 1] for i in np.where(k)[0]]) for j in range(9)]), "chance to get a radius", z["det"][3][k][:, :, 1, 0].mean(0))
        for w in range(4): print("  %s, %s: true half-number radius after 10 billion years / R_e" % (nm, W[w]), np.median(z["true"][w][k][:, :, 1], 0), "| share inside 0.05 R_e", z["gone"][w][k][:, :, 1].mean(0))
