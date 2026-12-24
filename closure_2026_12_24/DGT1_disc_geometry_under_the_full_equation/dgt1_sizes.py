#!/usr/bin/env python3
"""DGT1: star disc lengths against ordinary mass and gas share, from GSH1's own galaxies. No speed is read.
python3 -B dgt1_sizes.py   Information only; adopts nothing; kappa = 1/2 FITTED."""
import sys, os, json; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import numpy as np, gsh1_edge as E
L = E.atlas(); F = E.prep(E.apertif(L) + E.wallaby(L)); Sp = E.prep(E.sparc()); out = {}; T = []
for lab, G in (("fresh", F), ("SPARC", Sp)):
    x, mb, rd, rl, rh = (np.array(v, float) for v in zip(*[(g["x"], g["mb"], np.log10(g["Rd"]), np.log10(g["r"][-1]), 0.506 * np.log10(g["Mg"] / 1.33) - 3.293 - np.log10(2)) for g in G]))
    X = np.stack([np.ones(len(x)), mb - 10.3, x], 1)
    for nm, y in (("star disc length", rd), ("last ring over hydrogen radius", rl - rh)):
        w = np.ones(len(y))
        for _ in range(40): p = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); r = y - X @ p; s = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
        e = s * np.sqrt(np.linalg.inv((X.T * w) @ X).diagonal()); out[lab + "|" + nm] = [p.tolist(), e.tolist(), float(s)]; T.append(f"{lab:6s} n {len(G):3d} log10 {nm:32s}: at 10^10.3 {p[0]:+.3f}, per mass decade {p[1]:+.3f} +- {e[1]:.3f}, per unit of x {p[2]:+.3f} +- {e[2]:.3f}, spread {s:.2f}")
print("\n".join(T)); json.dump(out, open(os.path.join(H, "dgt1_sizes.json"), "w"), indent=1); open(os.path.join(H, "dgt1_sizes.out"), "w").write("\n".join(T) + "\nInformation only; adopts nothing; kappa = 1/2 FITTED.\n")
