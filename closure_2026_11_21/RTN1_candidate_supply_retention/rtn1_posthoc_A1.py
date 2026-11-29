#!/usr/bin/env python3
"""RTN1 A1 (POST HOC, reported only): the grading of rtn1_grade.py repeated with supply x 10 and x 30.
Reads rtn1_grade.json only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "rtn1_grade.json")))
FBG = np.geomspace(0.0909, 1.0, 400); LO, HI = 0.794, 1.26
def interp(pts, m):
    x = np.log([p["F_b"] for p in pts]); y = np.log([p["D"] * m for p in pts]); o = np.argsort(x); x, y = x[o], y[o]
    lf = np.log(FBG); out = np.interp(lf, x, y); hi = lf > x[-1]
    out[hi] = y[-1] + (y[-1] - y[-2]) / (x[-1] - x[-2]) * (lf[hi] - x[-1]); return np.exp(out)
for ft in ("canonical", "alt"):
    cells = [v for k, v in R["cells"].items() if k.startswith(ft + "|")]
    for m in (10.0, 30.0):
        Dg = np.array([interp(c, m) for c in cells]); D1 = Dg[:, -1]
        inb = np.all((Dg >= LO) & (Dg <= HI), axis=0); ns = np.all(Dg >= LO, axis=0)
        w = ("SUPPLY SUFFICES WITHOUT LCDM RETENTION" if np.all((D1 >= LO) & (D1 <= HI)) else "SUPPLY SHORT" if not ns.any() else "DEPENDS ON RETENTION")
        print(f"[{ft}] supply x{m:g}: {w}; D {Dg.min():.3f}-{Dg.max():.3f}; all-in-band window "
              f"{[round(FBG[inb].min(), 4), round(FBG[inb].max(), 4)] if inb.any() else None}; none-short window {[round(FBG[ns].min(), 4), round(FBG[ns].max(), 4)] if ns.any() else None}")
print("POST HOC, reported only. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
