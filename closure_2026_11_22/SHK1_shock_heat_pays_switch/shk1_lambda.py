#!/usr/bin/env python3
"""SHK1 A3 supply S2: lambda* per mass from the canonical dust grid (first bracketing pair in decreasing lambda, linear
interpolation of D_2 to CLA2's canonical H median). Usage: python3 -I -B shk1_lambda.py. kappa = 1/2 FITTED; not theory closed."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = {9.4: 0.8438, 10.45: 0.9672}
LAMS = ["1.0", "0.8", "0.65", "0.5", "0.4"]
out = {}; lines = []
for lM, tgt in TARGET.items():
    pts = []
    for L in LAMS:
        d = json.load(open(os.path.join(HERE, f"shk1_dust_S2grid_lam{L}.json")))
        row = [o for o in d["rows"] if abs(o["logMb"] - lM) < 1e-9][0]
        pts.append((float(L), row["k2"]["D_last_mean"]))
    lam = None
    for (l1, d1), (l2, d2) in zip(pts[:-1], pts[1:]):
        if (d1 - tgt) * (d2 - tgt) <= 0 and d1 != d2:
            lam = l1 + (tgt - d1) * (l2 - l1) / (d2 - d1); break
    out[str(lM)] = dict(points=pts, target=tgt, lambda_star=lam)
    lines.append(f"log M_b {lM}: D_2(lambda) {[(l, round(d, 4)) for l, d in pts]} -> target {tgt} -> lambda* {lam if lam is None else round(lam, 4)}")
lines.append("kappa = 1/2 FITTED; not theory closed.")
print("\n".join(lines))
json.dump(out, open(os.path.join(HERE, "shk1_lambda.json"), "w"), indent=1)
open(os.path.join(HERE, "shk1_lambda.out"), "w").write("\n".join(lines) + "\n")
