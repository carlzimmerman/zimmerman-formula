#!/usr/bin/env python3
"""CLA1 post hoc P1 (AMENDMENTS.md P1; reported only, no word): each H halo at its OWN log M_b(run). D = 59.49 F(y) / X(x_k)
with the canonical / alt demand interpolated in log M_b from the RRG1 rows (9.4-10.9; constant outside). Halos with
fewer than 1000 particles inside r_ta are flagged. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, math, json, numpy as np, io, contextlib, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]
G = {"__file__": os.path.join(HERE, "cla1_grade.py"), "__name__": "lib"}
src = open(os.path.join(HERE, "cla1_grade.py")).read(); cut = src.index("# KA4\n")
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], G["__file__"], "exec"), G)
AN, RRG, Xlaw, XS, KIDS = G["AN"], G["RRG"], G["Xlaw"], G["XS"], G["KIDS"]
out = []
for (g, s, z), A in sorted(AN.items()):
    n = int(np.sum(A["r"] < A["rta"])); row = []
    for ft in ("canonical", "alt"):
        for k in (2, 3):
            rr = [RRG[f"{ft}|z{z}|k{k}|{lM}"] for lM in KIDS]
            y = float(np.interp(A["lMb"], KIDS, [r["x_k"] / r["x_ta"] for r in rr])); dem = float(np.interp(A["lMb"], KIDS, [Xlaw(r["x_k"]) for r in rr]))
            row.append(f"{ft[:3]} k{k} D {XS * A['F'](y) / dem:.3f} f {A['fk'](y, k):.3f}")
    out.append(f"H {g} s{s} z {z}: logMb(run) {A['lMb']:.3f} N(<r_ta) {n}{' (UNDER 1000)' if n < 1000 else ''} | " + " | ".join(row))
print("\n".join(out)); open(os.path.join(HERE, "cla1_posthoc_P1.out"), "w").write("\n".join(out) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
