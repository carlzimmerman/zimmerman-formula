#!/usr/bin/env python3
"""ESM1 departure D1 diagnostic (PRE-RESULT, before any SPARC number): KE2 split into the gradient-estimator floor
(l = 0, exact Plummer potential) and the smoother's own added error, on 160x48, 240x72 and 320x96.
Run from the repo root: OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/ESM1_elliptic_smoothing_kill_test/esm1_ke2_diag.py"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import esm1 as E
A, Q8 = E.A, E.Q8
res = {}; out = []
for nrnt in (Q8.GRID, Q8.LADDER, (320, 96)):
    g = A.Grid(0.01, 3000.0, *nrnt, p=2.0); L = A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True); sm = E.Smoother(g, L)
    Mp, bp = 1e9, 1.0; rr = np.broadcast_to(g.rc[:, None], (g.nr, g.nt))
    PhiP = -A.G * Mp / np.sqrt(rr ** 2 + bp ** 2) + A.G * Mp / np.sqrt(g.rf[-1] ** 2 + bp ** 2)
    rho = 3 * Mp / (4 * np.pi * bp ** 3) * (1 + rr ** 2 / bp ** 2) ** -2.5
    r = np.array([0.5, 1, 3, 10.]); gP = A.G * Mp * r / (r * r + bp * bp) ** 1.5
    tot, add, flo = [], [], []
    for j in (g.nt - 1, g.nt // 2):
        e0 = A.radial_g(g, PhiP, r, j) / gP - 1; flo.append(float(np.max(np.abs(e0))))
        for l in (0.4, 1.0):
            el = A.radial_g(g, sm(PhiP - l * l * 4 * np.pi * A.G * rho, l), r, j) / gP - 1
            tot.append(float(np.max(np.abs(el)))); add.append(float(np.max(np.abs(el - e0))))
    k = f"{nrnt[0]}x{nrnt[1]}"
    res[k] = dict(KE2_as_frozen=max(tot), estimator_floor=max(flo), smoother_added=max(add))
    out.append(f"{k}: KE2 as frozen {max(tot):.2e}; estimator floor (l = 0) {max(flo):.2e}; smoother's added error {max(add):.2e}")
print("\n".join(out))
json.dump(res, open(os.path.join(HERE, "esm1_ke2_diag.json"), "w"), indent=1)
open(os.path.join(HERE, "esm1_ke2_diag.out"), "w").write("\n".join(out) + "\n")
