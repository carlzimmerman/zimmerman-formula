#!/usr/bin/env python3
"""SHK1 job lists for the two workers (graded 1-D, graded 2-D with DEPARTURES D1, twins), balanced by estimated cost.
Writes work/jobs_w0.txt, work/jobs_w1.txt. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
R2 = {"b0.8": 1.865, "b0.4": 1.67, "m6": 2.83}; TE = {"b0.8": 0.155, "b0.4": 0.115, "m6": 0.33}; S0 = {"b0.8": 1.8, "b0.4": 1.3, "m6": 2.8}
J = []
for row in ("b0.8", "b0.4", "m6"):
    for cl in ("A", "B"):
        for dr in (1e-3, 5e-4, 2.5e-4, 1.25e-4):
            J.append((2.0 / dr * TE[row] * S0[row] / dr * 0.02, f"run1d.py {row} {cl} {dr:g}"))
G = {"b0.8": [(2e-3, 64), (1e-3, 64), (5e-4, 64), (1e-3, 32), (1e-3, 128)], "m6": [(4e-3, 64), (2e-3, 64), (1e-3, 64), (2e-3, 32), (2e-3, 128)]}
G["b0.4"] = G["b0.8"]
cost = lambda row, dr, n: (R2[row] - 0.6) / dr * n * TE[row] * S0[row] / dr
for row in ("b0.8", "b0.4", "m6"):
    for cl in ("A", "B"):
        for geom in ("l1", "l2"):
            for dr, n in G[row]:
                J.append((cost(row, dr, n), f"run2d.py {row} {cl} {geom} 0.1 {dr:g} {n} graded"))
            dm = 2e-3 if row == "m6" else 1e-3
            J.append((cost(row, dm, 64), f"run2d.py {row} {cl} {geom} 0.05 {dm:g} 64 graded"))
for v in ("tEOS", "tGRID", "cSEED"):
    for dr, n in G["b0.8"]:
        J.append((cost("b0.8", dr, n), f"run2d.py b0.8 A l2 0.1 {dr:g} {n} {v}"))
# 1-D first (both workers), then 2-D largest first, greedy balance
one = [j for j in J if "run1d" in j[1]]; two = sorted([j for j in J if "run2d" in j[1]], reverse=True)
W = [[], []]; load = [0.0, 0.0]
for c, j in sorted(one, reverse=True) + two:
    k = 0 if load[0] <= load[1] else 1
    W[k].append(j); load[k] += c
for k in (0, 1):
    open(os.path.join(HERE, "work", f"jobs_w{k}.txt"), "w").write("\n".join(W[k]) + "\n")
print(len(J), "jobs; loads", [round(x / 1e9, 2) for x in load])
