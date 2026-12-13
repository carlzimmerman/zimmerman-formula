#!/usr/bin/env python3
"""CONTROL C4 (must pass): the frozen benchmark reader.

Recomputes QW4's bilinear benchmark D_3(log10 M_b = 10.75, z = 0.3) from the stored CSD1
S-cos JSONs alone (three masses 9/10.45/11.5, two z cells 0 and 2.2, linear in log M_b
and in z). Must reproduce 0.08570 canonical and 0.07770 alt to <= 1e-4. Exit 0 iff so.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_surf_lib.py")):
    LANE = os.path.dirname(LANE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}
MASSES = (9.0, 10.45, 11.5)
ok = True
for ft in ("canonical", "alt"):
    cells = {}
    for M in MASSES:
        d = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
        c = {k: i for i, k in enumerate(d["series_cols"])}
        S = np.array(d["series"], float)
        z = S[:, c["z"]]
        for zt in (0.0, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            cells[(M, zt)] = (float(S[j, c["D_k3"]]), float(S[j, c["Claw_k3"]] / 10 ** M))
    xs = np.array(MASSES)
    def at(zt):
        return (float(np.interp(10.75, xs, [cells[(m, zt)][0] for m in xs])),
                float(np.interp(10.75, xs, [cells[(m, zt)][1] for m in xs])))
    d0, c0 = at(0.0); d22, c22 = at(2.2)
    w = 0.3 / 2.2
    D = (1 - w) * d0 + w * d22
    rel = abs(D - D3_FROZEN[ft]) / D3_FROZEN[ft]
    okj = rel <= 1e-4
    ok = ok and okj
    print(f"C4 {ft:9s}: D_3(bench) = {D:.5f} vs frozen {D3_FROZEN[ft]:.5f}; rel {rel:.2e}; "
          f"cells z=0 {d0:.5f}, z=2.2 {d22:.5f} -> {'PASS' if okj else 'FAIL'}")
print(f"C4 frozen benchmark reader: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
