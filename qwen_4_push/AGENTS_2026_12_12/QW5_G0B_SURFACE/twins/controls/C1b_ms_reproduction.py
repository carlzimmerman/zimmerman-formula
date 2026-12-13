#!/usr/bin/env python3
"""CONTROL C1b (must pass): the MS arm is QW5_G0B_POST's MS arm.

Compares the lane's MS runs against the committed QW5_G0B_POST results: D_ext(z=0) at
10.45/11.5 to <= 1e-6 relative and the log M_b = 9 termination (steps, stop condition)
exactly. Exit 0 iff so.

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
PREV = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST", "QW5_G0B_POST_results.json")
SCR = os.path.join(LANE, "_scratch")
prev = json.load(open(PREV))
prow = {(r["arm"], r["footing"], r["logMb"]): r for r in prev["runs"]}

ok, rows = True, []
for ft in ("canonical", "alt"):
    for M in (10.45, 11.5):
        a = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M{M:g}.json")))
        c = {k: i for i, k in enumerate(a["series_cols"])}
        S = np.array(a["series"], float)
        De = float(S[-1, c["Dext"]]); Dp = float(prow[("MS", ft, M)]["Dext"])
        rel = abs(De - Dp) / max(abs(Dp), 1e-300)
        okj = rel <= 1e-6; ok = ok and okj
        rows.append((ft, M, De, Dp, rel))
        print(f"C1b {ft:9s} logM {M:5.2f}: D_ext(z=0) = {De:.9f} vs committed {Dp:.9f}; rel {rel:.2e} -> "
              f"{'PASS' if okj else 'FAIL'}")
    a9 = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M9.json")))
    p9 = prow[("MS", ft, 9.0)]
    ok9 = (a9["steps"] == p9["steps"]) and ((a9["meta"].get("stop") or "") == (p9["stop"] or ""))
    ok = ok and ok9
    print(f"C1b {ft:9s} logM  9.00: steps {a9['steps']} / {p9['steps']}; stop "
          f"{a9['meta'].get('stop')} / {p9['stop']} -> {'PASS' if ok9 else 'FAIL'}")
print(f"C1b MS-arm reproduction: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
