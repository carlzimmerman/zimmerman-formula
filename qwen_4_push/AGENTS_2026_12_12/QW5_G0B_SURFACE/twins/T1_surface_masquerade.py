#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the record-surface masquerade.

The lane's claim is that the accounting surface is derived from the flow. This twin
presents the RECORD's R_3(t) as if it were the derived surface and requires the surface
gate to catch it: at 10.45/11.5, z = 0.3, the derived R_fold and the record R_3 must
differ by >= 5 % in radius and the two D values by >= 1 % relative. Exit 1 when caught;
exit 0 means the criteria cannot distinguish the surfaces (criteria wrong).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_surf_lib.py")):
    LANE = os.path.dirname(LANE)
sys.path.insert(0, LANE)
import qw5_surf_lib as lib  # noqa: E402

SCR = os.path.join(LANE, "_scratch")
caught = 0
for ft in ("canonical", "alt"):
    for M in (10.45, 11.5):
        d = __import__("json").load(open(os.path.join(SCR, f"run_MS_{ft}_M{M:g}.json")))
        c = {k: i for i, k in enumerate(d["series_cols"])}
        S = np.array(d["series"], float)
        j = int(np.argmin(np.abs(S[:, c["z"]] - 0.3)))
        Rf = float(S[j, c["Rf_kpc"]]); R3 = float(S[j, c["Rext_kpc"]])
        Df = float(S[j, c["Df"]]); D3 = float(S[j, c["Dext"]])
        dr = abs(Rf - R3) / max(R3, 1e-30)
        dD = abs(Df - D3) / max(abs(D3), 1e-30)
        ok = (dr >= 0.05) and (dD >= 0.01)
        caught += 1 if ok else 0
        print(f"T1 {ft:9s} logM {M:5.2f}: R_fold {Rf:.2f} vs R_3 {R3:.1f} kpc (rel {dr:.3f}); "
              f"D(R_fold) {Df:.5f} vs D(R_3) {D3:.5f} (rel {dD:.3f}) -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T1 record-surface masquerade: {'FAILED AS REQUIRED' if caught == 4 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 4 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
