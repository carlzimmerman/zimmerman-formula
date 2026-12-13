#!/usr/bin/env python3
"""CONTROL C1b (must pass): the dense cadence is the same trajectory.

The lane records at 0.002 Gyr, ten times the device's 0.02 Gyr. The device's dt rule does
not read the cadence, so the step sequence is unchanged; this control measures that: the
dense MS runs must reproduce QW5_G0B_SURFACE's committed single-phase D_3 at z = 0.3
(0.09353 canonical / 0.00419 alt) to <= 1e-4 relative. Exit 0 iff both.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_ph_lib.py")):
    LANE = os.path.dirname(LANE)
SCR = os.path.join(LANE, "_scratch")
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
SURF = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_SURFACE",
                    "QW5_G0B_SURFACE_results.json")
_s = json.load(open(SURF))
REF = {ft: float(_s["bench"][ft]["D3"]) for ft in ("canonical", "alt")}   # full precision
REF_TEXT = {"canonical": 0.09353, "alt": 0.00419}                        # the REPORT's rounding

ok = True
for ft in ("canonical", "alt"):
    d = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M10.75_N2400_dt0.002.json")))
    c = {k: i for i, k in enumerate(d["series_cols"])}
    S = np.array(d["series"], float)
    j = int(np.argmin(np.abs(S[:, c["z"]] - 0.3)))
    D = float(S[j, c["Df"]])
    rel = abs(D - REF[ft]) / REF[ft]
    rel_txt = abs(D - REF_TEXT[ft]) / REF_TEXT[ft]
    okj = rel <= 1e-4
    ok = ok and okj
    print(f"C1b {ft:9s}: D(R_fold) at z = {S[j, c['z']]:.4f} = {D:.9f} vs SURFACE's committed "
          f"{REF[ft]:.9f}; rel {rel:.2e} (vs the REPORT's rounded {REF_TEXT[ft]:.5f}: {rel_txt:.1e}) "
          f"-> {'PASS' if okj else 'FAIL'}")
print(f"C1b dense-cadence equivalence: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
