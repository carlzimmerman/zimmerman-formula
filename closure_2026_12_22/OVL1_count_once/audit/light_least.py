#!/usr/bin/env python3
"""Audit of OVL1 light: the runs L1 to L3 through the lane's fit() with the part of R outside the box, and the part above z 1.1, taken away.   python3 -W ignore -B light_least.py    prints only"""
import os, sys
sys.dont_write_bytecode = True; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); FN = os.path.join(LANE, "ovl1_light.py"); sys.argv = ["x"]
src = open(FN).read(); g = {"__file__": FN, "__name__": "lib"}; exec(compile(src[:src.index('P("\\n== 1. Known answers")')], FN, "exec"), g); np, fit, KK, Z = g["np"], g["fit"], g["KK"], g["Z"]; one = np.ones_like(KK); a, b = fit(one)["chi2"], fit(one, free=True)["chi2"]; zz = np.broadcast_to(Z, KK.shape)
for run in ("L1", "L3", "K75", "K100"):
    for f in ("canonical", "alt"):
        R = g["Rgrid"](run, f); print(f"[{f}] {run}: " + "; ".join(f"{t}: tied {fit(q)['chi2'] - a:+.1f}, free {fit(q, free=True)['chi2'] - b:+.1f}" for t, q in (("as the lane", R), ("R = 1 below k 0.055", np.where(KK < .055, 1, R)), ("and R = 1 above z 1.1", np.where((KK < .055) | (zz > 1.1), 1, R)), ("half the extra on top of that", np.where((KK < .055) | (zz > 1.1), 1, 1 + (R - 1) / 2)))), flush=True)
