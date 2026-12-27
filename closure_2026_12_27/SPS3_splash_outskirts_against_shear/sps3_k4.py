#!/usr/bin/env python3
"""SPS3 check K4 (reported): halo-model P_mm of sps3_lib over HMcode-2020 without feedback (OVL1's cached table, read only), z 0.3, sigma8 0.811.
    python3 -B sps3_k4.py -> sps3_k4.out. Information only; footings never pooled."""
import os, sys, math, numpy as np
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sps3_lib as L
q = np.load(os.path.join(HERE, "../../closure_2026_12_22/OVL1_count_once/cache_light/hmcode.npz")); SG = np.round(np.arange(0.40, 1.101, 0.05), 2); KG = np.geomspace(1e-4, 200, 400); ZT = np.r_[np.linspace(0, 1.2, 13), 1.5, 2.0, 2.7, 3.5]
i8 = int(np.argmin(abs(SG - 0.80))); i85 = i8 + 1; iz = int(np.argmin(abs(ZT - 0.3))); hm = np.exp(np.log(q["P"][i8, 3, iz]) * 0.78 + np.log(q["P"][i85, 3, iz]) * 0.22)
kk = np.array([0.1, 0.2, 0.5, 1.0, 2.0, 5.0]); _, info = L.R_table("canonical", kk, [0.3]); r = info[0]["Pmm"] / np.exp(np.interp(np.log(kk), np.log(KG), np.log(hm)))
ok = bool(np.all((r > 0.5) & (r < 2))); s = f"{'PASS' if ok else 'FAIL'} K4: halo-model P_mm / HMcode (no feedback), z 0.3: " + ", ".join(f"k {k} {v:.2f}" for k, v in zip(kk, r)); print(s); open(os.path.join(HERE, "sps3_k4.out"), "w").write(s + "\n"); sys.exit(0 if ok else 1)
