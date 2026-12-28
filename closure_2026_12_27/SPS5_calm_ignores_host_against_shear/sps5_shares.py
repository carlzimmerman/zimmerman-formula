#!/usr/bin/env python3
"""SPS5, reported (no vote): at z 0.3, the share of all matter in hosts (M200m >= 1e13 Msun, stirred inside r_sp) and the calm shell mass round hosts
(inside r_out = 2 r_sp) per unit volume, both over the mean matter density. python3 -B sps5_shares.py -> sps5_shares.out
Information only; adopts nothing; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sps5_lib as S
out = ["SPS5 shares at z 0.3 (over the mean matter density): hosts' matter | calm shell mass round hosts (headline choices)"]
for f in ("canonical", "alt"):
    for v, n in (("a1", "a1"), ("a3:0.1", "a3 eps 0.1"), ("mut1", "SPS1's coupling (mutation 1)")):
        a, b = S.shares(f, ver=v); out.append(f"[{f}] {n}: hosts {a:.4f} | calm shells {b:.4f}")
print("\n".join(out)); open(os.path.join(HERE, "sps5_shares.out"), "w").write("\n".join(out) + "\n")
