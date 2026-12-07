"""MDS1 P1' (criteria s 'Attribution gate'): AD x 1.3 run minus the same-seed flat run, per third. Writes mds1_P1prime.out."""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def L(a):
    return {d["gid"]: d for d in map(json.loads, open(os.path.join(HERE, f"mds1_{a}.jsonl"))) if d["scen"] == "flat"}


lines = ["MDS1 P1' (information: no arm passed K2, so P1' gates nothing). Shift = AD x 1.3 truth minus same-seed flat run, line |median| <= 0.05"]
for ad, base in (("ADS2", "D2"), ("ADS12", "D12"), ("ADF1", "D1")):
    A, B = L(ad), L(base)
    for t in range(3):
        sh = [A[g]["d_fit"] - B[g]["d_fit"] for g in A if A[g]["third"] == t]
        m = float(np.median(sh))
        lines.append(f"  {ad} vs {base} third {t}: N {len(sh)}, median per-galaxy shift {m:+.4f} -> {'PASS' if abs(m) <= 0.05 else 'FAIL'}")
open(os.path.join(HERE, "mds1_P1prime.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
