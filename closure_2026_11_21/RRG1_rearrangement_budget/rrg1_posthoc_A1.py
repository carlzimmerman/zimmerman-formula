#!/usr/bin/env python3
"""RRG1 A1 (POST HOC, AMENDMENTS.md): S1 power fit of s_k = C_R/C_B against each key, z 0. Reads rrg1_budget.json only.
Reported only; no word. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "rrg1_budget.json")))
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]; OUT = []; RES = dict(lane="RRG1", part="A1 POST HOC", rows={})
for ft in ("canonical", "alt"):
    for k in (2, 3):
        rows = [R["rows"][f"{ft}|z0.0|k{k}|{l}"] for l in LMS]; s = np.array([r["s_k"] for r in rows]); line = []
        for kk in "abcden":
            kv = np.log10([r["keys"][kk] for r in rows]); p, c = np.polyfit(kv, np.log10(s), 1); st = float(np.max(np.abs(np.log10(s) - c - p * kv)))
            RES["rows"][f"{ft}|k{k}|{kk}"] = dict(p=float(p), norm=float(10 ** c), max_dex=st, under_005=bool(st <= 0.05))
            line.append(f"({kk}) {st:.4f} dex p {p:+.3f}{' <=0.05' if st <= 0.05 else ''}")
        OUT.append(f"[{ft}] k {k} s_k {s.min():.3f}-{s.max():.3f}: " + "; ".join(line))
OUT.append("POST HOC, reported only; no word, no CANDIDATE standing. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(OUT)); open(os.path.join(HERE, "rrg1_posthoc_A1.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "rrg1_posthoc_A1.json"), "w"), indent=1)
