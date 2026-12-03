#!/usr/bin/env python3
"""ASX1 pre-freeze counts (no velocity, no v_perp, no r_b read): pairs per (physical separation x angular separation) cell
in DR4SX1's sample U (and sample V when present). Reads sep_kAU, theta_arcsec, d_pc only. POST HOC, information only."""
import sys, csv, os, json
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
S_EDGES = [0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]
T_EDGES = [0.0, 2.0, 3.0, 5.0, 8.0, 13.0, 20.0, 40.0, 80.0, 1e9]
def load(p):
    rows = list(csv.DictReader(open(p)))
    return {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "theta_arcsec", "d_pc")}
out = {}
for tag, p in (("U", os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")),
               ("V", sys.argv[1] if len(sys.argv) > 1 else "")):
    if not p or not os.path.exists(p):
        print(tag, "not present"); continue
    c = load(p)
    H, _, _ = np.histogram2d(c["sep_kAU"], c["theta_arcsec"], [S_EDGES, T_EDGES])
    out[tag] = H.astype(int).tolist()
    print(f"sample {tag}: n {len(c['sep_kAU'])}, d {c['d_pc'].min():.1f}-{c['d_pc'].max():.1f} pc; rows s-bins, cols theta-bins {T_EDGES[:-1]}")
    for i in range(len(S_EDGES) - 1):
        print(f"  {S_EDGES[i]:5.1f}-{S_EDGES[i+1]:5.1f} kAU: " + " ".join(f"{int(x):6d}" for x in H[i]))
json.dump(out, open(os.path.join(os.path.dirname(__file__), "asx1_precount.json"), "w"))
