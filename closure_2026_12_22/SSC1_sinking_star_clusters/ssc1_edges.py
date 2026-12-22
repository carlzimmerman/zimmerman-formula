#!/usr/bin/env python3
"""SSC1 POST HOC, no word: (e) start sizes below the frozen range for S (its best s sits at the edge, 1); (f) the words of L and H if every cluster ends farther out, as in the
direct simulation (all distances of the pool stretched by 1.1 to 1.35 before the cut at two effective radii).   kappa = 1/2 FITTED. Adopts nothing."""
import json, os
import numpy as np
import ssc1_compare as C
from ssc1_pool import pool
d = json.load(open(os.path.join(C.HERE, "ssc1_data.json"))); B = d["bins"]; y = np.log([b[3] / 1.9 for b in B]); b3 = [tuple(b[:3]) for b in B]; full = C.SS
for foot in ("canonical", "alt"):
    C.SS = (0.4, 0.55, 0.7, 0.85); p = C.pval(C.table(pool("S", foot, "nopair", ss=C.SS), b3, 26.5, np.random.default_rng(2)), y); print(f"(e) S {foot}, start sizes 0.4 to 0.85 (no pull between clusters): best s {p[2]}, p {p[0]:.4f}, chi2 {p[3]:.1f}, -2lnL {p[1]:.1f}"); C.SS = full
    for w in "LH":
        for q in (1.0, 1.1, 1.2, 1.35):
            P = C.load(w, foot, "base"); P = {s: dict(P[s], P=P[s]["P"] * q) for s in P}; p = C.pval(C.table(P, b3, 26.5, np.random.default_rng(2)), y); print(f"(f) {w} {foot}, all distances x {q}: {C.word(p[0])} p {p[0]:.3f}, -2lnL {p[1]:.1f}, s {p[2]}")
