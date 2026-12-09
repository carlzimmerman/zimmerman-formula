#!/usr/bin/env python3
"""HLD1 beside-check (written AFTER the survivors were graded; never changes a word): the two ranked winners on the
hold-out rows, row by row, and with the mass unit moved by +-0.5 dex WITHOUT refitting constants (SRF2's R3 refits;
this shows what the fitted formula itself does).  -> hld1_unitcheck.out"""
import sys, io, os
sys.argv = [sys.argv[0]]
import numpy as np
import hld1 as R, hld1_core as M
W = {"canonical": ("(1.09569 - (lrh / (lms / lmb)))", 3), "alt": ("(1.02779 - ((lrh * lmb) / lms))", 1)}
out = []
for f, (ex, e) in W.items():
    S = M.build(f); fn, u = R.compile_expr(ex)
    out.append(f"== {f}: E{e} {ex}")
    for k in ("FRIDA", "COMA"):
        rows = S[k]; X = np.array([r["x"] for r in rows]); F = fn(np.nan_to_num(X))
        nu = np.array([r["nu"] for r in rows]); y = np.array([r["y"] for r in rows]); D = np.array([r["D"] for r in rows])
        sh = M.C.dshift(nu, y, F, e)
        out.append(f"  {k}: rho(shift, -D) within set {R.spearman(sh, -D):+.2f}")
        for r, Fi, si in zip(rows, F, sh):
            out.append(f"    {r['name']:22s} lms {r['x'][1]:+.2f} lmb {r['x'][0]:+.2f} lrh {r['x'][3]:+.2f} F {Fi:+.2f} "
                       f"shift {si:.2f} D {r['D']:+.3f} -> {r['D'] + si:+.3f}")
    for dm in (-0.5, -0.2, 0.0, 0.2, 0.5):
        rows = S["FRIDA"]; X = np.array([r["x"] for r in rows]); X[:, 0] += dm; X[:, 1] += dm
        sh = M.C.dshift(np.array([r["nu"] for r in rows]), np.array([r["y"] for r in rows]), fn(X), e)
        out.append(f"  mass unit moved {dm:+.1f} dex (constants as fitted): FRIDA median D after "
                   f"{np.median(np.array([r['D'] for r in rows]) + sh):+.3f}")
open(os.path.join(M.HERE, "hld1_unitcheck.out"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
