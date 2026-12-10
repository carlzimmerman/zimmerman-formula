#!/usr/bin/env python3
"""EGA1 beside: how often member VA (frozen phi' = k sqrt(a0 X)) gives g <= 0 on SPARC's points (Upsilon 0.5, both
footings), and the size of VA's uncancelled Newtonian-regime piece (k/2) sqrt(a0 g_N) at 1 AU and 9.6 AU.
    python3 -B ega1_va_sign.py -> ega1_va_sign.json / .out"""
import os, sys, json, math, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import ega1_core as E                                                              # noqa: E402  (reruns the core; same outputs)
j = list(E.Q8.UPS).index(0.5); R = {}; out = []
for f in ("canonical", "alt"):
    n = neg = 0
    for q in E.GALS:
        GB, X, dl = E.sparc_X(q); g = E.g_VA(GB, X, dl, E.A0[f])[:, j]; ok = q["OK"][:, j]; n += int(ok.sum()); neg += int((ok & (g <= 0)).sum())
    R[f] = dict(points=n, g_le_0=neg, frac=neg / n); out.append(f"[{f}] VA g <= 0 at {neg} of {n} SPARC points ({100 * neg / n:.1f} %), Upsilon 0.5")
GMs, AU = 1.32712440018e20, 1.495978707e11
for d in (1.0, 9.58):
    gN = GMs / (d * AU) ** 2; piece = abs(E.K_VA) / 2 * math.sqrt(E.A0["canonical"] * gN); R[f"piece_{d}AU"] = dict(gN=gN, piece=piece, frac=piece / gN)
    out.append(f"VA's piece (k/2) sqrt(a0 g_N) at {d} AU: {piece:.2e} m/s^2 = {piece / gN:.1e} of g_N (cancels exactly only in spherical vacuum)")
print("\n".join(out)); json.dump(R, open(os.path.join(HERE, "ega1_va_sign.json"), "w"), indent=1); open(os.path.join(HERE, "ega1_va_sign.out"), "w").write("\n".join(out) + "\n")
