#!/usr/bin/env python3
"""Check the patched pipe against the record's own pipe.

A constant supply rule X == c must reproduce EVP1's unpatched supply(M, s) with
X0 = c, a = 0, b = 0 on EVERY row, including rows 8 and 19 (whose internals ask
the supply for an unlimited reference with X0 = inf).  If this check fails, the
patched `pull` is not the record's pull and no grade in this folder counts.
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

BASE = {f: json.load(open(os.path.join(EVP1, f"evp1_search_{f}.json")))[
    "with row 1b, without part 7"]["set"] for f in E.FEET}


def const_xf(c):
    def Xf(M, s, r, P=None, c=float(c)):
        shape = np.broadcast_shapes(np.shape(M), np.shape(s), np.shape(r))
        if P is not None and not np.isfinite(P.get("X0", np.inf)):
            return np.full(shape, np.inf)
        return np.full(shape, c)
    return Xf


def patched_pull():
    def pull_d10(gs, gg, M, s, r, P, a0, z=0.):
        gb = gs + gg
        f = E.GK * E.free(M, r, P, z) / r ** 2
        rd = gs + P["w"] * gg + (f if P["reads"] else 0.)
        Ee = E.LAW(rd, a0) - rd if P["X0"] > 0 else 0. * rd
        X = P["_Xf"](M, s, r, P)
        return gb + f + (np.minimum(Ee, E.GK * X * M / r ** 2) if np.any(np.isfinite(X)) else Ee)
    return pull_d10


orig = E.pull
worst_all = 0.
for c in (1.0, 10.35, 15.7):
    for f in E.FEET:
        P0 = dict(BASE[f], X0=c, a=0., b=0.)
        g0 = E.grade(P0, f)
        E.pull = patched_pull()
        P1 = dict(P0); P1["_Xf"] = const_xf(c)
        g1 = E.grade(P1, f)
        E.pull = orig
        d = {k: abs(g0[k] - g1[k]) for k in E.NAMES}
        worst_all = max(worst_all, max(d.values()))
        print(f"c={c:6.2f} [{f}] " + " ".join(f"{k}:{g0[k]:.4f}/{g1[k]:.4f}" for k in E.NAMES)
              + f"   worst|d|={max(d.values()):.2e}")
print(f"\nworst |d| over all constant-supply comparisons: {worst_all:.2e}  -> "
      f"{'PASS (the patched pipe IS the record pipe)' if worst_all < 1e-9 else 'FAIL'}")
