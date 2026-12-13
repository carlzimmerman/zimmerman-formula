#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/controls/C5_root_bracket.py — control C5.

The outermost-root rule of FROZEN_CRITERIA F1d and its floor:
  * `turn_full` agrees with an INDEPENDENT bracketed Brent solve to <= 1e-12 relative;
  * `r_t > r_Q` for every shell;
  * the root count on the 400-point check grid is printed.

The shell set is declared here, deterministically: 40 shells spanning
`log m = 4 .. 12` at `M_b = 1e10`, `E = v^2/2 + Phi(r_c)` at `r_c = 2.5 r_Q`,
`v = -0.3 sqrt(G M_b/r_c)`, `eps = 1`, `kbg = -0.1`, both footings.

    python3 -B twins/controls/C5_root_bracket.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, LANE)
import qw5_wa2_engine as EN  # noqa: E402

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
G = 4.30091e-6
EPS = 1.0
A0 = {"canonical": 9.3603e-11 * 3.0857e19 / 1e6, "alt": 1.1312e-10 * 3.0857e19 / 1e6}
M1, QC, KBG = 1e10, 1e9, -0.1

ok = True
out = []
worst, worst_shell, multi, floor_hits = 0.0, None, 0, 0
for ft in ("canonical", "alt"):
    a0 = A0[ft]
    for k in range(40):
        m = 10 ** (4.0 + 8.0 * k / 39.0)
        rq = math.sqrt(G * m / a0)
        rc = 2.5 * rq
        v = -0.3 * math.sqrt(G * M1 / rc)
        E = 0.5 * v * v + EN._vfull1(rc, G, a0, M1, QC, m, rq, KBG, EPS)
        rt = float(EN.turn_full(np.array([E]), np.array([QC]), np.array([m]), np.array([rq]),
                                np.array([M1]), np.array([KBG]), np.array([rc]), G, a0, EPS)[0])

        def f(x, m=m, rq=rq, E=E):
            return EN._vfull1(x, G, a0, M1, QC, m, rq, KBG, EPS) - E

        n = 400
        rlo = rq * (1.0 + 1e-9)
        xs = [rlo * (rc / rlo) ** (i / (n - 1.0)) for i in range(n)]
        vals = [f(z) for z in xs]
        lo = hi = None
        for i in range(n - 1, 0, -1):
            if vals[i - 1] > 0.0:
                lo, hi = xs[i - 1], xs[i]
                break
        ob = brentq(f, lo, hi, xtol=1e-16 * hi, rtol=8.9e-16, maxiter=300) if (lo is not None and f(lo) > 0.0 >= f(hi)) else None
        cnt = sum(1 for i in range(1, len(xs)) if (vals[i] > 0) != (vals[i - 1] > 0))
        if ob is None:
            # the declared floor class: no representable root above r_Q(1+1e-9); the shell
            # reflects on the floor with v_te = sqrt(2(E - Phi(floor))) >= 0
            if abs(rt - rlo) <= 1e-12 * rlo and f(rlo) <= 0.0:
                floor_hits += 1
                continue
            ok = False
            print(f"[C5 {ft} m {m:.3e}] no independent bracket and not a floor case -> FAIL")
            continue
        rel = abs(rt - ob) / max(abs(ob), 1e-300)
        if rel > worst:
            worst, worst_shell = rel, (ft, m, rq, rt, ob)
        if cnt > 1:
            multi += 1
        if not (rt > rq):
            ok = False
        if rt <= 1.001 * rq:
            floor_hits += 1
if worst > 1e-12:
    ok = False
msg = (f"[C5] 40 shells x 2 footings (M_b {M1:g}, eps {EPS}, kbg {KBG}); worst |r_t - Brent|/r_t = "
       f"{worst:.3e} at {worst_shell}; r_t > r_Q on every shell: {ok}; root count > 1: {multi}; "
       f"shells on the 1.001 r_Q floor: {floor_hits} -> {'PASS' if ok else 'FAIL'}")
print(msg)
out.append(msg)
print(f"C5 ALL PASS = {bool(ok)}")
print(TERM)
open(os.path.join(HERE, "C5_root_bracket.out"), "w").write(
    "QW5_WALLOFF2 control C5 — turn_full vs an independent Brent solve, and the r_t > r_Q floor\n\n"
    + "\n".join(out) + "\n" + TERM + "\n")
sys.exit(0 if ok else 1)
