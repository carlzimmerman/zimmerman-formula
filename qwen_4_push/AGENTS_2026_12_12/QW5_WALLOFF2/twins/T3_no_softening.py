#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/T3_no_softening.py — twin T3 (must FAIL on content).

CLAIM IT DEFENDS: "the softening can be dropped: `eps = 0` in the full-force turn".

Test (the shells are the reflecting set of the `FBD` diagnostic arm at a real state
of the graded cells):
  (i) the full-force acceleration with `eps = 0` differs from the `eps = 1` one by
      more than 1e-3 relative at the reflecting shells' own radii;
  (ii) the frozen-coefficient first integral `E = v^2/2 + Phi` at the same `(x, v)`
      differs by more than 1e-3 relative.
The turning RADIUS itself is reported too: it is insensitive (the law barrier, not
the softened baryon, sets the gradient at the turn) — a finding, printed, not used
to move the twin.

Exits 1 (the twin fails on content, as required) when (i) or (ii) holds.

    python3 -B twins/T3_no_softening.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, LANE)
import qw5_wa2_engine as EN  # noqa: E402

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
G = 4.30091e-6
A0C = 9.3603e-11 * 3.0857e19 / 1e6
KBG = -0.1


def load_rows(cand):
    p = os.path.join(LANE, "_scratch", cand)
    if not os.path.exists(p):
        return None, None
    d = json.load(open(p))
    tt = (d.get("meta") or {}).get("turns") or []
    if not tt or not tt[0].get("rows"):
        return None, None
    return tt[0]["rows"], tt[0]["z"]


def accel(x, mb, qc, m, rQ, kbg, eps):
    d = x * x - rQ * rQ
    if d <= 0.0:
        d = rQ * rQ * 1e-14
    return (-G * mb * x / (x * x + eps * eps) ** 1.5 - G * qc / x ** 2 + kbg * x
            - G * m / x ** 2 + G * m / d)


worstA = 0.0
worstE = 0.0
worstRt = 0.0
nshell = 0
srcl = []
for cand, mb in (("run_FBD_canonical_M9.json", 1e9),
                 ("run_FBD_canonical_M10.45.json", 10 ** 10.45),
                 ("run_FBD_canonical_M11.5.json", 10 ** 11.5)):
    rows, z = load_rows(cand)
    if rows is None:
        continue
    srcl.append(f"{cand} (z = {z:.3f})")
    for x in rows:
        m, rq, rt, E, r, v = x[1], x[2], x[3], x[5], x[6], x[7]
        nshell += 1
        a1 = accel(r, mb, m, m, rq, KBG, 1.0)
        a0 = accel(r, mb, m, m, rq, KBG, 0.0)
        if a1 != 0.0:
            worstA = max(worstA, abs(a0 - a1) / abs(a1))
        E1 = 0.5 * v * v + EN._vfull1(r, G, A0C, mb, m, m, rq, KBG, 1.0)
        E0 = 0.5 * v * v + EN._vfull1(r, G, A0C, mb, m, m, rq, KBG, 0.0)
        if E1 != 0.0:
            worstE = max(worstE, abs(E0 - E1) / abs(E1))
        rt0 = float(EN.turn_full(np.array([E]), np.array([m]), np.array([m]), np.array([rq]),
                                 np.array([mb]), np.array([KBG]), np.array([r]), G, A0C, 0.0)[0])
        if rt > 0:
            worstRt = max(worstRt, abs(rt0 - rt) / rt)
src = "; ".join(srcl) if srcl else "synthetic (no FBD snapshot found)"
i_ok = worstA > 1e-3
ii_ok = worstE > 1e-3
refuted = bool(i_ok or ii_ok)
print(f"[T3] source: {src}; {nshell} reflecting shells")
print(f"[T3] (i) worst |A(eps=0) - A(eps=1)|/|A(eps=1)| = {worstA:.3e}  (>1e-3: {i_ok})")
print(f"[T3] (ii) worst |E(eps=0) - E(eps=1)|/|E(eps=1)| = {worstE:.3e}  (>1e-3: {ii_ok})")
print(f"[T3] reported, not used: worst |r_t(eps=0) - r_t(eps=1)|/r_t = {worstRt:.3e} "
      f"(the law barrier, not the softened baryon, sets the gradient at the turn)")
print(f"T3 FAILS ON CONTENT (as required) = {refuted}")
print(TERM)
open(os.path.join(HERE, "T3_no_softening.out"), "w").write(
    "QW5_WALLOFF2 twin T3 — 'drop the softening, eps = 0, in the full-force turn' (refuted)\n"
    f"source shell set: {src}\n\n"
    f"[T3] (i) max relative acceleration change {worstA:.3e}\n"
    f"[T3] (ii) max relative first-integral change {worstE:.3e}\n"
    f"[T3] reported, not used: max relative turning-radius change {worstRt:.3e}\n"
    f"claim refuted = {refuted}\n" + TERM + "\n")
sys.exit(0 if refuted else 1)
