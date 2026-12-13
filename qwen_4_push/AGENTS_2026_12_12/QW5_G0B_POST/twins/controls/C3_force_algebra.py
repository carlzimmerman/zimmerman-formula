#!/usr/bin/env python3
"""CONTROL C3 (must pass): the substitution algebra.

(a) At the initial state the label force and the rank force agree (the IC map is
    monotone, so Q_tot(r_i) = MX_i): the two arms start identical.
(b) The rank force is a function of position only (coincident shells, different labels,
    same acceleration).
(c) The CIC representation of the same charge agrees with the exact rank sum to the
    shell-spacing level (printed, not graded).
Exit 0 iff (a) and (b) hold.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, LANE)
import qw5_post_lib as lib  # noqa: E402

ok = True
for ft in ("canonical", "alt"):
    s = lib.ics(ft, 9.0)
    gl = lib.accel(s, "label")
    gr = lib.accel(s, "rank")
    d = float(np.max(np.abs(gl - gr) / np.maximum(np.abs(gl), 1e-30)))
    oka = d <= 1e-12
    r = s["r"].copy()
    k = 900
    r[k + 1] = r[k]
    g = lib.accel(s, "rank", r)
    dr = abs(g[k + 1] - g[k]) / max(abs(g[k]), 1e-30)
    okb = dr <= 1e-12
    gc = lib.accel(s, "cic")
    dc = float(np.max(np.abs(gc - gr) / np.maximum(np.abs(gr), 1e-30)))
    print(f"C3 {ft:9s}: (a) |label - rank| at the IC = {d:.3e} (<= 1e-12); "
          f"(b) rank coincident-pair difference = {dr:.3e} (<= 1e-12); "
          f"(c) CIC vs rank max rel = {dc:.3e} (printed)")
    ok = ok and oka and okb
print(f"C3 substitution algebra -> {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
