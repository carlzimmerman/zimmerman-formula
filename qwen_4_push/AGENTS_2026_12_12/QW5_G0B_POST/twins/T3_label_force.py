#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the label force masquerading as the multi-stream force.

The continuation's force is a function of POSITION only: two shells at the same radius
feel the same acceleration. The device's frozen force uses each shell's own Lagrangian
charge MX_i, so two coincident shells with different labels feel different accelerations.
This twin plants the label force at a coincident pair and requires it to be caught
(relative pair difference >= 1e-6) while the rank force stays coincident-independent
(<= 1e-12). Exit 1 when caught; exit 0 means the criteria cannot separate the two laws.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import qw5_post_lib as lib  # noqa: E402

caught = 0
for ft in ("canonical", "alt"):
    s = lib.ics(ft, 9.0)
    r = s["r"].copy()
    k = 600                                   # a mid-material pair
    r[k + 1] = r[k]                           # coincident positions, different labels
    gl = lib.accel(s, "label", r)
    gr = lib.accel(s, "rank", r)
    dl = abs(gl[k + 1] - gl[k]) / max(abs(gl[k]), abs(gl[k + 1]), 1e-30)
    dr = abs(gr[k + 1] - gr[k]) / max(abs(gr[k]), abs(gr[k + 1]), 1e-30)
    ok = (dl >= 1e-6) and (dr <= 1e-12)
    print(f"T3 {ft:9s}: coincident pair at r = {r[k]:.3f} kpc; label-force pair difference = {dl:.3e} "
          f"(>= 1e-6 required); rank-force pair difference = {dr:.3e} (<= 1e-12 required) -> "
          f"{'CAUGHT' if ok else 'NOT CAUGHT'}")
    caught += 1 if ok else 0
print(f"T3 label-force twin: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
