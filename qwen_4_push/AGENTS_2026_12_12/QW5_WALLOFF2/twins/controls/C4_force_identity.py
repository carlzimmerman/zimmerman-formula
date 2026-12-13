#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/controls/C4_force_identity.py — control C4.

`FB`'s force array equals `MS`'s at the initial data, bit for bit: the two arms
differ only in the reflection hook (FROZEN_CRITERIA section 3).  Both are built
with `POST_FNS['dry'] = True`, which returns right after `A = acc(t_i, r)`.

    python3 -B twins/controls/C4_force_identity.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, LANE)
import qw5_wa2_engine as EN  # noqa: E402

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
ok = True
out = []
for ft in ("canonical", "alt"):
    A = {}
    for arm in ("MS", "FB"):
        NS, _ = EN.prepare(arm, ft, 9.0)
        NS["POST_FNS"]["dry"] = True
        NS["run"](ft, 9.0, mode="hubble", law="on", N=2400, grid="scaled", ECORR=(arm == "FBX"))
        A[arm] = np.array(NS["POST_FNS"]["A0"], float)
    same = np.array_equal(A["MS"], A["FB"])
    mx = float(np.max(np.abs(A["FB"] - A["MS"])))
    good = same and mx == 0.0
    ok &= good
    msg = (f"[C4 {ft:9s}] 2400-shell initial force array: bit-identical {same}, max |dA| {mx:.1e}, "
           f"mean A {float(A['MS'].mean()):.6e}, rms A {float(np.sqrt((A['MS'] ** 2).mean())):.6e}, "
           f"runtime ARM MS 1 vs FB 10 -> {'PASS' if good else 'FAIL'}")
    print(msg)
    out.append(msg)
print(f"C4 ALL PASS = {bool(ok)}")
print(TERM)
open(os.path.join(HERE, "C4_force_identity.out"), "w").write(
    "QW5_WALLOFF2 control C4 — FB and MS share the force array at the initial data (dry run)\n\n"
    + "\n".join(out) + "\n" + TERM + "\n")
sys.exit(0 if ok else 1)
