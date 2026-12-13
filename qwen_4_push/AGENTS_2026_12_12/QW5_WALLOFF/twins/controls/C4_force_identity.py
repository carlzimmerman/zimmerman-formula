#!/usr/bin/env python3
"""QW5_WALLOFF / twins/controls/C4_force_identity.py

Control C4: `EB`'s force array equals `MS`'s at the initial data.
The two arms are prepared through the same insertion engine; each is advanced exactly
to its first force evaluation (`POST_FNS['dry']`) and the 2400-component acceleration
array is compared. It must be bit-identical (0.0): the only change between the arms is
the reflection hook and the clip-off, both inactive at the initial data. The compiled
texts must differ on exactly one line, the `y = ...` clip dispatch.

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
import qw5_wa_engine as E  # noqa: E402

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def initial_force(arm, ft):
    ns, _ = E.prepare(arm, ft, 9.0)
    ns["POST_FNS"]["dry"] = True
    ns["run"](ft, 9.0, mode="hubble", law="on", N=2400, grid="scaled",
              ECORR=(E.ARMS[arm] in (0, 2)))
    return np.array(ns["POST_FNS"]["A0"], float), ns["_CODE"]


OK = True
for ft in ("canonical", "alt"):
    a_ms, code_ms = initial_force("MS", ft)
    a_eb, code_eb = initial_force("EB", ft)
    same = bool(np.array_equal(a_ms, a_eb))
    rel = float(np.max(np.abs(a_ms - a_eb) / np.maximum(np.abs(a_ms), 1e-300)))
    arms = (E.ARMS["MS"], E.ARMS["EB"])
    only_arm = (code_ms == code_eb) and arms == (1, 5)
    ok = same and rel == 0.0 and only_arm
    OK &= ok
    print(f"[C4 {ft}] force arrays bit-identical {same}; max rel deviation {rel:.3e}; "
          f"compiled texts identical {code_ms == code_eb}; runtime ARM codes {arms}; "
          f"the barrier/clip dispatch is the only difference {only_arm}")
    print(f"  {'PASS' if ok else 'FAIL'}")

print(f"C4 ALL PASS = {bool(OK)}")
print(TERMINATION)
sys.exit(0 if OK else 1)
