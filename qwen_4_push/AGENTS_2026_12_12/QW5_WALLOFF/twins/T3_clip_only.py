#!/usr/bin/env python3
"""QW5_WALLOFF / twins/T3_clip_only.py

TWIN T3 (must FAIL on content). Claim defended: "removing np.clip alone (no
reflection) cures the termination".

`EBC` is MS with the `np.clip` removed and no reflection. The claim is refuted if EBC
produces a non-finite state, or stops at t <= MS's stop time, or its r_min does not
clear the device's 1e-3 kpc guard. The twin reads the two arms' run JSONs at
log M_b = 9, both footings, prints their stop records, and exits 1 while the claim
fails (as required of a twin).

    python3 -B twins/T3_clip_only.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
SCR = os.path.join(LANE, "_scratch")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def load(arm, ft):
    p = os.path.join(SCR, f"run_{arm}_{ft}_M9.json")
    if not os.path.exists(p):
        return None
    return json.load(open(p))


OK_FAIL, MISSING = True, False
for ft in ("canonical", "alt"):
    ms, ebc = load("MS", ft), load("EBC", ft)
    if ms is None or ebc is None:
        print(f"[T3 {ft}] missing run (MS {ms is not None}, EBC {ebc is not None}) — cannot test")
        MISSING = True
        continue
    tms = float(ms["meta"].get("tf") or 0.0)
    stop = ebc["meta"].get("stop")
    rmin = float(ebc["meta"].get("rmin", float("nan")))
    r3 = float(np.array(ebc["series"], float)[-1, ebc["series_cols"].index("R_3_kpc")])
    cured = (stop is None) and rmin > 1e-3 and r3 > 0
    fails = (not cured) and ((stop == "NONFINITE_OR_RMIN" and not np.isfinite(rmin)) or
                             (stop is not None and float(ebc["meta"].get("tf") or 0.0) <= tms) or
                             rmin <= 1e-3 or r3 <= 0)
    print(f"[T3 {ft}] MS stop {ms['meta'].get('stop')} at t {tms:.6f}; "
          f"EBC stop {stop} at t {float(ebc['meta'].get('tf') or 0.0):.6f}, rmin {rmin:.3e} kpc, "
          f"R_3(end) {r3:.3f} kpc")
    print(f"  EBC cures = {cured}; twin refuted = {fails}")
    OK_FAIL &= fails

print(f"T3 twin fails as required = {bool(OK_FAIL) and not MISSING}"
      + ("" if not MISSING else " (incomplete: a run is missing)"))
print(TERMINATION)
sys.exit(1 if (OK_FAIL and not MISSING) else (2 if MISSING else 0))
