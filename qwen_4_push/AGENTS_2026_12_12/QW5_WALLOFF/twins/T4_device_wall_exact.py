#!/usr/bin/env python3
"""QW5_WALLOFF / twins/T4_device_wall_exact.py

TWIN T4 (must FAIL on content). Claim defended: "the device's 1.2 r_Q wall IS the
action's turning point".

D6 measures, at every reflection of the device-wall arm, the jump of the exact first
integral E = v^2/2 + V_eff(r; m) with m the shell's own label charge. The device's wall
sits at r_w = 1.2 r_Q, where the barrier's V_eff is finite; an elastic mirror there
does not conserve E (median and maximum relative jumps are printed). EB's reflection at
the exact r_t conserves E to machine precision. The twin is refuted when the device's
maximum jump is > 1e-6 and EB's maximum is <= 1e-10; it exits 1 while the claim fails
(as required of a twin).

    python3 -B twins/T4_device_wall_exact.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
SCR = os.path.join(LANE, "_scratch")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def ej(arm, ft):
    p = os.path.join(SCR, f"run_{arm}_{ft}_M9.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return d.get("meta", {}).get("ej")


OK_FAIL, MISSING = True, False
for ft in ("canonical", "alt"):
    eb = ej("EB", ft)
    dev = ej("B", ft)
    ebf = ej("EBF", ft)
    if eb is None or dev is None:
        print(f"[T4 {ft}] missing run/ej (EB {'ok' if eb else 'missing'}, B {'ok' if dev else 'missing'})")
        MISSING = True
        continue
    emax, emed = float(eb["max"]), float(eb["median"])
    dmax, dmed = float(dev["max"]), float(dev["median"])
    fmax = float(ebf["max"]) if ebf else float("nan")
    refuted = (dmax > 1e-6) and (emax <= 1e-10)
    print(f"[T4 {ft}] device wall (B): n {dev['n']}, median |dE|/|E| {dmed:.3e}, max {dmax:.3e}")
    print(f"  device wall (EBF, S1): max {fmax:.3e}")
    print(f"  exact barrier (EB): n {eb['n']}, median {emed:.3e}, max {emax:.3e}")
    print(f"  device wall is the turning point = {not refuted} (expected False)")
    OK_FAIL &= refuted

print(f"T4 twin fails as required = {bool(OK_FAIL) and not MISSING}"
      + ("" if not MISSING else " (incomplete: a run is missing)"))
print(TERMINATION)
sys.exit(1 if (OK_FAIL and not MISSING) else (2 if MISSING else 0))
