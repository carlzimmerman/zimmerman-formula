#!/usr/bin/env python3
"""C1 — the closure identities I1-I6 (control, must PASS)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, LANE)
import law_closures as LC
I = LC.identities()
ok = all(v["pass_"] for v in I.values())
print("C1 identities:", {k: v["pass_"] for k, v in I.items()})
print("CONTROL PASS" if ok else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
