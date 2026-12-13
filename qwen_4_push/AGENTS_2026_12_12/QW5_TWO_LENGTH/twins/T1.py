#!/usr/bin/env python3
"""TW1 (must FAIL on content): widen the frozen G2 band to contain the bare law's
S4 = 1.147 on canonical.  The record's row is 1.1614-1.1814; a check must trip."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_length_common as TL
R = TL.compute({"band_can": [1.147, 1.1814]})
ok = TL.print_checks(R["checks"], out=sys.stdout)
print("TW1 claim: G2 band canonical widened to [1.147, 1.1814] to contain the bare law")
print("TW1:", "NOT CAUGHT (criteria wrong)" if ok else "CAUGHT (a check failed)")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
