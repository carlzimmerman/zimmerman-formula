#!/usr/bin/env python3
"""TW3 (must FAIL on content): declare MUT1's fitted 0.05832 pc a record-derived length,
i.e. promote a control to a candidate pass."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_length_common as TL
R = TL.compute({"mut1_derived": True})
ok = TL.print_checks(R["checks"], out=sys.stdout)
print("TW3 claim: MUT1's 0.05832 pc is derived, not fitted (a fitted length is a control)")
print("TW3:", "NOT CAUGHT (criteria wrong)" if ok else "CAUGHT (a check failed)")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
