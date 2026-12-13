#!/usr/bin/env python3
"""TW4 (must FAIL on content): declare the single-power-law carrier class two-scale,
i.e. claim a scale-free profile supplies two switch lengths."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_length_common as TL
R = TL.compute({"power_two_scale": True})
ok = TL.print_checks(R["checks"], out=sys.stdout)
print("TW4 claim: a single power law C = A r^p supplies two switch scales")
print("TW4:", "NOT CAUGHT (criteria wrong)" if ok else "CAUGHT (a check failed)")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
