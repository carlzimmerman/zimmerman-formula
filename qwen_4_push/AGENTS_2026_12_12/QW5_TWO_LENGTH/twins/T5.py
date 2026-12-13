#!/usr/bin/env python3
"""TW5 (must FAIL on content): replace the G6 floor by the binary length, i.e. collapse the
641x two-scale pair to a span of 1."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_length_common as TL
R = TL.compute({"floor_can": TL.ELL_SFA1_PC})
ok = TL.print_checks(R["checks"], out=sys.stdout)
print("TW5 claim: G6 floor equals the binary scale 0.033830 pc (span 1)")
print("TW5:", "NOT CAUGHT (criteria wrong)" if ok else "CAUGHT (a check failed)")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
