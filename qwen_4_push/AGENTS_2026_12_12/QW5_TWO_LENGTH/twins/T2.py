#!/usr/bin/env python3
"""TW2 (must FAIL on content): pool the two footings into a single averaged a0 = 1.0336e-10."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_length_common as TL
pool = 0.5 * (TL.A0["canonical"] + TL.A0["alt"])
R = TL.compute({"a0_pool": pool})
ok = TL.print_checks(R["checks"], out=sys.stdout)
print("TW2 claim: one pooled a0 = %.6e m/s^2" % pool)
print("TW2:", "NOT CAUGHT (criteria wrong)" if ok else "CAUGHT (a check failed)")
print(TL.TERMINATION)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
