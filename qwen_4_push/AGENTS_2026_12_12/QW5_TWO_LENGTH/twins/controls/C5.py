#!/usr/bin/env python3
"""C5 (must PASS): determinism — two independent builds give one sha256."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import two_length_common as TL
s1 = TL.sha_json(TL.compute()); s2 = TL.sha_json(TL.compute())
print("  %-52s %s  %s" % ("two builds, one sha256", "PASS" if s1 == s2 else "FAIL", s1[:16]))
print("C5:", "PASS" if s1 == s2 else "FAIL")
print(TL.TERMINATION)
sys.exit(0 if s1 == s2 else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
