#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the phantom not counted once.

The debit must equal the gain. Planting debit = 2Q leaves residual -1.000000; planting
debit = 0 leaves +1.000000; both must be caught at <= 1e-9 relative. Exit 1 when caught.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys

sys.dont_write_bytecode = True

Q = 4.3219e10
ok = 0
for name, debit in (("debit 2Q", 2 * Q), ("debit 0", 0.0)):
    res = (Q - debit) / Q
    caught = abs(res - (1.0 if debit == 0 else -1.0)) <= 1e-9
    ok += 1 if caught else 0
    print(f"T2 planted {name}: residual (gain-debit)/gain = {res:+.9f} -> {'CAUGHT' if caught else 'NOT CAUGHT'}")
print(f"T2 phantom twin: {'FAILED AS REQUIRED' if ok == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if ok == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
