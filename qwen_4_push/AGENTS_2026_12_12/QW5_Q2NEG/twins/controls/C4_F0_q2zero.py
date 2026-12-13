#!/usr/bin/env python3
"""CONTROL C4 (must PASS): F0 at q2 = 0 reproduces QW5_INNER_MATCH.

The prior lane's member (degree-7 carrier-first, root rule) at q2 = 0 must pass the physical battery
Z2-Z8 and reproduce its stored rho(0+) = +4.30e-3 and c3 = +0.018 (canonical c) to 5%.  Z1a is NOT
expected to pass at q2 = 0 (its sign clause requires q2 < 0); that is the lane's family, not a
control failure.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5q2_common as qc  # noqa: E402

cell = qc.Cell('c', 'canonical')
m = qc.f0_member(cell, 0.0)[0]
t = qc.battery(cell, m)
phys = all(t[k] for k in ('Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7'))
rho_ok = abs(t['rho0'] / 4.30e-3 - 1.0) <= 5e-2
c3_ok = abs(t['c3'] / 0.018 - 1.0) <= 5e-2
ok = bool(phys and rho_ok and c3_ok)
print('C4 F0 q2=0: rho0 %+.4e (prior 4.30e-3, %s) c3 %+.5f (prior 0.018, %s) ratio %.6f'
      % (t['rho0'], 'MATCH' if rho_ok else 'DIFF', t['c3'], 'MATCH' if c3_ok else 'DIFF', t['ratio']))
print('C4 battery: Z3 %s Z2 %s Z4 %s Z5 %s Z6 %s Z8 %s Z7 %s ; Z1a %s (expected FAIL at q2=0)'
      % (*('P' if t[k] else 'F' for k in ('Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')),
         'PASS' if t['Z1a'] else 'FAIL'))
print('C4 F0 control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
