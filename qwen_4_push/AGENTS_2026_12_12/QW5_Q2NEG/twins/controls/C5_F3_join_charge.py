#!/usr/bin/env python3
"""CONTROL C5 (must PASS): F3's construction preserves the record's charge at 0.12 x_ta.

The join-at-0.12 core is rejected by Z2 (N2), but its own construction must still reproduce
Q(0.12 x_ta) = Q_rec to the frozen 1e-9 and match C, C_u, C_uu of the annulus's inner face (Z7, Z8).
Exit 0 when both hold.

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
m = qc.f3_member(cell, -1e-3)
t = qc.battery(cell, m, full=False)
ok = bool(t['Z7'] and t['Z8'])
print('C5 F3 q2=-1e-3: Q(0.12x) = %.12f vs record %.12f ; dQ_u1 %.1e (gate 1e-9)'
      % (t['Q_u1'], cell.Q1, t['dQ_u1']))
print('C5 join: dC %.1e dCp %.1e dCpp %.1e ; Z8 %s ; Z7 %s'
      % (t['dC'], t['dCp'], t['dCpp'], 'PASS' if t['Z8'] else 'FAIL', 'PASS' if t['Z7'] else 'FAIL'))
print('C5 F3 construction control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
