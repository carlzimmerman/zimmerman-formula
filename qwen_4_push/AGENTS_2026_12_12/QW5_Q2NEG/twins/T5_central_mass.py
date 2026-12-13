#!/usr/bin/env python3
"""TWIN T5 (must FAIL on content): a nonzero central mass — (K1)'s C(0) = 0 relaxed to C(0) = 1e-3.

The frozen Z4 endpoint clause |C(0)| <= 1e-12 must FIRE.  Exit 1 when caught; exit 0 means the
frozen endpoint test is blind to a point mass at the centre (which the record's carrier does not
have: QW4's carrier-first convention is zero central mass).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5q2_common as qc  # noqa: E402

Q2 = -0.02
C0 = 1e-3
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
rhs = np.zeros(8)
rhs[0] = C0                                   # the mutation: C(0) = 1e-3 instead of 0
rhs[3] = 24.0 * qc.c4_of(Q2, cell.eta)
rhs[4] = cell.Cm
rhs[5] = cell.Cpm
rhs[6] = cell.Cppm
A = basis.A
n = basis.n
K = np.zeros((n + 8, n + 8))
K[:n, :n] = 2 * basis.G
K[:n, n:] = A.T
K[n:, :n] = A
target = cell.Q1
b = None
for _ in range(80):
    rhs[7] = target
    sol = np.linalg.solve(K, np.concatenate([np.zeros(n), rhs]))
    b = sol[:n]
    res = qc._Q_at_u1(cell, basis, b) - cell.Q1
    target -= res
    if abs(res) < 1e-14 * max(1.0, cell.Q1):
        break
m = qc.Member(basis, b, Q2, abs(res), float(np.linalg.cond(K)), 'F2K34-C0')
t = qc.battery(cell, m, full=False)
print('T5 central mass mutated to %+.1e: measured C(0) = %+.3e (gate |C(0)| <= 1e-12)'
      % (C0, t['C_0']))
print('T5 measured: Z1a %s Z3 %s Z2 %s Z4 %s Z5 %s Z6 %s Z8 %s Z7 %s'
      % tuple('P' if t[k] else 'F' for k in ('Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')))
print('T5 firing gate: the frozen Z4 requires C(0) = 0 (zero central mass, the carrier-first'
      ' convention); C(0) = %+.1e -> Z4 REJECTS the member.' % t['C_0'])
caught = not t['Z4']
print('T5 central-mass twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
