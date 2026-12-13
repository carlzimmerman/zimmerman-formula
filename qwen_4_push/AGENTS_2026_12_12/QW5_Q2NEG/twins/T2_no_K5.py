#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): (K5) dropped — the record's charge at 0.12 x_ta not imposed.

Builds the same minimum-bending member in F2K34 but with only the seven conditions (K1)-(K4).  The
frozen Z7 clause |Q(0.12 x_ta) - Q_rec(0.12 x_ta)| <= 1e-9 must FIRE.  Exit 1 when caught; exit 0
means the frozen shell-total test could not see a missing first-shell charge.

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
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
# (K1)-(K4) only: seven conditions, no Q(u1) row
rhs = np.zeros(7)
rhs[3] = 24.0 * qc.c4_of(Q2, cell.eta)
rhs[4] = cell.Cm
rhs[5] = cell.Cpm
rhs[6] = cell.Cppm
A = basis.A[:7]
n = basis.n
K = np.zeros((n + 7, n + 7))
K[:n, :n] = 2 * basis.G
K[:n, n:] = A.T
K[n:, :n] = A
sol = np.linalg.solve(K, np.concatenate([np.zeros(n), rhs]))
m = qc.Member(basis, sol[:n], Q2, 0.0, float(np.linalg.cond(K)), 'F2K34-noK5')
t = qc.battery(cell, m, full=False)
print('T2 (K5) dropped: Q(0.12x) = %.9f vs record %.9f ; |dev| = %.3e (gate 1e-9)'
      % (t['Q_u1'], cell.Q1, abs(t['Q_u1'] - cell.Q1)))
print('T2 full row: Z1a %s Z3 %s Z2 %s Z4 %s Z5 %s Z6 %s Z8 %s Z7 %s'
      % tuple('P' if t[k] else 'F' for k in ('Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')))
print('T2 firing gate: the frozen Z7 requires the record\'s own charge at 0.12 x_ta; dropping (K5)'
      ' moves it by %.3e -> Z7 REJECTS the member.' % abs(t['Q_u1'] - cell.Q1))
caught = not t['Z7']
print('T2 no-first-shell twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
