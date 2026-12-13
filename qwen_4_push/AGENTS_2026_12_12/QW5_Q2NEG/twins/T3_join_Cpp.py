#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the join condition C''(u_m) = C''_ann(u_m) mutated by 1%.

Builds the witness member with rhs (K3)'s second-derivative datum multiplied by (1 + 1e-2) — a 1%
discontinuity in C'' at the join, which is exactly what frozen Z8 measures.  Z8 must FIRE.
Exit 1 when caught; exit 0 means the frozen join test is blind to a first-order kink.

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
MUT = 1e-2
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
rhs = np.zeros(8)
rhs[3] = 24.0 * qc.c4_of(Q2, cell.eta)
rhs[4] = cell.Cm
rhs[5] = cell.Cpm
rhs[6] = cell.Cppm * (1.0 + MUT)             # the mutation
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
m = qc.Member(basis, b, Q2, abs(res), float(np.linalg.cond(K)), 'F2K34-mutCpp')
t = qc.battery(cell, m, full=False)
print('T3 join datum C\'\'_m mutated by %g: member C\'\'(u_m) - C\'\'_m = %.3e (gate 1e-6 (1+|C\'\'_m|) = %.3e)'
      % (MUT, t['dCpp'], 1e-6 * (1.0 + abs(cell.Cppm))))
print('T3 measured: dC=%.1e dCp=%.1e dCpp=%.1e ; Z8 %s'
      % (t['dC'], t['dCp'], t['dCpp'], 'PASS' if t['Z8'] else 'FAIL'))
print('T3 firing gate: the frozen Z8 rejects a C\'\' jump larger than 1e-6 (1+|C\'\'_m|) at the join.')
caught = not t['Z8']
print('T3 Cpp-kink twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
