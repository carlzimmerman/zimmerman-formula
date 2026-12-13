#!/usr/bin/env python3
"""CONTROL C1 (must PASS): the witness itself, F2K34 / q2 = -0.02, canonical c.

The same procedure as the twins with the mutation undone: the frozen battery must PASS on all
eight checks (Z1a including its four-term fit clause, Z3, Z2, Z4, Z5, Z6, Z8, Z7).  Exit 0.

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

Q2 = -0.02
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
m = qc.linear_member(cell, basis, Q2, 'F2K34')
t = qc.battery(cell, m)
ok = all(t[k] for k in ('Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7'))
print('C1 witness q2=%+.3f: fit %.2e (gate 1e-9) rho0 %+.3e rho_min %+.3e |p| %.4f Qmin %+.3e'
      % (Q2, t['fit_dev'], t['rho0'], t['rho_min_x'], t['p_absmax'], t['Qmin']))
print('C1 battery: Z1a %s Z3 %s Z2 %s Z4 %s Z5 %s Z6 %s Z8 %s Z7 %s ; ident %.1e (gate 1e-13) E %.4f'
      % (*('P' if t[k] else 'F' for k in ('Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')),
         t['ident_resid'], t['energy']))
print('C1 witness control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
