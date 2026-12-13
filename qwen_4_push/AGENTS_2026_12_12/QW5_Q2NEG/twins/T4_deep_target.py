#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the target pushed past the positivity threshold.

The witness family F2K34 is admissible at q2 = -0.02; the bisection threshold is
q2*_Z2 = -5.74e-2 (canonical c).  At q2 = -0.10 the carrier density at the origin is negative
(c4 > 0 drives c3 < 0), so the frozen Z2 positivity clause must FIRE.  Exit 1 when caught.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5q2_common as qc  # noqa: E402

Q2 = -0.10
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
m = qc.linear_member(cell, basis, Q2, 'F2K34')
t = qc.battery(cell, m, full=False)
print('T4 deep target q2=%+.3f: rho(0+) = %+.6e ; rho_min = %+.6e ; gate -1e-15 max|rho| = %.1e'
      % (Q2, t['rho0'], t['rho_min_x'], qc.TOL_POS * abs(t['rho_min_x'])))
print('T4 measured: Z1a %s Z3 %s Z2 %s Z4 %s Z5 %s Z6 %s Z8 %s Z7 %s'
      % tuple('P' if t[k] else 'F' for k in ('Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')))
print('T4 firing gate: the frozen Z2 (carrier positivity rho >= -1e-15 max|rho| on (0, x_ta]) fires')
print('      with rho(0+) = %+.3e < 0 : the positivity threshold excludes |q2| beyond it.' % t['rho0'])
caught = not t['Z2']
print('T4 deep-target twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
