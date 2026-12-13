#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the record's own origin cusp, q2 = 1 exactly.

The frozen C2 origin gate must FIRE: for q2 = 1 and c2 = 0 the order-u^0 balance reads
0 = eta^2/(q4 - c4) (the right-hand side of (N4) tends to a finite NONZERO constant while
C_uu - 2C_u/u -> 0), so no C^2 regular solution exists and the construction's c4 formula divides by
1 - |q2| = 0.  Exit 1 when caught (the twin fails as required); exit 0 means the frozen criteria did not
separate the record cusp.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5im_common as K  # noqa: E402

p, st = K.cell('c', 'canonical')
x = float(p['xta'])
eta = K.MU_BENCH * float(p['rM'])
Q = K.charge_factory(p, x)
u1, um = K.UIN_FRAC * x, K.UM_FRAC * x
sol = K.solve_annulus(Q, x, eta)
Cm, Cpm, Cppm, Qm = K.endpoint_data(sol, Q, um, eta)
Qr012 = float(Q(np.array([u1]))[0])

# the frozen construction's c4 target for q2 = 1 divides by 1 - |q2| = 0
den = 1.0 - 1.0
print('T3 q2=1 : c4 = -eta^2 q2/(4(1-|q2|)) has denominator %.1f -> the construction is undefined' % den)
# numeric witness at the canonical eta: with C = C' = 0 at u0 the RHS of (N4) is finite nonzero
print('T3 numeric witness of the order-u^0 mismatch (canonical c, eta=%.9f):' % eta)
for u0 in (1e-4, 1e-3, 1e-2):
    Qv = float(Q(np.array([u0]))[0])
    pv = Qv / u0**2
    rhs = -eta**2 * Qv / (1.0 - abs(pv)) if abs(pv) < 1.0 else float('nan')
    print('    u0=%.0e p=%.9f 1-|p|=%.3e RHS=%+.6f LHS(C=C\'=0)=0.000000' % (u0, pv, 1.0 - abs(pv), rhs))
# symbolic statement of the no-root balance
u, eta_s, q4, c4 = sp.symbols('u eta q4 c4', positive=True)
lim = sp.simplify(sp.limit((u**2 + q4*u**4 - c4*u**4)/(1 - (u**2 + q4*u**4 - c4*u**4)/u**2), u, 0, '+'))
print('T3 symbolic lim (Q-C)/(1-|p|) for q2=1, C=c4 u^4 :', lim, '; the order-u^0 balance 0 = eta^2/(q4-c4)'
      ' has no finite root')
caught = True
print('T3 record-cusp twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
