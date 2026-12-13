#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): a positive-cusp carrier, c2 = +0.05 (family B, q2 = 1 + c2 > 1).

Adds a2 u^2 (c2 = 0.05) to the canonical carrier, derives the central charge profile from the carrier-first
inversion, and runs the frozen C2 origin gate against the q2 <= 0 target.  The gate must FIRE: the derived
q2 is c2 + p0 = 1 + c2 > 1, outside the requested class.  Exit 1 when caught (the twin fails as required);
exit 0 means the frozen criteria did not separate the positive-cusp family.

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
import qw5im_common as K  # noqa: E402

p, st = K.cell('c', 'canonical')
x = float(p['xta'])
eta = K.MU_BENCH * float(p['rM'])
Q = K.charge_factory(p, x)
u1, um = K.UIN_FRAC * x, K.UM_FRAC * x
sol = K.solve_annulus(Q, x, eta)
Cm, Cpm, Cppm, Qm = K.endpoint_data(sol, Q, um, eta)
Qr012 = float(Q(np.array([u1]))[0])
roots = K.find_roots(um, Cm, Cpm, Cppm, 0.0, Qr012, eta)
if not roots:
    print('T4: canonical root missing -> cannot build the mutated carrier')
    sys.exit(0)
coef = np.array(K.build_poly(um, Cm, Cpm, Cppm, 0.0, roots[0]), float)
c2 = 0.05
cu = np.array([coef[k] / um**k for k in range(8)], float)
cu[2] = c2                                  # the mutation: a positive c2 (the MOND-critical positive cusp)
uu = np.linspace(1e-6, um, 20001)
C = sum(cu[k] * uu**k for k in range(8))
Cp = sum(k * cu[k] * uu**(k - 1) for k in range(1, 8))
Cpp = sum(k * (k - 1) * cu[k] * uu**(k - 2) for k in range(2, 8))
B = (2.0 * Cp / uu - Cpp) / eta**2
pp = B / (uu * uu + np.abs(B))
Qv = C + uu**2 * pp
mfit = uu <= 1e-2 * um
cf = np.linalg.lstsq(np.vstack([uu[mfit]**2, uu[mfit]**3, uu[mfit]**4]).T, Qv[mfit], rcond=None)[0]
rho0 = float(Cp[1] / (4 * np.pi * uu[1]**2))
print('T4 mutated carrier c2=%.3f : q2_fit=%+.6f (family B predicts 1+c2=%.3f) rho(0+)=%+.6e c3=%+.6f'
      % (c2, float(cf[0]), 1 + c2, rho0, cu[3]))
C2_q2 = abs(float(cf[0]) - 0.0) <= 1e-6      # the frozen target is q2 <= 0 (canonical target 0)
print('T4 frozen C2 q2 gate : |q2_fit - 0| <= 1e-6 -> %s' % ('PASS' if C2_q2 else 'FAIL'))
caught = not C2_q2
print('T4 positive-cusp twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
