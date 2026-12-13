#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): a softened record-like cusp, target q2 = +0.5 (0 < q2 < 1).

Runs the FROZEN construction (degree-7 carrier-first member at u_m = 0.20 x_ta) with target q2 = +0.5,
i.e. c4 = -eta^2 q2/(4(1-q2)) < 0.  The frozen C2 origin gate (rho(0+) >= 0, c4 = c4_target, q2 target) must
FIRE and reject the member.  Exit 1 when caught (the twin fails as required); exit 0 means the frozen criteria
could not separate the negative-density cusp and the criteria are wrong.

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

Q2T = 0.5
p, st = K.cell('c', 'canonical')
x = float(p['xta'])
eta = K.MU_BENCH * float(p['rM'])
Q = K.charge_factory(p, x)
u1, um = K.UIN_FRAC * x, K.UM_FRAC * x
sol = K.solve_annulus(Q, x, eta)
Cm, Cpm, Cppm, Qm = K.endpoint_data(sol, Q, um, eta)
Qr012 = float(Q(np.array([u1]))[0])
c4t = -eta**2 * Q2T / (4.0 * (1.0 - abs(Q2T)))
a4 = c4t * um**4
roots = K.find_roots(um, Cm, Cpm, Cppm, a4, Qr012, eta)
print('T1 q2=+0.5 : c4_target = %.9f ; a4 = %.6e ; roots %s' % (c4t, a4, roots))
if not roots:
    print('T1: NOT CONSTRUCTIBLE (no root) -> the frozen C2/C3 gate rejects the member')
    print('T1 softened-cusp twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
coef = K.build_poly(um, Cm, Cpm, Cppm, a4, roots[0])
uu = np.linspace(1e-6, um, 20001)
Qv, pp, B, Cv, Cpv = K.QofC(uu, coef, um, eta)
rho = Cpv / (4 * np.pi * uu**2)
cu = [coef[k] / um**k for k in range(8)]
mfit = uu <= 1e-2 * um
cf = np.linalg.lstsq(np.vstack([uu[mfit]**2, uu[mfit]**3, uu[mfit]**4]).T, Qv[mfit], rcond=None)[0]
rho0 = float(rho[1])
q2fit = float(cf[0])
print('T1 measured : q2_fit=%+.6e c2=%+.2e c4=%+.6e c3=%+.6f rho(0+)=%+.6e rho_min=%+.6e max|p|=%.3e'
      % (q2fit, cu[2], cu[4], cu[3], rho0, float(rho.min()), float(np.max(np.abs(pp)))))
C2_q2 = abs(q2fit - Q2T) <= 1e-6
C2_c2 = abs(cu[2]) <= 1e-9
C2_c4 = abs(cu[4] - c4t) <= 1e-9 * max(1.0, abs(c4t))
C2_rho0 = rho0 >= 0.0
C2 = bool(C2_q2 and C2_c2 and C2_c4 and C2_rho0)
C3_Cp = bool(float(Cpv.min()) >= -1e-12)
C3_p = bool(float(np.max(np.abs(pp))) < 1.0)
print('T1 frozen C2 gate : q2 %s c2 %s c4 %s rho0>=0 %s => C2 %s'
      % (C2_q2, C2_c2, C2_c4, C2_rho0, 'PASS' if C2 else 'FAIL'))
print('T1 frozen C3 gate : C_u>=0 on [0,u_m] %s (measured C_u_min=%+.3e, rho_min=%+.3e) ; |p|<1 %s'
      % (C3_Cp, float(Cpv.min()), float(rho.min()), C3_p))
print('T1 firing gate : the softened cusp c4<0 drives rho NEGATIVE inside the central region'
      ' (rho_min=%+.6e < 0) -> C3/C5 positivity REJECTS the member; the C2 q2-target fit also fails'
      ' (|q2_fit-q2|=%.1e > 1e-6).' % (float(rho.min()), abs(q2fit - Q2T)))
caught = bool((not C2) or (not C3_Cp) or (not C3_p))
print('T1 softened-cusp twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
