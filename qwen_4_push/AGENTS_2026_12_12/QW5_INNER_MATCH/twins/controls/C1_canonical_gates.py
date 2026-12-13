#!/usr/bin/env python3
"""CONTROL C1 (must PASS): the canonical member's origin and construction gates (the twins' mutation undone).

Builds the frozen canonical member (q2 = 0, degree-7 carrier-first, u_m = 0.20 x_ta) on the canonical c cell
and asserts the frozen C2 (origin class) and C3 (admissibility and matching) gates PASS.  Exit 0 on PASS;
exit 1 if the control fails (then the criteria or the construction are wrong).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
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
print('C1 canonical roots: %s' % roots)
if not roots:
    print('C1 CONTROL FAILED: no root')
    sys.exit(1)
coef = K.build_poly(um, Cm, Cpm, Cppm, 0.0, roots[0])
uu = np.linspace(1e-6, um, 20001)
Qv, pp, B, Cv, Cpv = K.QofC(uu, coef, um, eta)
rho = Cpv / (4 * np.pi * uu**2)
cu = [coef[k] / um**k for k in range(8)]
mfit = uu <= 1e-2 * um
cf = np.linalg.lstsq(np.vstack([uu[mfit]**2, uu[mfit]**3, uu[mfit]**4]).T, Qv[mfit], rcond=None)[0]
C2 = bool(abs(cf[0]) <= 1e-6 and abs(cu[2]) <= 1e-9 and abs(cu[4]) <= 1e-9 and float(rho[1]) >= 0.0)
C3 = bool(float(Cpv.min()) >= -1e-12 and float(np.max(np.abs(pp))) < 1.0
          and bool(np.all(np.diff(Qv) >= -1e-12))
          and abs(float(Cv[-1]) - Cm) <= 1e-9 * max(1.0, float(Cm))
          and abs(float(Cpv[-1]) - Cpm) <= 1e-8 * (1.0 + abs(Cpm))
          and abs(float(Qv[-1]) - Qm) <= 1e-9 * max(1.0, Qm)
          and abs(float(Qv[np.argmin(abs(uu - u1))]) - Qr012) <= 1e-7 * max(1.0, Qr012))
print('C1 measured: q2_fit=%+.2e c2=%+.1e c4=%+.1e rho(0+)=%+.4e Cp_min=%+.2e max|p|=%.3e Qmono=%s'
      % (cf[0], cu[2], cu[4], rho[1], Cpv.min(), np.max(np.abs(pp)), bool(np.all(np.diff(Qv) >= -1e-12))))
print('C1 frozen gates: C2 %s C3 %s' % ('PASS' if C2 else 'FAIL', 'PASS' if C3 else 'FAIL'))
print('C1 control: %s' % ('PASS' if (C2 and C3) else 'FAILED'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if (C2 and C3) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
