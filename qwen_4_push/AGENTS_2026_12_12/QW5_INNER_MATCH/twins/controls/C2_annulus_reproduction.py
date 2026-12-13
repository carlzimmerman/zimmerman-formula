#!/usr/bin/env python3
"""CONTROL C2 (must PASS): the annulus-member reproduction control.

Re-solves the annulus member on the canonical c cell and reproduces the stored QW5_CARRIER_NONHELD values
C(0.8 x_ta) and C(x_ta) to relative <= 1e-6, with C(3.5 x_ta) = 0.  Exit 0 on PASS; exit 1 otherwise.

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
sol = K.solve_annulus(Q, x, eta)
c08 = float(sol.sol(0.8 * x)[0])
cx = float(sol.sol(x)[0])
cdon = float(sol.sol(3.5 * x)[0])
stored = K.STORED['annulus']['c|canonical']
rel08 = abs(c08 - stored['C_08']) / abs(stored['C_08'])
relx = abs(cx - stored['C_x']) / abs(stored['C_x'])
cmax = float(np.max(sol.y[0]))
ok = rel08 <= 1e-6 and relx <= 1e-6 and abs(cdon) <= 1e-9 * max(1.0, cmax)
print('C2 control: C(0.8x)=%.9f vs %.9f (rel %.2e) ; C(x)=%.9f vs %.9f (rel %.2e) ; C(3.5x)=%+.2e'
      % (c08, stored['C_08'], rel08, cx, stored['C_x'], relx, cdon))
print('C2 control: %s' % ('PASS' if ok else 'FAILED'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
