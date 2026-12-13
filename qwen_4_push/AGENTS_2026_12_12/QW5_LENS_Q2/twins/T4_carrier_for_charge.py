#!/usr/bin/env python3
"""Twin T4 · carrier_instead_of_charge (MUST FAIL on content; exit 1 = caught).

The lensing mass read as M_lens/M_b = 1 + C instead of T = 1 + Q.  The frozen identity gate is
|T - (1+Q)| <= 1e-9; the measured deviation Q - C at 0.12 x_ta and at x_ta is reported.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

cell, basis, mem = L.make_member('c', 'canonical', -0.02)
prof = L.profile_of(cell, mem)
u1, x = cell.u1, cell.x
Q1 = float(prof['Q'](np.array([u1]))[0])
Qx = float(prof['Q'](np.array([x]))[0])
C1 = float(mem.C_at(u1))
Cx = float(cell.sol.sol(x)[0])
dev1 = abs((1.0 + C1) - (1.0 + Q1))
devx = abs((1.0 + Cx) - (1.0 + Qx))
threshold = 1e-9
caught = bool(max(dev1, devx) > threshold)
print('T4 carrier_instead_of_charge  c|canonical  (lensing mass T = 1 + Q, never 1 + C)')
print('   at 0.12 x_ta (u = %.6f): C = %.9f  Q = %.9f  Q - C = %.9f' % (u1, C1, Q1, Q1 - C1))
print('   at x_ta      (u = %.6f): C = %.9f  Q = %.9f  Q - C = %.9f' % (x, Cx, Qx, Qx - Cx))
print('   gate |(1+C) - (1+Q)| = %.6e / %.6e (threshold %.1e)' % (dev1, devx, threshold))
print('   -> %s' % ('CAUGHT (exit 1)' if caught else 'NOT CAUGHT (exit 0) - criteria wrong'))
sys.exit(1 if caught else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
