#!/usr/bin/env python3
"""Control C3 · same-Lambda background (MUST PASS; exit 0).

kappa_bg = -Lambda_nd D_eff L/6 reproduces the frozen values to <= 1e-9 relative; the mass route is exactly
-6 times the potential route; the uniform rho_Lambda L column contributes DeltaSigma = 0 to <= 1e-12.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

R = np.linspace(0.0, 3.0e5, 6001)
ok = True
for f in L.FOOTINGS:
    kb = L.K.kappa_bg(L.A0[f])
    rel = abs(kb / L.FROZEN_KBG[f] - 1.0)
    kbm = L.K.kappa_bg_mass(L.A0[f])
    r6 = kbm / kb
    col = L.K.rho_Lambda(L.A0[f]) * L.LPATH
    y = R * col
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(R))])
    sb = np.where(R > 0.0, 2.0 * cum / np.maximum(R ** 2, 1e-300), col)
    ds = float(np.max(np.abs(sb - col) / col))
    k_ok = bool(rel <= 1e-9 and abs(r6 + 6.0) <= 1e-9 * 6.0 and ds <= 1e-12)
    ok &= k_ok
    print('C3 %-10s kappa_bg rel %.2e ; mass/pot %.9f ; max|DS_uniform|/Sigma %.2e -> %s'
          % (f, rel, r6, ds, 'PASS' if k_ok else 'FAIL'))
print('C3 %s' % ('PASS 2/2' if ok else 'FAIL'))
sys.exit(0 if ok else 2)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
