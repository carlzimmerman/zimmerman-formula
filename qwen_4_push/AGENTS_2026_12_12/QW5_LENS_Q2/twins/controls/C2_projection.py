#!/usr/bin/env python3
"""Control C2 · projection vs SRH1R (MUST PASS; exit 0).

The lane's projection reproduces the record's own SRH1R `dsig_exact` on a ("one1", X) law-halo layout at
R = 30, 100, 300 kpc for both footings, to <= 1e-9 relative.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import runpy
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

SRH = runpy.run_path(str(L.REPO / 'closure_2026_11_10' / 'SRH1R_blind_lensing_regrade' / 'srh1r_model.py'))
R_A3 = np.array([30.0, 100.0, 300.0])
ok = True
for f in L.FOOTINGS:
    X = float(L.K.node('c', f)[0]['X'])
    rM = L.K.r_M(1e11, f)
    prof = L.K.law_profile(f)
    L1 = SRH['layout'](1e11, 0.3, f, ('one1', X))
    srh = np.asarray(SRH['dsig_exact'](L1, R_A3, n=512), float)
    mine = np.array([L.obs(prof, Rk * L.KPC / rM, 1e11, rM, L.A0[f])['DS_Msun_kpc2'] for Rk in R_A3])
    rel = float(np.max(np.abs(mine / srh - 1.0)))
    k_ok = rel <= 1e-9
    ok &= k_ok
    print('C2 %-10s max |lane/SRH1R - 1| at 30/100/300 kpc = %.2e (threshold 1e-9) -> %s'
          % (f, rel, 'PASS' if k_ok else 'FAIL'))
print('C2 %s' % ('PASS 2/2' if ok else 'FAIL'))
sys.exit(0 if ok else 2)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
