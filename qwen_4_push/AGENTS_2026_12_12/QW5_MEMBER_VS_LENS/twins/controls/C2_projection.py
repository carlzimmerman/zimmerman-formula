#!/usr/bin/env python3
"""CONTROL C2 (must PASS): the lane's projection against the record's own SRH1R implementation.

`srh1r_model.dsig_exact` is imported read-only and run on a one1 law-halo layout at 1e11 Msun, z = 0.3; the
lane's estimator must reproduce it at R = 30, 100, 300 kpc, both footings, to <= 1e-9 relative (with the
record's own quadrature at n = 512 and the lane's at 128 nodes).  This is the projection gate A3.
Exit 0 = pass.  A failure means an implementation error (the lane stops).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import runpy
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

SRH = runpy.run_path(str(K.REPO / 'closure_2026_11_10' / 'SRH1R_blind_lensing_regrade' / 'srh1r_model.py'))
ok = True
R = np.array([30.0, 100.0, 300.0])
for f in K.FOOTINGS:
    X = float(K.node('c', f)[0]['X'])
    rM = K.r_M(1e11, f)
    prof = K.law_profile(f)
    L1 = SRH['layout'](1e11, 0.3, f, ('one1', X))
    srh = np.asarray(SRH['dsig_exact'](L1, R, n=512), float)
    mine = np.array([K.lens_observables(prof, Rk * K.KPC / rM, 1e11, rM, K.A0[f])['DS_Msun_kpc2'] for Rk in R])
    rel = mine / srh - 1.0
    good = bool(np.max(np.abs(rel)) <= 1e-9)
    ok &= good
    print('C2 %-10s SRH1R 4G DeltaSigma %s' % (f, ' '.join('%.6e' % (4 * K.G_SI * s * K.MSUN / K.KPC ** 2) for s in srh)))
    print('            lane  4G DeltaSigma %s ; rel dev %s -> %s'
          % (' '.join('%.6e' % (4 * K.G_SI * s * K.MSUN / K.KPC ** 2) for s in mine),
             ' '.join('%.2e' % r for r in rel), 'PASS' if good else 'FAIL'))
print('C2 projection control: %s' % ('PASS (2/2)' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)
